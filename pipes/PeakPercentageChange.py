#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2019"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2017-07-07 16:32:38 +0100 (Fri, July 07, 2017) $"
__version__ = "$Revision: 3.0.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2017-05-28 10:28:42 +0000 (Sun, May 28, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================


#### GUI IMPORTS
from ccpn.AnalysisScreen.gui.widgets import HitFinderWidgets as hw
from ccpn.ui.gui.widgets.PipelineWidgets import GuiPipe, _getWidgetByAtt
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.PulldownList import PulldownList


#### NON GUI IMPORTS
from ccpn.framework.lib.Pipe import SpectraPipe
from ccpn.core.lib.AssignmentLib import refitPeaks
from ccpn.core.lib.peakUtils import estimateVolumes
from ccpn.core.SpectrumHit import  _norm

import numpy as np
from ccpn.util.Logging import getLogger, _debug3

########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################

PipeName = 'Peaks % Change'

ControlSpectrumGroup = 'Control_SpectrumGroup'
TargetSpectrumGroup = 'Target_SpectrumGroup'
SGVarNames = [ControlSpectrumGroup, TargetSpectrumGroup]
PeakListIndice = 'PeakList_Indice'
DefaultPeakListIndice = -1
PeakProperty = 'Property'
Height = 'Height'
LW = 'LineWidths (experimental)'
Volume = 'Volume (experimental)'
PeakProperties = [Height, LW, Volume]
DefaultPeakProperty = Height



########################################################################################################################
##########################################      ALGORITHM       ########################################################
########################################################################################################################

def percentageChange(v1, v2):
    """
    |𝑉1−𝑉2|[(𝑉1+𝑉2)2
    """
    if v1 and v2:
        n = abs(v1-v2)
        d = (v1+v2)/2
        if d == 0: return 0
        return n/d


def _comparePeaks1D(controlPeaks, targetPeaks, theProperty):
    '''
    :param theProperty: peak property to compare, one of  'height', 'lineWidths', 'Volume'

    '''
    changes = []
    for controlPeak, targetPeak in zip(controlPeaks, targetPeaks):
        change = 0
        if theProperty == Height:
            change = percentageChange(controlPeak.height, targetPeak.height)
        if theProperty == LW:
            change = percentageChange(controlPeak.lineWidths[0], targetPeak.lineWidths[0])
        if theProperty == Volume:
            change = percentageChange(controlPeak.volume, targetPeak.volume)
        _storeChangeForPeak(targetPeak, change)
        changes.append(change)

    # normChanges = _norm(np.array(changes))
    # for targetPeak, value in zip(targetPeaks, normChanges):
    #     _storeChangeForPeak(targetPeak, value)

def _storeChangeForPeak(peak, value):
    '''
    store percentage change between control and target peak.
    For now, store as figureOfMerit property. NB only 0-1 is allowed.

    '''

    if value > 1:
        peak.comment = str(value)
        value = 1
    if value < 0:
        peak.comment = str(value)
        value = 0
    peak.figureOfMerit = float(value)

########################################################################################################################
##########################################     GUI PIPE    #############################################################
########################################################################################################################


class PeaksChangesGuiPipe(GuiPipe):
    preferredPipe = True
    pipeName = PipeName

    def __init__(self, name=pipeName, parent=None, project=None, **kw):
        super(PeaksChangesGuiPipe, self)
        GuiPipe.__init__(self, parent=parent, name=name, project=project, **kw)
        self.parent = parent

        row = 0
        hw._addSGpulldowns(self, row, SGVarNames)
        row += len(SGVarNames)

        self.indPeakListsLabel = Label(self.pipeFrame, PeakListIndice, grid=(row, 0))
        setattr(self, PeakListIndice, Label(self.pipeFrame, 'Last created (Default)', grid=(row, 1)))

        row += 1
        self.peakPropertyLabel = Label(self.pipeFrame, PeakProperty, grid=(row, 0))
        setattr(self, PeakProperty, PulldownList(self.pipeFrame, PeakProperties, callback=None, grid=(row, 1)))

        self._updateWidgets()

    def _updateWidgets(self):
        self._setSpectrumGroupPullDowns(SGVarNames)




########################################################################################################################
##########################################       PIPE      #############################################################
########################################################################################################################


class  PeaksChangesPipe(SpectraPipe):
    """
    Apply  phasing to all the spectra in the pipeline
    """

    guiPipe = PeaksChangesGuiPipe
    pipeName = PipeName

    _kwargs = {
                ControlSpectrumGroup: 'ControlSpectrumGroup.pid',  # this will be replaced by the SG pid in the gui
                TargetSpectrumGroup: 'TargetSpectrumGroup.pid',
                PeakProperty: DefaultPeakProperty,
                # PeakListIndice: DefaultPeakListIndice, not enabled yet, use default only
               }

    def runPipe(self, spectra):
        '''
        :param spectra: inputData
        :return: spectra
        '''

        controlSpectrumGroup = self._getSpectrumGroup(self._kwargs[ControlSpectrumGroup])
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[TargetSpectrumGroup])

        if self.project is not None:
            if None not in [controlSpectrumGroup, targetSpectrumGroup]:
                if not len(controlSpectrumGroup.spectra) == len(targetSpectrumGroup.spectra):
                    getLogger().warning(
                        '%s: Spectra count missmatched between SpectrumGroups. Pipe aborted ' % PipeName)
                    return spectra
                for controlSpectrum, targetSpectrum in zip(controlSpectrumGroup.spectra, targetSpectrumGroup.spectra):
                    controlPeakList = controlSpectrum.peakLists[DefaultPeakListIndice]
                    targetPeakList = targetSpectrum.peakLists[DefaultPeakListIndice]
                    if not len(controlPeakList.peaks) == len(targetPeakList.peaks):
                        getLogger().warning(
                            '%s: Peak count mismatched between peakLists: %s,%s. This functionality will be available soon'
                             % (PipeName, controlPeakList.pid, targetPeakList.pid))
                        continue
                    _comparePeaks1D(controlPeakList.peaks, targetPeakList.peaks, self._kwargs[PeakProperty])
                return spectra




PeaksChangesPipe.register()  # Registers the pipe in the pipeline
