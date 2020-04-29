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
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox

#### NON GUI IMPORTS
from ccpn.framework.lib.Pipe import SpectraPipe
from ccpn.AnalysisScreen.lib.snap1D import snap1DPeaksToExtrema, _snapNDPeaksToExtrema
from ccpn.core.lib.AssignmentLib import refitPeaks
from ccpn.AnalysisScreen.lib.experimentAnalysis.NewHit import _addNewHit, _getReferencesFromSample
import numpy as np
from ccpn.util.Logging import getLogger, _debug3

########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################

PipeName = 'Propagate From References'
ControlSpectrumGroup = 'Control_SpectrumGroup'
SnapNewPeak = 'Snap_Peaks'
Tollerance = 'tollerance_1D'
SGVarNames = [ControlSpectrumGroup]
defaultPeakListIndice = -1
DefaultSnap = True
DefaultTollerance = 0.003 #ppm


########################################################################################################################
##########################################      ALGORITHM       ########################################################
########################################################################################################################


########################################################################################################################
##########################################     GUI PIPE    #############################################################
########################################################################################################################


class PropagateFromReferencesGuiPipe(GuiPipe):
    preferredPipe = True
    pipeName = PipeName

    def __init__(self, name=pipeName, parent=None, project=None, **kw):
        super(PropagateFromReferencesGuiPipe, self)
        GuiPipe.__init__(self, parent=parent, name=name, project=project, **kw)
        self.parent = parent

        row = 0
        hw._addSGpulldowns(self, row, SGVarNames)
        row += len(SGVarNames)

        self.snapPeaksLabel = Label(self.pipeFrame, SnapNewPeak, grid=(row, 0))
        setattr(self, SnapNewPeak, CheckBox(self.pipeFrame, checked=DefaultSnap, callback=None, grid=(row, 1)))

        row += 1
        self.tolleranceLabel = Label(self.pipeFrame, text=Tollerance, grid=(row, 0))
        setattr(self, Tollerance, DoubleSpinbox(self.pipeFrame, value=DefaultTollerance, min=0.0001,
                                                step=0.01, decimals=3, prefix='ppm', grid=(row, 1)))
        self._updateWidgets()

    def _updateWidgets(self):
        self._setSpectrumGroupPullDowns(SGVarNames)


########################################################################################################################
##########################################       PIPE      #############################################################
########################################################################################################################


class  PropagateFromReferencesPipe(SpectraPipe):
    """
    Apply  phasing to all the spectra in the pipeline
    """

    guiPipe = PropagateFromReferencesGuiPipe
    pipeName = PipeName

    _kwargs = {
        ControlSpectrumGroup: 'ControlSpectrumGroup.pid', #this will be replaced by the SG pid in the gui
        SnapNewPeak: DefaultSnap,
        Tollerance : DefaultSnap,
            }
    def runPipe(self, spectra):
        '''
        :param spectra: inputData
        :return: spectra
        '''
        # self.project.blankNotification()

        controlSpectrumGroup = self._getSpectrumGroup(self._kwargs[ControlSpectrumGroup])

        if self.project is not None:
            if controlSpectrumGroup is not None:
                for controlSpectrum in controlSpectrumGroup.spectra:
                    allPeaks = []
                    references = _getReferencesFromSample(controlSpectrum)
                    for spectrum in references:
                        allPeaks += spectrum.peakLists[-1].peaks
                    if len(controlSpectrum.peakLists)>0:
                        pl = controlSpectrum.peakLists[-1]
                    else:
                        pl= controlSpectrum.newPeakList()
                    for peak in allPeaks:
                        peak.copyTo(pl)
                    if self._kwargs[SnapNewPeak]:
                        snap1DPeaksToExtrema(allPeaks, self._kwargs[Tollerance])
                return spectra
            else:
                getLogger().warning('Spectra not present. Add spectra first')
                return spectra
        # self.project.unblankNotification()

PropagateFromReferencesPipe.register()  # Registers the pipe in the pipeline
