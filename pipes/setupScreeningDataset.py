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
from ccpn.ui.gui.widgets.PipelineWidgets import GuiPipe
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.CheckBoxes import CheckBoxes

#### NON GUI IMPORTS
from ccpn.util.Logging import getLogger
import datetime
from ccpn.framework.lib.pipeline.PipeBase import SpectraPipe, PIPE_SCREEN
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchPositions import matchReferenceToTarget
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchesObjects import (PeakMatches1D, Target_PeakPosition,
                                                                       Target_PeakHeight, Target_PeakVolume,
                                                                       Target_PeakLw, Control_PeakPosition,
                                                                       Control_PeakHeight, Control_PeakVolume,
                                                                       Control_PeakLw, Reference_DeltaShift,
                                                                       Reference_AbsDeltaShift,
                                                                       ControlTarget_DeltaShift,
                                                                       ControlTarget_AbsDeltaShift,
                                                                       SingleScore, MatchScore, Similarity,
                                                                       ShiftedOverTolerance, Reference_PeakPid,
                                                                       Control_PeakPid, Target_PeakPid,
                                                                       Target_PeakListPid)
from ccpn.AnalysisScreen.lib.experimentAnalysis.NewHit import _getReferencesFromSample
import numpy as np
import pandas as pd


########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################

PipeName = 'Setup Screening dataset'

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

def _createMatchDF(controlSpectrumGroup, targetSpectrumGroup):

    peakMatches1D = PeakMatches1D()
    refMatches = []
    for controlSpectrum, targetSpectrum in zip(controlSpectrumGroup.spectra, targetSpectrumGroup.spectra):
        controlPeakList = controlSpectrum.peakLists[DefaultPeakListIndice]
        targetPeakList = targetSpectrum.peakLists[DefaultPeakListIndice]
        if not len(controlPeakList.peaks) == len(targetPeakList.peaks):
            getLogger().warning(
                '%s: Peak count mismatched between peakLists: %s,%s. This functionality will be available soon'
                % (PipeName, controlPeakList.pid, targetPeakList.pid))
            continue

        for i, (controlPeak, targetPeak) in enumerate(zip(controlPeakList.peaks, targetPeakList.peaks)):
            pdRow = peakMatches1D.getRowTemplate()
            pdRow[Control_PeakPid] = controlPeak.pid
            pdRow[Control_PeakPosition] = controlPeak.position[0]
            pdRow[Control_PeakHeight] = controlPeak.height
            pdRow[Control_PeakLw] = controlPeak.lineWidths[0]
            pdRow[Control_PeakVolume] = controlPeak.volume

            pdRow[Target_PeakPid] = targetPeak.pid
            pdRow[Target_PeakPosition] = targetPeak.position[0]
            pdRow[Target_PeakHeight] = targetPeak.height
            pdRow[Target_PeakLw] = targetPeak.lineWidths[0]
            pdRow[Target_PeakVolume] = targetPeak.volume
            pdRow[Target_PeakListPid] = targetPeak.peakList.pid
            peakMatches1D.loc[i] = pdRow  # add row to df


        # find matches to refs
        references = _getReferencesFromSample(targetSpectrum)

        if len(references) == 0:
            getLogger().warning('No references found for %s. Nothing to match' % str(targetSpectrum.pid))

        for reference in references:
            # match the peaks
            print('Matching reference %s to target %s' % (reference.pid, targetSpectrum.pid))
            refPeakMatches1D = matchReferenceToTarget(reference, targetSpectrum,
                                                   limitRange=0.01,
                                                   maxLimitRange=1,
                                                   step=0.01,
                                                   matchTargetOnlyOnce=False,
                                                   matchingEngine='ClosestChemicalShift',
                                                   refPeakListIndex=-1,
                                                   targetPeakListIndex=-1)
            refPeakMatches1D = refPeakMatches1D.dropna(axis=1, how="all")
            refMatches.append(refPeakMatches1D)
    # peakMatches1D = peakMatches1D.dropna(axis=1, how="all")
    allmatchesPd = pd.concat(refMatches)
    mm = peakMatches1D.merge(allmatchesPd, on=[Target_PeakPid], how="left", suffixes=['_remove', ''])
    mm = mm.drop([x for x in mm.columns if '_remove' in x], axis=1) #remove duplicated from the merge (if any).
    mm.__class__ = PeakMatches1D
    mm._applyID()
    return mm


########################################################################################################################
##########################################     GUI PIPE    #############################################################
########################################################################################################################


class SetupScreeningDatasetGuiPipe(GuiPipe):
    pipeName = PipeName

    def __init__(self, name=pipeName, parent=None, project=None, **kw):
        super(SetupScreeningDatasetGuiPipe, self)
        GuiPipe.__init__(self, parent=parent, name=name, project=project, **kw)
        self.parent = parent

        row = 0
        hw._addSGpulldowns(self, row, SGVarNames)
        row += len(SGVarNames)

        self.indPeakListsLabel = Label(self.pipeFrame, PeakListIndice, grid=(row, 0))
        setattr(self, PeakListIndice, Label(self.pipeFrame, 'Last created (Default)', grid=(row, 1)))

#         row += 1
#         self.peakPropertyLabel = Label(self.pipeFrame, PeakProperty, grid=(row, 0))
#         setattr(self, PeakProperty, CheckBoxes(self.pipeFrame, PeakProperties, selectAll=True, grid=(row, 1)))

        self._updateWidgets()

    def _updateWidgets(self):
        self._setSpectrumGroupPullDowns(SGVarNames)




########################################################################################################################
##########################################       PIPE      #############################################################
########################################################################################################################


class  SetupScreeningDatasetPipe(SpectraPipe):
    """
    Apply  phasing to all the spectra in the pipeline
    """

    guiPipe = SetupScreeningDatasetGuiPipe
    pipeName = PipeName
    pipeCategory = PIPE_SCREEN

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
        # tbd: in theory this pipe should return a df or dataset
        '''

        controlSpectrumGroup = self._getSpectrumGroup(self._kwargs[ControlSpectrumGroup])
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[TargetSpectrumGroup])

        if self.project is not None:
            if None not in [controlSpectrumGroup, targetSpectrumGroup]:
                if not len(controlSpectrumGroup.spectra) == len(targetSpectrumGroup.spectra):
                    getLogger().warning(
                        '%s: Spectra count missmatched between SpectrumGroups. Pipe aborted ' % PipeName)
                    return spectra

                peakMatches1D = _createMatchDF(controlSpectrumGroup, targetSpectrumGroup)
                # create dataset
                date = datetime.datetime.now().strftime("%y-%m-%d-%H-%M")
                runName = self.pipeline.pipelineName + '_' + date
                dataSet = self.project.newDataSet(title=runName)
                ccpnData = dataSet.newData(name='Hits', attachedObjectPid=dataSet.pid)
                ccpnData.setParameter('Hits', peakMatches1D)
                return spectra

SetupScreeningDatasetPipe.register()  # Registers the pipe in the pipeline
