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
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox

#### NON GUI IMPORTS
from ccpn.util.Logging import getLogger
import datetime
from ccpn.framework.lib.pipeline.PipeBase import SpectraPipe, PIPE_SCREEN
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchPositions import matchReferenceToTarget
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchesObjects import PeakMatches1D, _newDSfromDF , _getUniqueID, _pidIsInDf
import ccpn.AnalysisScreen.lib.experimentAnalysis.MatchingVariables.MatchingVariables_301 as mv
from ccpn.AnalysisScreen.lib.experimentAnalysis.comparePeaks import simpleRatio, percentageChange, simplePercentageChange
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

## Widget variables and/or _kwargs keys
ReferenceSpectrumGroup = 'Reference_SpectrumGroup'
Control_SpectrumGroup = 'Control_SpectrumGroup'
Target_SpectrumGroup = 'Target_SpectrumGroup'
SC_as_Refs = 'Use_SampleComponents_as_References'

InitialMatchingTolerance = 'Initial_matching_tolerance(ppm)'
MatchingStep = 'Increasing_matching_step(ppm)'
FinalMatchingTolerance = 'Final_matching_tolerance(ppm)'
ReferencePeakListIndex = 'Reference_PeakList'
TargetPeakListIndex = 'Target_PeakList'

## defaults

DefaultReferencePeakListIndex = -1
DefaultTargetPeakListIndex = -1
DefaultInitialTolerance = 0.01
DefaultMatchingStep = 0.01
DefaultFinalTolerance = 1
DefaultMatchTargetOnlyOnce=False
DefaultMatchingEngine = 'ClosestChemicalShift'



########################################################################################################################
##########################################      ALGORITHM       ########################################################
########################################################################################################################
from tqdm import tqdm

def _createMatchDF(controlSpectrumGroup, targetSpectrumGroup, limitRange=0.01, maxLimitRange=1.0, step=0.01,):

    peakMatches1D = PeakMatches1D()
    refMatches = []
    allReferences = []
    getLogger().info('Matching spectra')
    for controlSpectrum, targetSpectrum in tqdm(zip(controlSpectrumGroup.spectra, targetSpectrumGroup.spectra),
                                                total=len(targetSpectrumGroup.spectra)):

        controlPeakList = controlSpectrum.peakLists[DefaultPeakListIndice]
        targetPeakList = targetSpectrum.peakLists[DefaultPeakListIndice]
        if not len(controlPeakList.peaks) == len(targetPeakList.peaks):
            getLogger().warning(
                '%s: Peak count mismatched between peakLists: %s,%s. This functionality will be available soon'
                % (PipeName, controlPeakList.pid, targetPeakList.pid))
            continue

        for i, (controlPeak, targetPeak) in enumerate(zip(controlPeakList.peaks, targetPeakList.peaks)):
            pdRow = peakMatches1D.getRowTemplate()
            pdRow[mv.Control_Pid] = controlPeak.peakList.spectrum.pid
            pdRow[mv.Control_PeakPid] = controlPeak.pid
            pdRow[mv.Control_PeakPosition] = controlPeak.position[0]
            pdRow[mv.Control_PeakHeight] = controlPeak.height
            pdRow[mv.Control_PeakLw] = controlPeak.lineWidths[0]
            pdRow[mv.Control_PeakVolume] = controlPeak.volume
            pdRow[mv.Control_Colour] = controlPeak.peakList.spectrum.sliceColour

            pdRow[mv.Target_Pid] = targetPeak.peakList.spectrum.pid
            pdRow[mv.Target_PeakPid] = targetPeak.pid
            pdRow[mv.Target_PeakPosition] = targetPeak.position[0]
            pdRow[mv.Target_PeakHeight] = targetPeak.height
            pdRow[mv.Target_PeakLw] = targetPeak.lineWidths[0]
            pdRow[mv.Target_PeakVolume] = targetPeak.volume
            pdRow[mv.Target_PeakListPid] = targetPeak.peakList.pid
            pdRow[mv.Target_Colour] = targetPeak.peakList.spectrum.sliceColour

            pdRow[mv.SpectrumHit_Name] = targetSpectrum.name # spectrumHit Info ( from targetSpectrum)
            pdRow[mv.ExperimentType_Name] = targetSpectrum.experimentType
            if targetSpectrum.sample:
                pdRow[mv.Sample_Name] = targetSpectrum.sample.name
            # defaultScore % intensity change
            pdRow[mv.SpectrumHit_PeakScore] = simplePercentageChange(controlPeak.height, targetPeak.height)
            peakMatches1D.loc[_getUniqueID()] = pdRow  # add row to df

        # find matches to refs
        references = _getReferencesFromSample(targetSpectrum)

        if len(references) == 0:
            getLogger().warning('No references found for %s. Nothing to match' % str(targetSpectrum.pid))

        for reference in references:
            # match the peaks
            # print('Matching reference %s to target %s' % (reference.pid, targetSpectrum.pid))
            refPeakMatches1D = matchReferenceToTarget(reference, targetSpectrum,
                                                   limitRange=limitRange,
                                                   maxLimitRange=maxLimitRange,
                                                   step=step,
                                                   matchTargetOnlyOnce=False,
                                                   matchingEngine='ClosestChemicalShift',
                                                   refPeakListIndex=-1,
                                                   targetPeakListIndex=-1)
            refPeakMatches1D = refPeakMatches1D.dropna(axis=1, how="all")
            refMatches.append(refPeakMatches1D)
            allReferences.append(reference)
    # peakMatches1D = peakMatches1D.dropna(axis=1, how="all")
    allmatchesPd = pd.concat(refMatches)
    mm = peakMatches1D.merge(allmatchesPd, on=[mv.Target_PeakPid], how="left", suffixes=['_remove', ''])
    mm = mm.drop([x for x in mm.columns if '_remove' in x], axis=1) #remove duplicated from the merge (if any).
    mm.__class__ = PeakMatches1D
    # mm._applyID()
    #check if all reference peaks are in
    allRefPeaks = set([peak for reference in allReferences for peak in reference.peakLists[-1].peaks])
    getLogger().info('adding unmatched reference peaks')
    for referencePeak in tqdm(allRefPeaks):
        if referencePeak.pid not in mm[mv.Reference_PeakPid].values:
            peakRow = peakMatches1D.getRowTemplate()
            peakRow[mv.Reference_Pid] = referencePeak.peakList.spectrum.pid
            peakRow[mv.Reference_PeakListPid] = referencePeak.peakList.pid
            peakRow[mv.Reference_PeakPid] = referencePeak.pid
            peakRow[mv.Reference_PeakPosition] = referencePeak.position[0]
            peakRow[mv.Reference_PeakIsConfirmed] = False
            peakRow[mv.Reference_Colour] = referencePeak.peakList.spectrum.sliceColour
            mm.loc[_getUniqueID()] = peakRow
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

        # add experiment type
        row += 1
        minimumToleranceLabel = Label(self.pipeFrame, InitialMatchingTolerance, grid=(row, 0))
        setattr(self, InitialMatchingTolerance, DoubleSpinbox(self.pipeFrame, value=DefaultInitialTolerance,
                                                              step=DefaultMatchingStep, min=DefaultInitialTolerance,
                                                              decimals=3,
                                                              grid=(row, 1)))
        row += 1
        stepLabel = Label(self.pipeFrame, MatchingStep, grid=(row, 0))
        setattr(self, MatchingStep, DoubleSpinbox(self.pipeFrame, value=DefaultMatchingStep,
                                                  step=DefaultMatchingStep, min=DefaultMatchingStep, decimals=3,
                                                  grid=(row, 1)))
        row += 1
        finalToleranceLabel = Label(self.pipeFrame, FinalMatchingTolerance, grid=(row, 0))
        setattr(self, FinalMatchingTolerance, DoubleSpinbox(self.pipeFrame, value=DefaultFinalTolerance,
                                                            step=DefaultMatchingStep, min=DefaultInitialTolerance,
                                                            decimals=3,
                                                            grid=(row, 1)))

        # TODO add peakList index choice and engine method

        self._updateWidgets()

    def _updateWidgets(self):
        self._setSpectrumGroupPullDowns(SGVarNames, headerText='None', headerEnabled=True, )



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
                InitialMatchingTolerance: DefaultInitialTolerance,
                MatchingStep: DefaultMatchingStep,
                FinalMatchingTolerance:DefaultFinalTolerance,
                TargetPeakListIndex:DefaultTargetPeakListIndex,
                ReferencePeakListIndex:DefaultReferencePeakListIndex
                }


    def runPipe(self, spectra):
        '''
        :param spectra: inputData
        :return: spectra
        # tbd: in theory this pipe should return a df or dataset
        '''

        controlSpectrumGroup = self._getSpectrumGroup(self._kwargs[ControlSpectrumGroup])
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[TargetSpectrumGroup])
        initialLimitRange = float(self._kwargs[InitialMatchingTolerance])
        matchingStep = float(self._kwargs[MatchingStep])
        maxLimitRange = float(self._kwargs[FinalMatchingTolerance])

        if self.project is not None:
            if None not in [controlSpectrumGroup, targetSpectrumGroup]:
                if not len(controlSpectrumGroup.spectra) == len(targetSpectrumGroup.spectra):
                    getLogger().warning(
                        '%s: Spectra count missmatched between SpectrumGroups. Pipe aborted ' % PipeName)
                    return spectra

                peakMatches1D = _createMatchDF(controlSpectrumGroup, targetSpectrumGroup,
                                               limitRange=initialLimitRange,
                                               maxLimitRange = maxLimitRange,
                                               step=matchingStep)
                # create dataset
                date = datetime.datetime.now().strftime("%y-%m-%d-%H-%M")
                runName = self.pipeline.pipelineName + '_' + date
                dataset =  _newDSfromDF(peakMatches1D, self.project, runName)
                return spectra

SetupScreeningDatasetPipe.register()  # Registers the pipe in the pipeline
