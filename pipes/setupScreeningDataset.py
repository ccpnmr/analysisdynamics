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
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchPositions import matchReferenceToTarget
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchesObjects import PeakMatches1D, _newDSfromDF , _getUniqueID
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingVariables as mv
from ccpn.AnalysisScreen.lib.experimentAnalysis.comparePeaks import simplePercentageChange
from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _getReferencesFromSample
import pandas as pd
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingAlgorithms import NearestMatch, match1Dpeaks, DTWMatch, KmeansMatch,  MatAlignMatch
# from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.ConfidenceScoreDataBuilder import _getConfidenceScore

########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################

#Todo: add empty dataframe, add dataframe only with target peaks but without matches. Ready for a full manual analysis.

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

def _fillCommonPeakProperies(pdRow, prefix, peak):
    pdRow[prefix + mv.Peak + mv.Pid] = peak.pid
    pdRow[prefix + mv.Peak + mv.Height] = peak.height
    pdRow[prefix + mv.Peak + mv.Position] = peak.position[0]
    pdRow[prefix + mv.Peak + mv.LW] = peak.lineWidths[0]
    pdRow[prefix + mv.Peak + mv.Volume] = peak.volume
    pdRow[prefix + mv.Pid] = peak.peakList.spectrum.pid
    pdRow[prefix + mv.PeakList+mv.Pid] = peak.peakList.pid
    pdRow[prefix + mv.Colour] = peak.peakList.spectrum.sliceColour

def _fillCommonPeakProperiesOnRowDict(pdRow, referencePeak, controlPeak, targetPeak):
    for peak, prefix in zip([referencePeak, controlPeak, targetPeak], [mv.Reference_, mv.Control_, mv.Target_]):
        _fillCommonPeakProperies(pdRow, prefix, peak)

def _fillPeakMatches1D(peakMatches1D, referencePeak, controlPeak, targetPeak, matchingClassifier, refTarDeltaShiftTolerance=0.5):
    pdRow = peakMatches1D.getRowTemplate()
    _fillCommonPeakProperiesOnRowDict(pdRow, referencePeak, controlPeak, targetPeak)
    targetSpectrum = targetPeak.peakList.spectrum
    pdRow[mv.SpectrumHit_Name] = targetSpectrum.name  # spectrumHit Info are derived from targetSpectrum
    pdRow[mv.ExperimentType_Name] = targetSpectrum.experimentType
    if targetSpectrum.sample: pdRow[mv.Sample_Name] = targetSpectrum.sample.name
    pdRow[mv.SpectrumHit_PeakScore] = simplePercentageChange(controlPeak.height, targetPeak.height)
    reftarDeltaShift = referencePeak.position[0] - targetPeak.position[0]
    pdRow[mv.Reference_PeakDeltaShift] = reftarDeltaShift
    pdRow[mv.Reference_PeakAbsDeltaShift] = abs(reftarDeltaShift)
    prediction, pl, score = _getConfidenceScore(matchingClassifier, referencePeak, targetPeak, refOvT=0.01, tarOvT=0.001)
    pdRow[mv.Reference_PeakMatchScore] = prediction
    pdRow[mv.Reference_PeakIsConfirmed] = False
    pdRow[mv.Reference_Similarity] = None
    pdRow[mv.Reference_ShiftedOverTolerance] = abs(reftarDeltaShift)>refTarDeltaShiftTolerance
    peakMatches1D.loc[_getUniqueID()] = pdRow  # add row to df

def _fillPartiallyPeakMatches1D(peakMatches1D, controlPeak, targetPeak):
    pdRow = peakMatches1D.getRowTemplate()
    for peak, prefix in zip([controlPeak, targetPeak], [mv.Control_, mv.Target_]):
        _fillCommonPeakProperies(pdRow, prefix, peak)
    targetSpectrum = targetPeak.peakList.spectrum
    pdRow[mv.SpectrumHit_Name] = targetSpectrum.name  # spectrumHit Info are derived from targetSpectrum
    pdRow[mv.ExperimentType_Name] = targetSpectrum.experimentType
    if targetSpectrum.sample: pdRow[mv.Sample_Name] = targetSpectrum.sample.name
    pdRow[mv.SpectrumHit_PeakScore] = simplePercentageChange(controlPeak.height, targetPeak.height)
    pdRow[mv.Reference_PeakIsConfirmed] = False
    peakMatches1D.loc[_getUniqueID()] = pdRow  # add row to df


def _getMatchedReferenceAndTargetPeaks(peakMatches1D, referencePeaks, targetPeaks, controlPeakList,
                                       targetPeakList, matchingClassifier):
    refTargMatches = match1Dpeaks(referencePeaks, targetPeaks, engine=NearestMatch)
    matchedReferencePeaks = []
    matchedTargetPeaks = []
    controlPeaks = []
    for refTargMatchedPair in refTargMatches:
        referencePeak, matchedTargetPeak = refTargMatchedPair
        for i, (controlPeak, targetPeak) in enumerate(zip(controlPeakList.peaks, targetPeakList.peaks)):
            if matchedTargetPeak == targetPeak:
                _fillPeakMatches1D(peakMatches1D, referencePeak, controlPeak, targetPeak, matchingClassifier)
                matchedReferencePeaks.append(referencePeak)
                matchedTargetPeaks.append(matchedTargetPeak)
                controlPeaks.append(controlPeak)
    return matchedReferencePeaks, matchedTargetPeaks

def _getMatchingScoreClassifier():
    from ccpn.util.Path import aPath
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching import trainingSets
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.ConfidenceScoreDataBuilder import \
        ScreenMatchFeatures as smf
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.Classifier import MatchingClassifier, \
        DefaultClassifiersInputs, RandomForestClassifier, DecisionTreeClassifier
    from os import path
    trainingFilesPath = aPath(trainingSets.__file__)
    directory = str(trainingFilesPath.parent)
    testTrainingFile = path.join(directory, '19F_1.xlsx')
    df = MatchingClassifier.readTrainingDataset(testTrainingFile)
    _smf = smf()
    dd = DefaultClassifiersInputs.get(DecisionTreeClassifier)
    mc = MatchingClassifier(DecisionTreeClassifier, **dd)
    mc.setTrainingData(df, fit=True)
    return mc

def _getConfidenceScore(matchingClassifier, referencePeak, targetPeak, refOvT=0.01, tarOvT=0.001):

    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.ConfidenceScoreDataBuilder import ScreenMatchFeatures as sm
    labelsDict = sm().getLabelsDict()
    testData = sm.getFeaturesData(referencePeak, targetPeak, refOvT, tarOvT)
    testData = testData[testData.columns[0:-1]]
    predictions = matchingClassifier.predict(testData)
    score = matchingClassifier.score()
    if len(predictions)==1:
        predictedLabel = labelsDict.get(predictions[0])
        return (predictions[0], predictedLabel, score)
    return (predictions, [labelsDict.get(i) for i in predictions], score)

def _calculateMatchingScores(project, peakMatches1D, refOvT=0.01, tarOvT=0.001):
    # getLogger().info('Calculating Matching scores...')
    _targetPeaks = peakMatches1D[mv.Target_PeakPid].map(lambda x: project.getByPid(x)).values
    _referencePeaks = peakMatches1D[mv.Target_PeakPid].map(lambda x: project.getByPid(x)).values
    # predictions, PredicLabels,  score = _getConfidenceScore(_referencePeaks, _targetPeaks, refOvT, tarOvT)
    # peakMatches1D[mv.Reference_PeakMatchScore] = predictions

def _createMatchDF(controlSpectrumGroup, targetSpectrumGroup, matchingEngine=NearestMatch, shiftTolerance=0.1, **kwargs):
    project = controlSpectrumGroup.project
    peakMatches1D = PeakMatches1D()
    matchingClassifier = _getMatchingScoreClassifier()
    getLogger().info('Matching spectra')
    for controlSpectrum, targetSpectrum in tqdm(zip(controlSpectrumGroup.spectra, targetSpectrumGroup.spectra), total=len(targetSpectrumGroup.spectra)):
        controlPeakList = controlSpectrum.peakLists[DefaultPeakListIndice]
        targetPeakList = targetSpectrum.peakLists[DefaultPeakListIndice]
        if not len(controlPeakList.peaks) == len(targetPeakList.peaks):
            getLogger().warning('%s: Peak count mismatched between peakLists: %s,%s. This functionality will be available soon'
                % (PipeName, controlPeakList.pid, targetPeakList.pid))
            continue
        references = _getReferencesFromSample(targetSpectrum)
        if len(references) == 0:
            getLogger().warning('No references found for %s. Nothing to match' % str(targetSpectrum.pid))
        referencePeaks = [peak for reference in references for peak in reference.peakLists[DefaultPeakListIndice].peaks]
        targetPeaks = targetSpectrum.peakLists[DefaultPeakListIndice].peaks
        controlPeaks = controlSpectrum.peakLists[DefaultPeakListIndice].peaks
        # match and fill dataframe
        matchedReferencePeaks, matchedTargetPeaks = _getMatchedReferenceAndTargetPeaks(peakMatches1D, referencePeaks,
                                                                                       targetPeaks, controlPeakList,
                                                                                       targetPeakList, matchingClassifier)
        # add unmatched References
        unmatchedReferencePeaks = [p for p in referencePeaks if p not in matchedReferencePeaks]
        if len(unmatchedReferencePeaks)>0:
            getLogger().info('%s Reference peak(s) were un-matched to %s' %(len(unmatchedReferencePeaks), targetSpectrum.pid))
        for refPeak in unmatchedReferencePeaks:
            pdRow = peakMatches1D.getRowTemplate()
            _fillCommonPeakProperies(pdRow, mv.Reference_, refPeak)
            peakMatches1D.loc[_getUniqueID()] = pdRow  # add row to df

        # add unmatched Target-Control peaks
        unmatchedTargetPeaks = []
        unmatchedControlPeaks = []
        for controlPeak, targetPeak in zip(controlPeaks, targetPeaks):
            if targetPeak not in (list(set(matchedTargetPeaks))):
                unmatchedTargetPeaks.append(targetPeak)
                unmatchedControlPeaks.append(controlPeak)
                _fillPartiallyPeakMatches1D(peakMatches1D, controlPeak, targetPeak)
        # project.deleteObjects(*unmatchedTargetPeaks)
        # project.deleteObjects(*unmatchedControlPeaks)

        if len(unmatchedTargetPeaks)>0:
            getLogger().info('%s peak(s) from %s were not matched to any reference peaks' %(len(unmatchedTargetPeaks), targetSpectrum.pid))

    peakMatches1D.__class__ = PeakMatches1D
    peakMatches1D._applyID()
    return peakMatches1D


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

        # self.indPeakListsLabel = Label(self.pipeFrame, PeakListIndice, grid=(row, 0))
        # setattr(self, PeakListIndice, Label(self.pipeFrame, 'Last created (Default)', grid=(row, 1)))
        #
        #
        # row += 1
        # minimumToleranceLabel = Label(self.pipeFrame, InitialMatchingTolerance, grid=(row, 0))
        # setattr(self, InitialMatchingTolerance, DoubleSpinbox(self.pipeFrame, value=DefaultInitialTolerance,
        #                                                       step=DefaultMatchingStep, min=DefaultInitialTolerance,
        #                                                       decimals=3,
        #                                                       grid=(row, 1)))
        # row += 1
        # stepLabel = Label(self.pipeFrame, MatchingStep, grid=(row, 0))
        # setattr(self, MatchingStep, DoubleSpinbox(self.pipeFrame, value=DefaultMatchingStep,
        #                                           step=DefaultMatchingStep, min=DefaultMatchingStep, decimals=3,
        #                                           grid=(row, 1)))
        # row += 1
        # finalToleranceLabel = Label(self.pipeFrame, FinalMatchingTolerance, grid=(row, 0))
        # setattr(self, FinalMatchingTolerance, DoubleSpinbox(self.pipeFrame, value=DefaultFinalTolerance,
        #                                                     step=DefaultMatchingStep, min=DefaultInitialTolerance,
        #                                                     decimals=3,
        #                                                     grid=(row, 1)))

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
                # PeakProperty: DefaultPeakProperty,
                # InitialMatchingTolerance: DefaultInitialTolerance,
                # MatchingStep: DefaultMatchingStep,
                # FinalMatchingTolerance:DefaultFinalTolerance,
                # TargetPeakListIndex:DefaultTargetPeakListIndex,
                # ReferencePeakListIndex:DefaultReferencePeakListIndex
                }


    def runPipe(self, spectra):
        '''
        :param spectra: inputData
        :return: spectra
        # tbd: in theory this pipe should return a df or dataset
        '''

        controlSpectrumGroup = self._getSpectrumGroup(self._kwargs[ControlSpectrumGroup])
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[TargetSpectrumGroup])
        # initialLimitRange = float(self._kwargs[InitialMatchingTolerance])
        # matchingStep = float(self._kwargs[MatchingStep])
        # maxLimitRange = float(self._kwargs[FinalMatchingTolerance])

        if self.project is not None:
            if None not in [controlSpectrumGroup, targetSpectrumGroup]:
                if not len(controlSpectrumGroup.spectra) == len(targetSpectrumGroup.spectra):
                    getLogger().warning(
                        '%s: Spectra count missmatched between SpectrumGroups. Pipe aborted ' % PipeName)
                    return spectra

                peakMatches1D = _createMatchDF(controlSpectrumGroup, targetSpectrumGroup,)
                # create dataset
                date = datetime.datetime.now().strftime("%y-%m-%d-%H-%M")
                runName = self.pipeline.pipelineName + '_' + date
                dataset =  _newDSfromDF(peakMatches1D, self.project, runName)
                return spectra

SetupScreeningDatasetPipe.register()  # Registers the pipe in the pipeline
