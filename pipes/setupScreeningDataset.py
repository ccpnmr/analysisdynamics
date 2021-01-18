#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2021-01-18 18:15:45 +0000 (Mon, January 18, 2021) $"
__version__ = "$Revision: 3.0.3 $"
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
from ccpn.ui.gui.widgets.PulldownList import PulldownList

#### NON GUI IMPORTS
import datetime
from tqdm import tqdm
from ccpn.util.Logging import getLogger
from ccpn.framework.lib.pipeline.PipeBase import SpectraPipe, PIPE_SCREEN
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingAlgorithms import NearestMatch,\
    MatchingAlgorithmsNames, MatchingAlgorithmsDict
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchesObjects as mo
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingVariables as mv
from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _getReferencesFromSample

########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################

#Todo: add empty dataframe, add dataframe only with target peaks but without matches. Ready for a full manual analysis.

PipeName = 'Setup Screening dataset'
ReferenceSpectrumGroup = 'Reference_SpectrumGroup'
ControlSpectrumGroup = 'Control_SpectrumGroup'
DisplacerSpectrumGroup = 'Displacer_SpectrumGroup'
TargetSpectrumGroup = 'Target_SpectrumGroup'
SGVarNames = [ReferenceSpectrumGroup, ControlSpectrumGroup, TargetSpectrumGroup, DisplacerSpectrumGroup]
PeakListIndice = 'PeakList_Indice'
MatchingLabel = 'Matching Engine'
DefaultMatching = NearestMatch.name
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

## see more at AnalysisScreen.lib.experimentAnalysis.matching.MatchesObjects

def _createMatchDF(referencesSpectrumGroup, controlSpectrumGroup, targetSpectrumGroup,
                   matchingEngine=NearestMatch, shiftTolerance=0.1,
                   sortSpectra=True, getReferencesFromSample=False, **kwargs):
    project = controlSpectrumGroup.project
    peakMatches1D = mo.PeakMatches1D()
    matchingClassifier = mo._getMatchingScoreClassifier()
    getLogger().info('Matching spectra')
    if sortSpectra:
        referencesSpectrumGroup.sortSpectraByName(reverse=False)
        controlSpectrumGroup.sortSpectraByName(reverse=False)
        targetSpectrumGroup.sortSpectraByName(reverse=False)

    for referenceSpectrum, controlSpectrum, targetSpectrum in tqdm(zip(referencesSpectrumGroup.spectra, controlSpectrumGroup.spectra,
                                                    targetSpectrumGroup.spectra), total=len(targetSpectrumGroup.spectra)):
        controlPeakList = controlSpectrum.peakLists[DefaultPeakListIndice]
        targetPeakList = targetSpectrum.peakLists[DefaultPeakListIndice]
        if not len(controlPeakList.peaks) == len(targetPeakList.peaks):
            getLogger().warning('%s: Peak count mismatched between peakLists: %s,%s. This functionality will be available soon'
                % (PipeName, controlPeakList.pid, targetPeakList.pid))
            continue
        if getReferencesFromSample:
            references = _getReferencesFromSample(targetSpectrum)
        else:
            references = [referenceSpectrum]
        if len(references) == 0:
            getLogger().warning('No references found for %s. Nothing to match' % str(targetSpectrum.pid))
        referencePeaks = [peak for reference in references for peak in reference.peakLists[DefaultPeakListIndice].peaks]
        targetPeaks = targetSpectrum.peakLists[DefaultPeakListIndice].peaks
        controlPeaks = controlSpectrum.peakLists[DefaultPeakListIndice].peaks
        # targetPeaks = [pk for pk in targetPeaks if pk.figureOfMerit > 0]
        # controlPeaks = [pk for pk in controlPeaks if pk.figureOfMerit > 0]
        # match and fill dataframe
        matchedReferencePeaks, matchedTargetPeaks = mo._getMatchedReferenceAndTargetPeaks(peakMatches1D, referencePeaks,
                                                                                       targetPeaks, controlPeakList,
                                                                                       targetPeakList, matchingClassifier,
                                                                                       matchingEngine=matchingEngine)
        # add unmatched References
        unmatchedReferencePeaks = [p for p in referencePeaks if p not in matchedReferencePeaks]
        # if len(unmatchedReferencePeaks)>0:
        #     getLogger().info('%s Reference peak(s) were un-matched to %s' %(len(unmatchedReferencePeaks), targetSpectrum.pid))
        for refPeak in unmatchedReferencePeaks:
            pdRow = peakMatches1D.getRowTemplate()
            if refPeak.figureOfMerit >0:
                mo._fillCommonPeakProperies(pdRow, mv.Reference_, refPeak)
                peakMatches1D.loc[mo._getUniqueID()] = pdRow  # add row to df

        # add unmatched Target-Control peaks
        unmatchedTargetPeaks = []
        unmatchedControlPeaks = []
        for controlPeak, targetPeak in zip(controlPeaks, targetPeaks):
            if targetPeak not in (list(set(matchedTargetPeaks))):
                if (controlPeak.figureOfMerit > 0 and targetPeak.figureOfMerit > 0):
                    unmatchedTargetPeaks.append(targetPeak)
                    unmatchedControlPeaks.append(controlPeak)
                    mo._fillPartiallyPeakMatches1D(peakMatches1D, controlPeak, targetPeak)
        # project.deleteObjects(*unmatchedTargetPeaks)
        # project.deleteObjects(*unmatchedControlPeaks)

        # if len(unmatchedTargetPeaks)>0:
        #     getLogger().info('%s peak(s) from %s were not matched to any reference peaks' %(len(unmatchedTargetPeaks), targetSpectrum.pid))

    peakMatches1D.__class__ = mo.PeakMatches1D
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

        self.matchingLabel = Label(self.pipeFrame, MatchingLabel, grid=(row, 0))
        setattr(self, MatchingLabel, PulldownList(self.pipeFrame, texts=MatchingAlgorithmsNames,
                                                  grid=(row, 1)))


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
                ReferenceSpectrumGroup: 'ReferenceSpectrumGroup.pid',
                ControlSpectrumGroup: 'ControlSpectrumGroup.pid',  # this will be replaced by the SG pid in the gui
                TargetSpectrumGroup: 'TargetSpectrumGroup.pid',
                DisplacerSpectrumGroup: 'DisplacerSpectrumGroup.pid',
                MatchingLabel: DefaultMatchingEngine,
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
        referencesSpectrumGroup = self._getSpectrumGroup(self._kwargs[ReferenceSpectrumGroup])
        controlSpectrumGroup = self._getSpectrumGroup(self._kwargs[ControlSpectrumGroup])
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[TargetSpectrumGroup])
        displacerSpectrumGroup = self._getSpectrumGroup(self._kwargs[DisplacerSpectrumGroup])
        matchingEngineName = self._kwargs[MatchingLabel]
        matchingEngine = MatchingAlgorithmsDict.get(matchingEngineName)
        # initialLimitRange = float(self._kwargs[InitialMatchingTolerance])
        # matchingStep = float(self._kwargs[MatchingStep])
        # maxLimitRange = float(self._kwargs[FinalMatchingTolerance])

        if self.project is not None:
            if None not in [controlSpectrumGroup, targetSpectrumGroup]:
                if not len(controlSpectrumGroup.spectra) == len(targetSpectrumGroup.spectra):
                    getLogger().warning(
                        '%s: Spectra count missmatched between SpectrumGroups. Pipe aborted ' % PipeName)
                    return spectra

                print('using, matchingEngine:', matchingEngine)
                peakMatches1D = _createMatchDF(referencesSpectrumGroup, controlSpectrumGroup, targetSpectrumGroup,
                                               matchingEngine=matchingEngine)
                sgDataFrame = mo.SGDataFrame()
                if referencesSpectrumGroup:
                    sgDataFrame[mv.Reference_SgPid] = [referencesSpectrumGroup.pid]
                if controlSpectrumGroup:
                    sgDataFrame[mv.Control_SgPid] = [controlSpectrumGroup.pid]
                if targetSpectrumGroup:
                    sgDataFrame[mv.Target_SgPid] = [targetSpectrumGroup.pid]
                if displacerSpectrumGroup:
                    sgDataFrame[mv.Displacer_SgPid] = [displacerSpectrumGroup.pid]

                # create dataset
                date = datetime.datetime.now().strftime("%y-%m-%d-%H-%M")
                runName = self.pipeline.pipelineName + '_' + date
                dataset =  mo._newDSfromDF(peakMatches1D, self.project, runName, sgDataFrame=sgDataFrame)
                return spectra

SetupScreeningDatasetPipe.register()  # Registers the pipe in the pipeline
