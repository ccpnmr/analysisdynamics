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
__dateModified__ = "$dateModified: 2017-07-07 16:32:26 +0100 (Fri, July 07, 2017) $"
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
from ccpn.ui.gui.widgets.PipelineWidgets import GuiPipe
from ccpn.AnalysisScreen.gui.widgets import HitFinderWidgets as hw
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox

#### NON GUI IMPORTS
from ccpn.framework.lib.pipeline.PipeBase import SpectraPipe, PIPE_SCREEN
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchPositions import matchHitToReference, matchReferenceToTarget
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchesObjects import ReferenceName, SpectrumHitName\
    , ReferencePeakListName, SpectrumHitPid, ReferencePid, ReferencePeakListPid, SampleName, ExperimentTypeName,\
    MatchedPeakPid, PeakMerit, ReferenceMerit, SpectrumHitMerit, ReferenceTotalPeaksCount


from ccpn.AnalysisScreen.lib.experimentAnalysis.NewHit import _addNewHit, _getReferencesFromSample
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchesObjects import ReferenceMatches1D
from ccpn.AnalysisScreen.pipes.HitsOutput import hitsToDataFrame
from ccpn.core.SpectrumHit import SpectrumHit
import datetime

########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################


## Widget variables and/or _kwargs keys
ReferenceSpectrumGroup = 'Reference_SpectrumGroup'
Control_SpectrumGroup = 'Control_SpectrumGroup'
Target_SpectrumGroup = 'Target_SpectrumGroup'
SC_as_Refs = 'Use_SampleComponents_as_References'
SGVarNames = [Target_SpectrumGroup]

MatchPeaksWithin = 'Match_Peaks_Within_(ppm)'
RefPLIndex = 'Reference_PeakList'
TargetPeakListIndex = 'Target_PeakList'

## defaults

DefaultMinDist = 0.01
DefaultPeakListIndex = -1

## PipeName
PipeName = 'Hit Finder'


########################################################################################################################
##########################################      ALGORITHM       ########################################################
########################################################################################################################

## See AnalysisScreen Lib

########################################################################################################################
##########################################     GUI PIPE    #############################################################
########################################################################################################################


class HitFinderGuiPipe(GuiPipe):
    pipeName = PipeName


    def __init__(self, name=pipeName, parent=None, project=None, **kwds):
        super(HitFinderGuiPipe, self)
        GuiPipe.__init__(self, parent=parent, name=name, project=project, **kwds)
        self._parent = parent

        row = 0
        hw._addSGpulldowns(self, row, SGVarNames)
        row += len(SGVarNames)

        # add experiment type
        row += 1
        minimumDistanceLabel = Label(self.pipeFrame, MatchPeaksWithin, grid=(row, 0))
        setattr(self, MatchPeaksWithin, DoubleSpinbox(self.pipeFrame, value=DefaultMinDist,
                                                     step=DefaultMinDist, min=DefaultMinDist, decimals=3,
                                                     grid=(row, 1)))

        self._updateWidgets()

    def _updateWidgets(self):
        self._setSpectrumGroupPullDowns(SGVarNames, headerText='None', headerEnabled=True, )


########################################################################################################################
##########################################       PIPE      #############################################################
########################################################################################################################


class HitFinder(SpectraPipe):
    guiPipe = HitFinderGuiPipe
    pipeName = PipeName
    pipeCategory = PIPE_SCREEN

    _kwargs = {
        Target_SpectrumGroup: 'spectrumGroup.pid',
        MatchPeaksWithin: DefaultMinDist,
        }

    def runPipe_old(self, spectra):
        '''
        :param spectra: inputData
        :return: same spectra after finding hits. The spectra should be the same
        '''
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[Target_SpectrumGroup])
        minimumDistance = float(self._kwargs[MatchPeaksWithin])

        spectrumHits = []
        for targetSpectrum in targetSpectrumGroup.spectra:
            references = _getReferencesFromSample(targetSpectrum)
            if len(references) == 0:
                print('No references found', ' Nothing to match')

            if len(targetSpectrum.peakLists) > 0:
                matchedRef = matchHitToReference(targetSpectrum, references,
                                                 initialLimitRange=0.01,
                                                 maxLimitRange = 2,
                                                 refPeakListIndex=-1,
                                                 targetPeakListIndex=-1)  # 1

                matchedRef = [i for hit in matchedRef for i in hit]
                spectrumHit = _addNewHit(targetSpectrum, matchedRef)
                spectrumHits.append(spectrumHit)

        # create dataset
        date = datetime.datetime.now().strftime("%y-%m-%d-%H-%M")
        df = hitsToDataFrame(self.project, spectrumHits)
        runName = self.pipeline.pipelineName+'_'+date
        dataSet = self.project.newDataSet(title=runName)
        ccpnData = dataSet.newData(name='hits', attachedObjectPid=dataSet.pid)
        ccpnData.setParameter(SpectrumHit.className, df)
        return spectra

    def runPipe(self, spectra):
        '''
        :param spectra: inputData
        :return: same spectra after finding hits. The spectra should be the same
        '''
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[Target_SpectrumGroup])
        minimumDistance = float(self._kwargs[MatchPeaksWithin])

        spectrumHits = []

        referenceMatches1D = ReferenceMatches1D()
        allReferences = [ref for targetSpectrum in targetSpectrumGroup.spectra
                         for ref in _getReferencesFromSample(targetSpectrum)]

        referenceMatches1D._setIndexFromPids(allReferences)

        peakMatchesDFs = []
        for targetSpectrum in targetSpectrumGroup.spectra:
            references = _getReferencesFromSample(targetSpectrum)

            if len(references) == 0:
                print('No references found', ' Nothing to match')

            for reference in references:
                # match the peaks
                print('Matching reference %s to target %s' % (reference.pid, targetSpectrum.pid))
                peakMatches1D = matchReferenceToTarget(reference, targetSpectrum,
                                            limitRange=0.01, maxLimitRange=1,
                                            matchTargetOnlyOnce=False, matchingEngine='ClosestChemicalShift',
                                            refPeakListIndex=-1, targetPeakListIndex=-1)
                referenceMatches1DRow = referenceMatches1D.getRowByIndex(reference.pid)
                referenceMatches1DRow[ReferenceName] = reference.name
                referenceMatches1DRow[SpectrumHitPid] = targetSpectrum.pid
                referenceMatches1DRow[SpectrumHitName] = targetSpectrum.name
                if targetSpectrum.sample is not None:
                    referenceMatches1DRow[SampleName] = targetSpectrum.sample.name

                referenceMatches1DRow[ExperimentTypeName] = targetSpectrum.experimentType
                peakMatchesDFs.append(peakMatches1D)

        # create dataset
        date = datetime.datetime.now().strftime("%y-%m-%d-%H-%M")
        runName = self.pipeline.pipelineName+'_'+date
        dataSet = self.project.newDataSet(title=runName)
        ccpnData = dataSet.newData(name='hits', attachedObjectPid=dataSet.pid)
        ccpnData.setParameter(referenceMatches1D.parameterDataKey, referenceMatches1D)
        for peakMatchesDf in peakMatchesDFs:
            ccpnData.setParameter(peakMatchesDf.parameterDataKey, peakMatchesDf)

        self.populateReferenceMatchesDF(self.project, referenceMatches1D, peakMatchesDFs)
        return spectra # probably this should return the dataset instead.


    def populateReferenceMatchesDF(self, project, referenceMatches1D, peakMatchesDFs):
        from ccpn.core.SpectrumHit import _getReferenceLevel, scoreHit, _norm, _grade, _scoreHits

        for peakMatchesDf in peakMatchesDFs:
            reference = project.getByPid(peakMatchesDf.parameterDataKey)
            if reference:
                referenceMatches1DRow = referenceMatches1D.getRowByIndex(reference.pid)
                referenceMerits = peakMatchesDf[PeakMerit].values
                print(referenceMerits)
                referenceMeritScore = referenceMerits.sum() or 0
                referenceMatches1DRow[ReferenceMerit] = referenceMeritScore
                referenceMatches1DRow[ReferenceTotalPeaksCount] = len(peakMatchesDf)


HitFinder.register()  # Registers the pipe in the pipeline
