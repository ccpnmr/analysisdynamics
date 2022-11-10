#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2022"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2022-11-10 16:32:15 +0000 (Thu, November 10, 2022) $"
__version__ = "$Revision: 3.1.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2020-08-7 09:30:25 +0000 (Fri, August 7, 2020) $"
#=========================================================================================
# Start of code
#=========================================================================================

from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _getReferencesFromSample
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.HitAnalysisLib import _findClosestShifts
import numpy as np
import pandas as pd
import abc
from collections import OrderedDict as od
from tqdm import tqdm
from ccpn.core.Peak import Peak



def calculateError2(deltaRC, snrControl, intraOverlaps, interOverlapsCount, _power=-2, interOverlapsCountFactor=5):

    # E =  abs(deltaRC) * √∑ sum(IntraOverlaps + InterOverlaps)^2 + snrControl^-2
    intraOverlaps = np.array(intraOverlaps).astype(float)
    intraOverlapsSum = np.sum(intraOverlaps)
    interOverlapsCount = float(interOverlapsCount)*interOverlapsCountFactor
    totalOverlapsCount = intraOverlapsSum + interOverlapsCount

    E = abs(deltaRC) * np.sqrt((float(snrControl)**-2 + totalOverlapsCount**2 ))
    return E

# ccpn project 19F dataset1

OTHERLIMIT = 1 # tolerance for a searching region of overlap in ppm limit for unkwnow isotopeCodes

class MatchingPeaksError(object):

    def __init__(self, matchingPeak,
                 matchedPeak,
                 otherPeaks=[],
                 ):
        if not isinstance(matchedPeak, Peak):
            raise RuntimeError('Provide a peak for the "matchedPeak" arg.')
        if not isinstance(matchingPeak, Peak):
            raise RuntimeError('Provide a peak for the "matchedPeak" arg.')
        self.matchingPeak = matchingPeak
        self.matchedPeak = matchedPeak
        self.otherPeaks = [p for p in otherPeaks if p is not None and isinstance(p, Peak)]
        self._limitsByIsotopeCode = {
                                                    '1H'    : 0.02,
                                                    '19F'   : 0.05,
                                                    '13C'   : 0.5,
                                                    '15N'   : 0.2
                                                    }
        self._matchingSpectrum = matchingPeak.spectrum
        self._matchedSpectrum = matchedPeak.spectrum
        self._otherSpectra = [p.spectrum for p in self.otherPeaks if isinstance(p, Peak)]

    def setLimitsByIsotopeCode(self, limits:dict):
        self._limitsByIsotopeCode.update(limits)

    def _getLimitsByAxisCodes(self, peak, axisCodes):
        """ Given a peak, get the spectrum axisCodes,
            map the spectrum IsotopeCode to the internal
            tolerance limits
        """
        limits = []
        isotopeCodes = peak.spectrum.getByAxisCodes('isotopeCodes', axisCodes)
        for isotopeCode in isotopeCodes:
            value = self._limitsByIsotopeCode.get(isotopeCode, OTHERLIMIT)
            limits.append(value)
        return limits

    def _getNonZero(self, value):
        if value == 0:
            return np.nextafter(0, 1)
        return value

    def _getDeltaMatchedPeaks(self):
        # TODO check they are compatible
        matchingArray = np.array(self.matchingPeak.position)
        matchedArray = np.array(self.matchedPeak.position)
        return abs(matchingArray-matchedArray)

    @staticmethod
    def _getPeaksCountWithLimits(origPeak, destPeak, axisCodes, searchingRegion):
        _all = np.array([np.array(p.getByAxisCodes('position', axisCodes)) for p in origPeak.peakList.peaks])
        pos = np.array(destPeak.getByAxisCodes('position', axisCodes))
        deltas = np.abs(_all) - np.abs(pos)
        withinLimitsBools = np.all(np.abs(deltas) <= np.array(searchingRegion), axis=1)
        return np.sum(withinLimitsBools)

    def _getIntraOverlaps(self):
        # intra-overlaps count. Peaks within a distance in the same peaklist
        # Ordered as overlapped in matchingPeak, matchedPeak, others peaklists
        # TODO expand  peaks if the matchingPeak.referenceSpectra is part of  a mixture
        intraOverlaps = []

        for p in [self.matchingPeak, self.matchedPeak] + self.otherPeaks:
            sp = p.spectrum
            axisCodes = sp.axisCodes
            searchingRegion = self._getLimitsByAxisCodes(p, axisCodes)
            _c = self._getPeaksCountWithLimits(p, p, axisCodes, searchingRegion)
            intraOverlaps.append(_c)
        return intraOverlaps

    def _getOtherMaxima(self):
        """Get unpicked maxima. Only 1D for now """
        if not self._matchingSpectrum.dimensionCount == 1:
            return 0
        if not self._matchedSpectrum.dimensionCount == 1:
            return 0
        from ccpn.core.lib.peakUtils import _1DregionsFromLimits, _getAdjacentPeakPositions1D, find_nearest
        from ccpn.core.lib.PeakPickers.PeakPicker1D import _find1DMaxima
        xR = self._matchingSpectrum.positions
        yR = self._matchingSpectrum.intensities
        xC = self._matchedSpectrum.positions
        yC = self._matchedSpectrum.intensities
        xRf, yRf = _1DregionsFromLimits(xR, yR, [self.matchingPeak.position[0],
                                                 self.matchedPeak.position[0]])
        mVR, minVR = _find1DMaxima(yRf, xRf,
                                   positiveThreshold=self._matchingSpectrum.noiseLevel,
                                   negativeThreshold=self._matchingSpectrum.negativeNoiseLevel,
                                   findNegative=self.matchingPeak.height < 0)
        interRefMaximaCount = len(mVR + minVR)
        # do for the control
        xC_filtered, yC_filtered = _1DregionsFromLimits(xC, yC,
                                                        [self.matchingPeak.position[0],
                                                         self.matchedPeak.position[0]])
        mVC, minVC = _find1DMaxima(yC_filtered, xC_filtered,
                                   positiveThreshold=self._matchedSpectrum.noiseLevel,
                                   negativeThreshold=self._matchedSpectrum.negativeNoiseLevel,
                                   findNegative=self.matchedPeak.height < 0)
        interContMaximaCount = len(mVC + minVC)
        return interContMaximaCount + interRefMaximaCount

    def _areCompatibleSpectra(self, sp1, sp2):
        return  sp1.axisCodes == sp2.axisCodes

    def _getInterOverlaps(self):
        # inter-overlaps count.
        # Peaks  or other maxima between the matched reference and control  spectra.
        interOverlapsCount = 0
        unpickedMaximaCount = self._getOtherMaxima()
        interOverlapsCount += unpickedMaximaCount
        # add the already picked
        matchingSpectrum = self._matchingSpectrum
        matchedSpectrum = self._matchingSpectrum

        if not self._areCompatibleSpectra(matchingSpectrum, matchedSpectrum):
            # do some logging
            return interOverlapsCount

        axisCodes = matchingSpectrum.axisCodes
        deltaMatchedPeaks = np.mean(self._getDeltaMatchedPeaks())
        interRefPeakCount = self._getPeaksCountWithLimits(
                                                        self.matchingPeak, self.matchedPeak,
                                                        axisCodes, deltaMatchedPeaks)
        interContPeakCount = self._getPeaksCountWithLimits(
                                                        self.matchedPeak, self.matchingPeak,
                                                        axisCodes, deltaMatchedPeaks)
        _interOverlapsCount = interRefPeakCount + interContPeakCount
        interOverlapsCount =+ _interOverlapsCount

        return  interOverlapsCount

    def calculateErrorScore(self):

        deltaMatchedPeaks = np.mean(self._getDeltaMatchedPeaks())
        deltaMatchedPeaks = self._getNonZero(deltaMatchedPeaks)
        intraOverlaps = self._getIntraOverlaps()
        interOverlaps = self._getInterOverlaps()
        matchingPeak_SNR = self.matchingPeak.signalToNoiseRatio
        e = calculateError2(deltaMatchedPeaks,
                            snrControl=matchingPeak_SNR,
                            intraOverlaps=intraOverlaps,
                            interOverlapsCount=interOverlaps)
        return e



class ClassifierFeatures(abc.ABC):

    _dataFrame = pd.DataFrame()

    @property
    def labels(self) -> list:
        # your labels in a list of words.
        labels = [str, ...]
        return labels

    @property
    def dataFrame(self):
        # define the dataFrame structure...
        return self._dataFrame

    @dataFrame.setter
    def dataFrame(self, dataFrame):
        self._dataFrame = dataFrame

    @abc.abstractmethod
    def updateDataFrame(self, *args):
        df = self.dataFrame
        # do operation on the df...
        self.dataFrame = df

    @abc.abstractmethod
    def getLabelsDict(self, *args) -> od:
        dd = od()
        for i, label in enumerate(self.labels):
            dd[i] = label
        return dd

    def invertedLabDict(self):
        dd = self.getLabelsDict()
        return dd.__class__(map(reversed, dd.items()))

class ScreenMatchFeatures(ClassifierFeatures):

    ABS_Delta_Reference_TargetPeak_Header = 'ABS_Delta_Reference_TargetPeak'
    # ABS_Delta_Control_TargetPeak_Header = 'ABS_Delta_Control_TargetPeak'
    ReferencePeaks_withinLimit_Header = 'ReferencePeaks_withinLimit'
    TargetPeaks_withinLimit_Header = 'TargetPeaks_withinLimit'
    otherCloserRefPeaksToTargetHeader = 'CloserReferencesPeaks_matched_to_targetPeak'
    ReferencePeak_SNR_Header = 'ReferencePeak_SNR'
    # ControlPeak_SNR_Header = 'ControlPeak_SNR'
    TargetPeak_SNR_Header = 'TargetPeak_SNR'
    Label_value_Header = 'Label_value'
    Label_ID_Header = 'Label_ID'
    UNLIKELY = 'unlikely'
    VERY_LOW = 'very_low'
    LOW = 'low'
    MEDIUM = 'medium'
    HIGH = 'high'
    VERY_HIGH = 'very_high'

    _dataFrame = pd.DataFrame(columns = [
                                         ABS_Delta_Reference_TargetPeak_Header,
                                         otherCloserRefPeaksToTargetHeader,
                                         ReferencePeaks_withinLimit_Header,
                                         TargetPeaks_withinLimit_Header,
                                         ReferencePeak_SNR_Header,
                                         TargetPeak_SNR_Header,
                                         Label_ID_Header,
                                        ])
    @property
    def labels(self):
        matchingLabels = [
                            ScreenMatchFeatures.UNLIKELY,  # 0
                            ScreenMatchFeatures.VERY_LOW,  # 1
                            ScreenMatchFeatures.LOW,       # 2
                            ScreenMatchFeatures.MEDIUM,    # 3
                            ScreenMatchFeatures.HIGH,      # 4
                            ScreenMatchFeatures.VERY_HIGH  # 5
                         ]
        return matchingLabels

    def updateDataFrame(self, referencePeak, targetPeak, referenceOverlapsTolerance = 0.001,
                        targetOverlapsTolerance = 0.005,
                        label_ID = None):
        df = self.dataFrame
        _row = self.getFeaturesData(referencePeak, targetPeak, referenceOverlapsTolerance, targetOverlapsTolerance)
        df = df.append(_row, ignore_index=True)
        self.dataFrame = df
        return df

    def getLabelsDict(self):
        return super().getLabelsDict()

    @staticmethod
    def getFeaturesData(referencePeak, targetPeak,
                        referenceOverlapsTolerance = 0.001,
                        targetOverlapsTolerance = 0.005,
                        label_ID = None):
        '''
        :param referencePeak:
        :param targetPeak:
        :param referenceOverlapsTolerance: consider two peaks overlapped if below this threshold
        :param targetOverlapsTolerance:  consider a match dubious if a target peak has a neighbour peak within this threshold.
        :param label_ID: int 0-5 as the matching label index (0 = Unlikely, 5 = VeryHigh). None Default.
                        This will be set manually eg in the GUI module MatchesTraining.
        :return: dataFrame
        '''
        targetSpectrum = targetPeak.peakList.spectrum
        references = _getReferencesFromSample(targetSpectrum.sample)
        referencesPeaks = [p for reference in references for p in reference.peakLists[-1].peaks] # all peaks in all references for the mixture
        referencesPeakPositions = np.array([p.position[0] for p in referencesPeaks])
        targetPeaks = targetPeak.peakList.peaks
        targetPeakPositions = np.array([p.position[0] for p in targetPeaks])
        #calculations
        absDeltaReferenceTargetPeak = abs(referencePeak.position[0] - targetPeak.position[0])
        referencePeaksWithinLimit = _findClosestShifts(referencesPeakPositions, referencePeak.position[0], absDeltaReferenceTargetPeak+referenceOverlapsTolerance)
        referencePeaksWithinLimitOtherSide = _findClosestShifts(referencesPeakPositions, referencePeak.position[0],
                                                       -absDeltaReferenceTargetPeak-referenceOverlapsTolerance)
        referencePeaksWithinLimit = np.concatenate([referencePeaksWithinLimit, referencePeaksWithinLimitOtherSide])
        otherCloserRefPeaksToTarget = np.sum(referencePeaksWithinLimit<absDeltaReferenceTargetPeak)-1
        referencePeaksWithinLimitCount = len(referencePeaksWithinLimit)-1
        targetPeaksWithinLimitCount= len(_findClosestShifts(targetPeakPositions, targetPeak.position[0], targetOverlapsTolerance)) - 1
        referencePeak_SNR = referencePeak.signalToNoiseRatio
        targetPeak_SNR = targetPeak.signalToNoiseRatio # do not use target. all of this to be refactored

        data = [[absDeltaReferenceTargetPeak,
                otherCloserRefPeaksToTarget,
                referencePeaksWithinLimitCount,
                targetPeaksWithinLimitCount,
                referencePeak_SNR,
                referencePeak_SNR,
                label_ID,],]
        return pd.DataFrame(data, columns=ScreenMatchFeatures._dataFrame.columns)

    @staticmethod
    def getFeaturesDataForPeaks(referencePeaks, targetPeaks,
                        referenceOverlapsTolerance = 0.001,
                        targetOverlapsTolerance = 0.005):
        columns = ScreenMatchFeatures._dataFrame.columns
        dfs = []
        if len(referencePeaks) != len(targetPeaks):
            raise ValueError('Reference and target peaks must be of same length.')
        for referencePeak, targetPeak in tqdm(zip(referencePeaks, targetPeaks)):
            if referencePeak is None or targetPeak is None:
                _df = pd.DataFrame([[None]*len(columns)], columns=columns)
            if referencePeak is not None and targetPeak is not None:
                _df = ScreenMatchFeatures.getFeaturesData(referencePeak, targetPeak,
                                                          referenceOverlapsTolerance, targetOverlapsTolerance)
                dfs.append(_df)
        return pd.concat(dfs)

    def _guessLabelID(self, df):
        '''
        A crude approach of guessing the initial Label
        :param df: 
        :return: df with the estimated labelID (0-5).

        absDeltaReferenceTargetPeak =>  absolute delta shift between the target and the reference peak
        otherCloserRefPeaksToTarget => any other closer reference peaks matching the target peak under examination
        referencePeaksWithinLimit   => how many reference peaks are close-by (overlaps) in a defined limit (Default absDeltaReferenceTargetPeak +/- 0.01 ppm)
        targetPeaksWithinLimit      => how many target peaks are overlapped in a defined limit (Default +/- 0.001 ppm)

        - VERY_HIGH (ID 5):
                absDeltaReferenceTargetPeak   <= 0.01
                otherCloserRefPeaksToTarget   =  0
                referencePeaksWithinLimit     =  0
                targetPeaksWithinLimit        =  0
                referencePeak_SNR             >  5
                targetPeak_SNR                >  3
        
        - HIGH (ID 4):
                absDeltaReferenceTargetPeak   <= 0.05
                otherCloserRefPeaksToTarget   =  0
                referencePeaksWithinLimit     =  0
                targetPeaksWithinLimit        =  0
                referencePeak_SNR             >  4
                targetPeak_SNR                >  3
        
        - MEDIUM (ID 3):
                absDeltaReferenceTargetPeak   <= 0.05
                otherCloserRefPeaksToTarget   =  0
                referencePeaksWithinLimit     <= 1
                targetPeaksWithinLimit        <= 1
                referencePeak_SNR             >  3
                targetPeak_SNR                >  2
        
        - LOW (ID 2):
                absDeltaReferenceTargetPeak   <= 0.1
                otherCloserRefPeaksToTarget   <= 2
                referencePeaksWithinLimit     <= 2  
                targetPeaksWithinLimit        <= 2
                referencePeak_SNR             >  2
                targetPeak_SNR                >  2
        
        - VERY_LOW (ID 1):
                absDeltaReferenceTargetPeak   <= 0.3
                otherCloserRefPeaksToTarget   >  3
                referencePeaksWithinLimit     >  3  
                targetPeaksWithinLimit        >  2
                referencePeak_SNR             >  1
                targetPeak_SNR                >  1
        
        - UNLIKELY (ID 0):
                absDeltaReferenceTargetPeak   > 0.3
                otherCloserRefPeaksToTarget   >  3
                referencePeaksWithinLimit     >  3
                targetPeaksWithinLimit        >  0
                referencePeak_SNR             >  0
                targetPeak_SNR                >  0
        '''
        isLabelFuncts = [self._isLabel0, self._isLabel1, self._isLabel2,
                         self._isLabel3, self._isLabel4, self._isLabel5]
        for i, isLabel in enumerate(isLabelFuncts):
            for ix, row in df.iterrows():
                if isLabel(row)[-1]:
                    df.loc[ix, self.Label_ID_Header] = i
        return df
            
    def _isLabel5(self, df): # VERY_HIGH
        series = [(df[self.ABS_Delta_Reference_TargetPeak_Header] <= 0.01) &
                  (df[self.otherCloserRefPeaksToTargetHeader] == 0) &
                  (df[self.ReferencePeaks_withinLimit_Header] == 0) &
                  (df[self.TargetPeaks_withinLimit_Header] == 0) &
                  (df[self.ReferencePeak_SNR_Header] > 5) &
                  (df[self.TargetPeak_SNR_Header] > 5)]
        return series
    
    def _isLabel4(self, df): # HIGH
        series = [(df[self.ABS_Delta_Reference_TargetPeak_Header] <= 0.05) &
                  (df[self.otherCloserRefPeaksToTargetHeader] == 0) &
                  (df[self.ReferencePeaks_withinLimit_Header] == 0) &
                  (df[self.TargetPeaks_withinLimit_Header] == 0) &
                  (df[self.ReferencePeak_SNR_Header] > 4) &
                  (df[self.TargetPeak_SNR_Header] > 4)]
        return series
    
    def _isLabel3(self, df): # MEDIUM
        series = [(df[self.ABS_Delta_Reference_TargetPeak_Header] <= 0.05) &
                  (df[self.otherCloserRefPeaksToTargetHeader] == 0) &
                  (df[self.ReferencePeaks_withinLimit_Header] <= 1) &
                  (df[self.TargetPeaks_withinLimit_Header] <= 1) &
                  (df[self.ReferencePeak_SNR_Header] > 3) &
                  (df[self.TargetPeak_SNR_Header] > 3)]
        return series
    
    def _isLabel2(self, df): # LOW
        series = [(df[self.ABS_Delta_Reference_TargetPeak_Header] <= 0.1) &
                  (df[self.otherCloserRefPeaksToTargetHeader] <= 2) &
                  (df[self.ReferencePeaks_withinLimit_Header] <= 2) &
                  (df[self.TargetPeaks_withinLimit_Header] <= 2) &
                  (df[self.ReferencePeak_SNR_Header] > 2) &
                  (df[self.TargetPeak_SNR_Header] > 2)]
        return series
    
    def _isLabel1(self, df): # VERY_LOW
        series = [(df[self.ABS_Delta_Reference_TargetPeak_Header] <= 0.3) &
                  (df[self.otherCloserRefPeaksToTargetHeader] > 3) &
                  (df[self.ReferencePeaks_withinLimit_Header] > 3) &
                  (df[self.TargetPeaks_withinLimit_Header] > 2) &
                  (df[self.ReferencePeak_SNR_Header] > 1) &
                  (df[self.TargetPeak_SNR_Header] > 1)]
        return series

    def _isLabel0(self, df): # UNLIKELY
        series = [(df[self.ABS_Delta_Reference_TargetPeak_Header] > 0.3) &
                  (df[self.otherCloserRefPeaksToTargetHeader] > 3) &
                  (df[self.ReferencePeaks_withinLimit_Header] > 3) &
                  (df[self.TargetPeaks_withinLimit_Header] > 0) &
                  (df[self.ReferencePeak_SNR_Header] > 0) &
                  (df[self.TargetPeak_SNR_Header] > 0)]
        return series


def _getConfidenceScore(referencePeaks, targetPeaks, trainingDataFrame=None, refOvT=0.01, tarOvT=0.001):
    from ccpn.util.Path import aPath
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching import trainingSets

    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.Classifier import MatchingClassifier, \
        DefaultClassifiersInputs, RandomForestClassifier, DecisionTreeClassifier
    from os import path
    trainingFilesPath = aPath(trainingSets.__file__)
    directory = str(trainingFilesPath.parent)
    testTrainingFile = path.join(directory, '19F_1.xlsx')
    df = MatchingClassifier.readTrainingDataset(testTrainingFile)

    testData = ScreenMatchFeatures.getFeaturesDataForPeaks(referencePeaks, targetPeaks, refOvT, tarOvT)
    _smf = ScreenMatchFeatures()
    labelsDict = _smf.getLabelsDict()
    testData = testData[df.columns[1:-1]]
    dd = DefaultClassifiersInputs.get(DecisionTreeClassifier)
    mc = MatchingClassifier(DecisionTreeClassifier, **dd)
    mc.setTrainingData(df, fit=True)
    predictions = mc.predict(testData)
    score = mc.score()
    if len(predictions)==1:
        predictedLabel = labelsDict.get(predictions[0])
        return (predictions[0], predictedLabel, score)
    return (predictions, [labelsDict.get(i) for i in predictions], score)

def testScreenMatchFeatures():
    id5 = [0.00, 0, 0, 0, 20, 22, None]
    id4 = [0.03, 0, 0, 0, 15, 17, None]
    id3 = [0.05, 0, 1, 1, 14, 12, None]
    id2 = [0.10, 2, 2, 2, 10, 10, None]
    id1 = [0.23, 4, 4, 3, 9, 9, None]
    id0 = [0.45, 4, 4, 2, 5, 3, None]
    id = [0.0023, 0, 1, 3, 35, 9, None]
    data = [id5, id4, id3, id2, id1, id0, id]
    _df = pd.DataFrame(data, columns=ScreenMatchFeatures._dataFrame.columns)
    cl = ScreenMatchFeatures()
    cl.dataFrame = _df
    cl.dataFrame =  cl._guessLabelID(_df)
    # print(cl.invertedLabDict())
    # print(cl.getLabelsDict())
    print(cl.dataFrame)

# testScreenMatchFeatures()
