#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2022"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2022-07-27 15:40:58 +0100 (Wed, July 27, 2022) $"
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
