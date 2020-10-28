import pandas as pd
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingVariables as mv
import ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis as pa
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchesObjects as mo
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.Classifier as cl
from ccpn.core.lib.ContextManagers import notificationEchoBlocking
from ccpn.ui.gui.lib.NoUIModuleBase import _DataModuleBase, SettingsChanged


class HitsAnalysis(_DataModuleBase):
    '''
    The NoGui HitAnalysis module.
    Use this module to calculate/analyse Peak property changes, scores, matching classifications.
    This module is also called by the HitAnalysisGuiModule (one-way link). A registered notifier in the Gui will fire-back
    updated data upon any changes in the settings (e.g. calculationMode, calculationEngine...)
    '''
    sc = _DataModuleBase.settingsChanged
    calculationMode = sc.watchedProperty(SettingsChanged, mv.CalculationMode)
    calculationEngine = sc.watchedProperty(SettingsChanged, mv.CalculationEngine)
    calculationEngineInvertedVariables = sc.watchedProperty(SettingsChanged, mv.CalculationEngineInvertedVariables)
    scaleDeltaScore = sc.watchedProperty(SettingsChanged, mv.ScaleDeltaScore)
    totalScoreEngine = sc.watchedProperty(SettingsChanged, mv.TotalScoreEngine)
    totalMatchingScoreEngine = sc.watchedProperty(SettingsChanged, mv.TotalMatchingScoreEngine)

    def __init__(self, project, **kwds):
        super(HitsAnalysis, self).__init__(project=project, **kwds)
        # main dataframes
        self._data = mo.PeakMatches1D()
        self._referencesData = mo.ReferenceMatches1D()
        self._samplesData = mo.SamplesMatches1D()
        # Settings
        self._calculationMode = mv.Height # str, Default
        self._calculationEngine = pa.SimpleRelativeDifference.MethodName # str, Default
        self._calculationEngineInvertedVariables = False  # bool, Default
        self._totalScoreEngine = mv.Sum # str, Default
        self._totalMatchingScoreEngine = mv.Min  # str, Default
        self._scaleDeltaScore = False # bool, Default
        self._userCalculationEngine = '' # str. Any in the Python syntax
        self._matchingScoreEngine = cl.RandomForest # str, Default
        self._trainingMatchingClassifierFilePath = mo.getDefaultTrainingMatchingClassifierFilePath('19F') # str, Default
        self._matchingClassifier = None
        self._setupMatchingClassifier(self._matchingScoreEngine)

    @property
    def referencesData(self):
        """:return: A ReferenceMatches1D dataframe. Automatically calculated from the self.data"""
        return self._referencesData

    @referencesData.getter
    def referencesData(self):
        return mo.buildReferencesDataFrame(df=self.data,
                                          referencePids=self.data[mv.Reference_Pid].dropna().unique(),
                                          referenceDeltaScoreCalcMode=self.totalScoreEngine,
                                          referenceMatchingScoreCalcMode=self.totalMatchingScoreEngine,
                                          scaleDeltaScores=self.scaleDeltaScore)

    @property
    def samplesData(self):
        """:return: A SamplesMatches1D dataframe. Automatically calculated from the self.data"""
        return self.samplesData

    @samplesData.getter
    def samplesData(self):
        return mo.buildSamplesDataFrame(df=self.data,
                                       targetSpectraPids=self.data[mv.Target_Pid].dropna().unique(),
                                       totScoreCalc=self.totalScoreEngine,
                                       referenceMatchingScoreCalcMode=self.totalMatchingScoreEngine,
                                       project=self.project)

    @property
    def matchingClassifier(self):
        """
        :return: The MatchingClassifier instance. The classifier is a fitted classifier for scoring the
        matching confidence between a reference-peak and a target-peak. More Details in its base class.
        """
        return self._matchingClassifier

    def _setupMatchingClassifier(self, classifierName, **kwargs):
        """
        :param classifierName: One of ClassifiersNames.keys e.g.: RandomForest, DecisionTree
        :param kwargs: kwargs for the Classifier object. More info and options in the main class
        :return: The trained classifier based on the _trainingMatchingClassifierFilePath
        """
        theClassifier = cl.ClassifiersNames.get(classifierName)
        df = cl.MatchingClassifier.readTrainingDataset(self._trainingMatchingClassifierFilePath)
        dd = cl.DefaultClassifiersInputs.get(theClassifier)
        dd.update(kwargs)
        self._matchingClassifier = cl.MatchingClassifier(theClassifier, **dd)
        self._matchingClassifier.setTrainingData(df, fit=True)
        return self._matchingClassifier

    @sc.register
    def update(self, *args, **kwargs):
        """
        This method is automatically called upon a change in the settings.
        """
        print('updating')
        pass

    def updateDeltaShifts(self):
        """ update the deltaShifts on self.data for reference-target and target-control positions"""
        self.data = mo.recalculateDeltaShiftScores(self.data)

    def updateMatchingScores(self):
        """ update the MatchingScores on self.data when a peak has changed/deleted"""
        pass



if __name__ == '__main__':
    ### Testing with Mock data ####

    # or @HitsAnalysis.settingsChanged.register
    def testCallback(*args, **kwargs):
        print('Value changed:', args)

    pd.set_option("display.max_rows", 10, "display.max_columns", 20)
    data = mo._getMockPeakMatches1D()
    md = HitsAnalysis(project=None)
    md.settingsChanged.register(testCallback)
    md.data = data
    md.updateDeltaShifts()
    md.calculationEngine = mv.Height
    md.data = mo.reCalculateDeltaScoresByMode(md.data, mode=md.calculationEngine, useControlAsFirstArg=True, func=pa.SimpleRelativeDifference.calculate)
    rd = md.referencesData
    sd = md.samplesData
    print(sd)
