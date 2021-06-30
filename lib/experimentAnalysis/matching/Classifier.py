"""
Module Documentation here
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2021-06-30 09:45:22 +0100 (Wed, June 30, 2021) $"
__version__ = "$Revision: 3.0.4 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Ed Brooksbank $"
__date__ = "$Date: 2021-06-29 18:11:11 +0100 (Tue, June 29, 2021) $"
#=========================================================================================
# Start of code
#=========================================================================================

import numpy as np
import pandas as pd
import os
from sklearn.model_selection import train_test_split, cross_val_score
from sklearn.preprocessing import StandardScaler
from sklearn.datasets import make_moons, make_circles, make_classification
from sklearn.neural_network import MLPClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.svm import SVC
from sklearn.gaussian_process import GaussianProcessClassifier
from sklearn.gaussian_process.kernels import RBF
from sklearn.tree import DecisionTreeClassifier
from sklearn.ensemble import RandomForestClassifier, AdaBoostClassifier
from sklearn.naive_bayes import GaussianNB
from sklearn.discriminant_analysis import QuadraticDiscriminantAnalysis
from sklearn.metrics import classification_report
from sklearn.impute import SimpleImputer
from sklearn.metrics import fbeta_score, make_scorer
from sklearn import datasets, linear_model
from collections import OrderedDict as od
from ccpn.util.Logging import getLogger
from ccpn.util.Path import aPath

DefaultClassifiersInputs = {
    KNeighborsClassifier: {
        'n_neighbors': 5,
        'weights': 'uniform',
        'algorithm': 'auto',
        'leaf_size': 30,
        'p': 2,
        'metric': 'minkowski',
        'metric_params': None,
        'n_jobs': None,
    },
    DecisionTreeClassifier: {
        'criterion': "gini",
        'splitter': "best",
        'max_depth': 3,
        'min_samples_split': 2,
        'min_samples_leaf': 1,
        'min_weight_fraction_leaf': 0.,
        'max_features': None,
        'random_state': None,
        'max_leaf_nodes': None,
        'min_impurity_decrease': 0.,
        'min_impurity_split': None,
        'class_weight': None,
        'ccp_alpha': 0.0
    },
    RandomForestClassifier: {
        'n_estimators': 100,
        'criterion': "gini",
        'max_depth': 5,
        'min_samples_split': 2,
        'min_samples_leaf': 1,
        'min_weight_fraction_leaf': 0.,
        'max_features': "auto",
        'max_leaf_nodes': None,
        'min_impurity_decrease': 0.,
        'min_impurity_split': None,
        'bootstrap': True,
        'oob_score': False,
        'n_jobs': None,
        'random_state': None,
        'verbose': 0,
        'warm_start': False,
        'class_weight': None,
        'ccp_alpha': 0.0,
        'max_samples': None},
    SVC: {
        'kernel': "linear",
        'C': 0.025,
    },
    AdaBoostClassifier: {},
    GaussianNB: {},
    }

RandomForest = 'RandomForest'
DecisionTree = 'DecisionTree'

ClassifiersNames = od([
                    (RandomForest, RandomForestClassifier),
                    (DecisionTree, DecisionTreeClassifier)
                    ])

class MatchingClassifier(object):

    def __init__(self, theClassifier, **kwds):
        '''
        :param theClassifier: one of the common classifier class (non-instantiated), e.g.:
                             DecisionTreeClassifier, RandomForestClassifier, KNeighborsClassifier...
        :param kwds: arguments to be passed-in when instantiating the classifier
        
        Usage steps:
        readTrainingDataset
        setTrainingData and fit
        predict
        score
        '''
        self._trainingData = None
        self._trainingLabels = None
        self._testingData = None
        self.classifier = theClassifier(**kwds)

    @property
    def name(self):
        return self.classifier.__class__.__name__

    @property
    def trainingData(self):
        return self._trainingData

    @staticmethod
    def readTrainingDataset(filePath):
        """
        :param filePath: excel filePath containing the training data
        columns must be: 1st: indexes, ...: data, last: labels.
        :return: dataFrame
        """
        if aPath(filePath).exists():
            df = pd.read_excel(filePath)
            return df
    
    def setTrainingData(self, df, fit=True):
        if df is not None:
            df.fillna(df.mean(), inplace=True)
            _trainingData = df[df.columns[1:-1]]
            _trainingLabels = df[df.columns[-1:]]
            self._trainingLabels = _trainingLabels.values.flatten()
            self._trainingData = _trainingData.values
            if fit:
                self._fit()
        else:
            getLogger().warn('TrainingData not set. DataFrame cannot be None')

    def _fit(self):
        if self._trainingData is None:
            raise RuntimeError('Set trainingData first.')
        if self._trainingLabels is None:
            raise RuntimeError('Set trainingData first.')
        self.classifier.fit(self._trainingData, self._trainingLabels)

    def predict(self, testingData):
        predict = self.classifier.predict(testingData)
        return predict

    def score(self):
        score = self.classifier.score(self._trainingData, self._trainingLabels)
        return score


def test():
    from ccpn.util.Path import aPath
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching import trainingSets
    import pathlib

    trainingFilesPath = aPath(trainingSets.__file__)
    directory = str(trainingFilesPath.parent)
    files = list(pathlib.Path(directory).glob('*.xlsx'))
    if len(files)>0:
        testTrainingFile = files[0]
        print('Executing file:', testTrainingFile)
        df = MatchingClassifier.readTrainingDataset(testTrainingFile)
        testData = df[df.columns[1:-1]].iloc[0:3]
        testLabels = df[df.columns[-1:]].iloc[0:3]

        for cl, dd in DefaultClassifiersInputs.items():
            mc = MatchingClassifier(cl, **dd)
            mc.setTrainingData(df, fit=True)
            predictions = mc.predict(testData)
            score = mc.score()
            print(mc.name, 'predictions:', predictions, 'real:', testLabels['Label_ID'].values, 'score', score)

if __name__ == '__main__':
    test()


