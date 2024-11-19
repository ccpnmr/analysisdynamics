"""
This module contains the equations for calculating the various scoring functions, E.g.: AIC and chi Squared.

"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2024"
__credits__ = ("Ed Brooksbank, Joanna Fox, Morgan Hayward, Victoria A Higman, Luca Mureddu",
               "Eliza Płoskoń, Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2024-06-28 10:33:01 +0100 (Fri, June 28, 2024) $"
__version__ = "$Revision: 3.2.2 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2024-04-04 12:39:28 +0100 (Thu, April 04, 2024) $"
#=========================================================================================
# Start of code
#=========================================================================================

import numpy as np
import pandas as pd
# from numba import jit
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
from .io.Logger import getModelAnalysisLogger, MA_INTERNAL_LOGGER, MA_USR_LOGGER

def calculateAIC(k, n, x2):
    """
    Calculate the Akaike Information Criterion (AIC).
    :param k: Float, Number of free parameters in the model.
    :param n: Float, Number of data points.
    :param x2:  Float, Chi-squared
    :return: Float, The Akaike Information Criterion value.
    Note. Keep n, for the function signature to be consistent with the rest.
    """
    AIC = 2 * k + 2 * np.log(x2)
    return AIC


def calculateAICc(k, n, x2):
    """
    Calculate the corrected Akaike Information Criterion (AICc).
    :param k: Float, Number of free parameters in the model.
    :param n: Float, Number of data points.
    :param x2:  Float, Chi-squared
    :return: Float, The Corrected Akaike Information Criterion value.
    TODO check for zero-division on the factor
    """
    AIC =  calculateAIC(k, n, x2)
    AICc = AIC + (2 * k * (k + 1)) / (n - k - 1)
    return AICc

def calculateBIC(k, n, x2):
    """
    Calculate the Bayesian Information Criterion (BIC).
    :param k: Number of free parameters in the model.
    :param n:  Number of data points.
    :param x2:  Chi-squared
    :return: Float, Bayesian Information Criterion (BIC)
    """
    BIC = k * np.log(n) + 2 * np.log(x2)
    return BIC

def calculateBICc(k, n, x2):
    """
    Calculate the corrected Bayesian Information Criterion (BIC). Hurvich and Tsai in 1989
    :param k: Number of free parameters in the model.
    :param n:  Number of data points.
    :param x2:  Chi-squared
    :return: Float, Bayesian Information Criterion (BIC)
    TODO check for zero-division on the factor
    """
    BIC =  calculateBIC(k, n, x2)
    factor = (k * (k + 1) / 2) * np.log(n) / (n - k - 1)
    BICc = BIC + factor
    return BICc

_FUNDICT = {
                       sv.AIC : calculateAIC,
                       sv.AICc: calculateAICc,
                       sv.BIC : calculateBIC,
                       sv.BICc: calculateBICc,
                       }

# @singleton
class _ModelSelection(object):

    def __init__(self, methodName, evaluationDataFrame=None, storeEvaluations=False):

        if methodName not in _FUNDICT:
            methodName = sv.BICc
        self.methodName = methodName
        self._storeEvaluations = storeEvaluations
        self._evaluationDataFrame = evaluationDataFrame or pd.DataFrame(columns=[])
        self._funcDict = _FUNDICT

    @property
    def methodFunc(self):
        return self._funcDict.get(self.methodName)


    def _getBestModel(self, residueCode, models, minimiserResults, n, iterationCount=1):
        """ Calculate the model score (e.g.: AIC) for each minimiser result and return the lowest scored minimiserResult"""
        results = np.array(minimiserResults)
        models = np.array(models)
        scores = []

        for result, model in zip(results, models):
            if self._storeEvaluations:
                self._writeEvaluations(residueCode, model, result, n, iterationCount)
            chisqr = result.chisqr
            score = self.methodFunc(model.model_id, n, chisqr)
            result._modelSelectionScore = score
            scores.append(score)
        scores = np.array(scores)
        if len(scores)>0:
            bestIX = np.argmin(scores) # self.prioritiseScoreByDeltas(scores)
            bestResult = results[bestIX]
            return bestResult
        else:
            return None

    def _writeEvaluations(self, residueCode, model, minimiserResult, n, iterationCount=1):
        """Store the calculation result for each method evaluated (calculate all AIC,BIC, AICc, BICc) to the _evaluationDataFrame """
        hasConverged = minimiserResult.success
        chisqr = minimiserResult.chisqr
        _resultParams = {}
        _resultParams[sv.NMRRESIDUECODE] = residueCode
        _resultParams['model_id'] = model.model_id
        _resultParams[sv.CHISQR] = chisqr
        _resultParams[sv.RESIDUAL] = minimiserResult.residual[-1]
        _resultParams['dataSize'] = n
        _resultParams['iterationCount'] = iterationCount
        _resultParams['converged'] = hasConverged
        for funcName, func in self._funcDict.items():
            try:
                score = func(model.model_id, n, chisqr)
            except Exception as err:
                score = np.nan
            _resultParams[funcName] = score

        for paramName, param in minimiserResult.params.items():
            _resultParams[paramName] = param.value
            _resultParams[f'{paramName}{sv._ERR}'] = param.stderr

        x = len(self._evaluationDataFrame)
        for k,v in _resultParams.items():
            self._evaluationDataFrame.loc[x, k] = v

        return self._evaluationDataFrame

    def _save(self, path):
        self._evaluationDataFrame.to_csv(path)

# ---- new model selection from a final model-concatenated dataframe
# Apply function based on model_selection_method
def _calculateModelScore(row):
    """ Mappable function called during model selection """
    method = row[sv.MODEL_SELECTION_METHOD]  # Convert to uppercase for dictionary key
    func = _FUNDICT[method]
    return func(k= row[sv.MODEL_ID],
                n= row[sv.RATESCOUNT],
                x2 = row[sv.CHISQR])

def _getBestDiffusionModel(models, totScoreMethod:str=sv.BICc):
    """
    Given the run Diffusion models, calculate the total BIC (and other stats) from the single residue X^2.
    The k value is given by the sum of the SpectralDensity model id plus the total Ti count for the model. So to penalise models with the largest amount of params used to converge
    The n value is given by the number of residues that have converged during the minimisation. So to penalise models with the least amount of residues that have converged
    This method is used rather than the sum of BIC so that takes into to account the diffusion models params. Similarly, don't use the total X^2 for the BIC to account for the SpectralDensity model id.
    :param models: list: Diffusion models
    :return: Diffusion model
    """
    totScoreModelResults = []
    for runModel in models:
        df = runModel._finalDataFrame
        if df is not None:
            if sv.CHISQR in df:
                x2s = df[sv.CHISQR].values
                mask = (~np.isnan(x2s.astype(float))) & (x2s != None)
                model_id = df[sv.MODEL_ID].values
                filteredX2s = x2s[mask]
                filteredModel_id = model_id[mask]
                totX2 = np.sum(filteredX2s)
                totModel_id = np.sum(filteredModel_id) # the sum of model id used to reach the best X^2
                k = totModel_id + runModel.TiCount # Number of free parameters in the model.
                n = len(filteredX2s) # Number of data points.
                results = {}
                for name, func in _FUNDICT.items():
                    score = func(k, n, totX2)
                    results[name] = score
                totScore = results.get(totScoreMethod)
                totScoreModelResults.append(totScore)
                statsResults = '; '.join(f'Total {name}: {score:.2f}' for name, score in results.items())
                msg = f'Diffusion Model {runModel.name} results: Total X^2: {totX2:.2f}; {statsResults}. Models ID Sum: {k}; Converged Residues Count: {n}'
                getModelAnalysisLogger().info(msg)

            else:
                totScore = np.inf
                totScoreModelResults.append(totScore)
                getModelAnalysisLogger().warn(f'Cannot calculate total {totScoreMethod} for {runModel.name} model. Cannot find the column {sv.CHISQR} in the result data')
        else:
            totScore = np.inf
            totScoreModelResults.append(totScore)

    totScoreModelResults = np.array(totScoreModelResults)
    minScoreIndex = np.nanargmin(totScoreModelResults)
    bestScoredModel = models[minScoreIndex]
    lowestScore = totScoreModelResults[minScoreIndex]
    getModelAnalysisLogger().info(f'Best Model by Total {totScoreMethod}: {bestScoredModel.name}.Total Score: {lowestScore}')
    return bestScoredModel
