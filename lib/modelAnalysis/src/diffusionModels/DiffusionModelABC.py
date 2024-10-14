"""
This module contains the diffusion models  used in the Lipari-Szabo conventions:

    1) Isotropic Rotational Diffusion (Isotropic Model):
        This model assumes that the probe molecule undergoes isotropic rotational diffusion, meaning that it rotates freely and uniformly in all directions.

    2) Axial Symmetric (Axial Model):
        The probe molecule is assumed to have an axial symmetry, such as when it is aligned with a preferred axis

    3) Fully Anisotropic (Rhombic Model):
        The fully anisotropic or rhombic model is used when the probe molecule has no preferred axis of rotation, and its rotational diffusion is fully anisotropic.


    Minimiser settings:

    Methods: differential evolution (DE). https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.differential_evolution.html#scipy.optimize.differential_evolution
    Convergence criteria:
        ftol (Function Tolerance): The relative tolerance for convergence of the cost function. The optimisation process stops when the relative reduction in the cost function is less than ftol.
        xtol (Parameter Tolerance): The relative tolerance for convergence of the parameters. The optimisation process stops when the relative change in the parameters is less than xtol.
        maxiter (Maximum Iterations): The maximum number of iterations allowed during optimisation. Increasing maxiter allows the optimisation process to continue for a longer time, potentially improving convergence.
        popsize (Population Size): The number of candidate solutions (individuals) in each generation of the evolutionary algorithm. Increasing popsize can help explore the parameter space more thoroughly but may also increase computation time.
        Note: There is no gradient in the DE  like the Grid-search.  therefore criteria like ftol, xtol, and gtol, are not applicable.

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

from abc import ABC
from collections import defaultdict
from ccpn.util.Path import aPath, fetchDir
import numpy as np
import time
import pandas as pd
from lmfit import Parameters, Minimizer
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
from ccpn.framework.lib.experimentAnalysis.fittingModels.UncertaintyEstimationABC import MonteCarloSimulation
from ccpn.framework.lib.experimentAnalysis.calculationModels.relaxation.spectralDensityLib import estimateOverallCorrelationTimeFromR1R2, estimateAverageS2, _filterLowNoeFromR1R2
from .MinimiserLib import MinimiserSettingsPreset, _DefaultParameters
from ..RateModels import RatesHandler
from ..SpectralDensityFunctions import SDFHandler
from ..modelSelectionLib import _ModelSelection, _getBestDiffusionModel
from ..minimisationScoringFunctions import calculateChiSquared
from ..SpectralDensityFunctionsConstants import SDMConstants
from ..io.Logger import getModelAnalysisLogger, MA_INTERNAL_LOGGER, MA_USR_LOGGER
from ..conversions import formatElapsedTime


class DiffusionModelHandler(object):
    """
    The  top object to handle the various Diffusion Models
    """

    models = {}

    @classmethod
    def register(cls, model):
        """
        Add a model to the registered models
        """
        if model.model_id not in cls.models:
            cls.models[model.model_id] = model
        else:
            raise RuntimeError('Model already registered')

    @classmethod
    def deregister(cls, model):
        """
        add a model to the registered models
        """
        if model.model_id in cls.models:
            cls.models.pop(model.model_id, None)

    @classmethod
    def _isStructureFileRequired(cls):
        """ Given the selected diffusionModel, instruct the StructureHandler to load or not the file."""
        return any([m.molecularStructureNeeded for k, m in cls.models.items()])

    def __init__(self, parent):
        self.parent = parent
        self.settingsHandler = self.parent.settingsHandler
        self.inputsHandler = self.parent.inputsHandler
        self.outputsHandler = self.parent.outputsHandler
        self.structureHandler = self.parent.structureHandler

        self.rateModelsHandler = RatesHandler()
        self.sdfHandler = SDFHandler(self.settingsHandler) # the spectral density functions handler.
        self.errorEstimationHandler = None
        self.activeModel = None
        self._runModels = []

    def _getSDFmodel_ids(self):
        return self.settingsHandler.spectralDensityFuncModels

    def getRatesData(self):
        return self.inputsHandler.ratesData

    def getRatesDataBySF(self):
        """get grouped by Spectrometer Frequency """
        return self.inputsHandler.getGroupedRatesDataByFrequency()

    def getModelByName(self, name):
        for model_id, model in self.models.items():
            if model.name == name:
                return model

    def _initModelFromSettings(self):
        modelName = self.settingsHandler.diffusionModel
        if model := self.getModelByName(modelName):
            getModelAnalysisLogger().debug(f'Starting Minimisation {model} -- {modelName}')
            self.activeModel = model(self)

    def startMinimisation(self):
        self._runModels = []
        self._initModelFromSettings()
        if self.activeModel:
            self.activeModel.startMinimisation()
            self.activeModel.writeResults()
            if self.settingsHandler.generatePlots:
                self.parent.producePlots()
        else:
            # Run all diffusion models
            for model_id, model in self.models.items():
                self.activeModel = model(self)
                self.activeModel.startMinimisation()
                self._runModels.append(self.activeModel)
                self.activeModel.writeResults()
                if self.settingsHandler.generatePlots:
                    self.parent.producePlots()


class LipariSzaboModel(ABC):
    name = 'generic'
    model_id = -1
    TiCount = 1  # rotational correlation time count
    DiCount = 1 # tensor D param count
    molecularStructureNeeded = False

    def __init__(self, diffusionModelHandler, **kwargs):
        self.params = {}
        self._diffusionModelHandler = diffusionModelHandler
        self._settingsHandler = self._diffusionModelHandler.settingsHandler
        self._outputsHandler = self._diffusionModelHandler.outputsHandler
        self._structureHandler = self._diffusionModelHandler.structureHandler
        self.rateColumns = self._settingsHandler.computingRates
        self.rateErrColumns = self._settingsHandler.computingRateErrors
        self._errIter = self._settingsHandler.errorCalculationIterations
        self._optimiseAllModels = self._settingsHandler.optimiseAllModels
        self._defaultMinimiserParams = _DefaultParameters(self.TiCount , self.DiCount)
        self._storeMinimiserProgress = False # store each evaluation result in a separate file. (use only for testing)
        self._progressData = {} #this will be a dict of dict of DataFrames! {residueCode1: {model_1: data, model_2: data}}
        self._minimiserAccuracyPreset = self._settingsHandler.minimisationAccuracy
        self._modelSelectionMethod = self._settingsHandler.modelSelectionMethod
        self._modelSelectionObj = _ModelSelection(methodName=self._modelSelectionMethod, evaluationDataFrame=None, storeEvaluations=True)
        self.resultDataFrames = {}
        self._finalDataFrame = None
        self._initialDi = np.full(self.DiCount, np.nan) # array of nans
        self._minimiserSettings = MinimiserSettingsPreset.getPreset(self._minimiserAccuracyPreset, self._settingsHandler)
        if self.molecularStructureNeeded:
            self._NH_anglesDict = self._structureHandler.get_NH_anglesByResidueDict(self._settingsHandler.ensambleNumber)
            self. _NH_cosineAnglesDict =  self._structureHandler.get_NH_cosineAnglesByResidueDict()

    @staticmethod
    def _calculateRatesFromParams(paramDict, sdModel, neededRates, constantsDict):
        """
        The lowest level call from the minimiser.
        Here is where the spectral density functions models are employed to compute the theoretical rates given the minimised params and field-dependent constants.
        ~ Keep abstract and speed-optimised ~
        :param params: obj. Parameters object containing the minimised values e.g.: tm, te, rex etc.
        :param sdModel: class, the spectralDensityFunction model. it contains the function to execute. e.g. Model 1 which optimise for the S2. see class documentation.
        :param neededRates: list. list of names for rate to calculate, e.g.: ['R1', 'R2'...]
        :param constantsDict: a dict of objs. key: spectrometer Frequency , value an obj (dict represented) containing the field dependent constants. e.g.: omegaH
        :return: array of floats, the newly predicted rates per given model, params and constants.
        """
        predictedRates = []
        for sf, _ in constantsDict.items():
            omegas = [0.0, _.omegaH, _.omegaH - _.omegaN,  _.omegaH + _.omegaN,  _.omegaN] # Order is important !!! It mirrors the args signature in the RatesHandler methods.
            jws = [sdModel.calculate(**{**paramDict, sv.W: w}) for w in omegas] # update the omega in the ParamDict and calculate the j(w)s:  j0, jH, jHmN, jHpN, jN at field
            for rateDef in neededRates: # loop over the required rate definition, e.g.: R1, R2 etc and compute the predicted rates value given the various j(w)
                if rateDef == sv.R2 and sdModel.plusRex: # update Rex kwarg if R2 calculation.
                    rex = paramDict.get(sv.REX, 0)
                    _rateArgs = (rateDef, _.dFactor, _.cFactor, *jws, rex)
                else:
                    _rateArgs = (rateDef, _.dFactor, _.cFactor, *jws)
                predictedRates.append(RatesHandler.calculate(*_rateArgs)) # signature: *(rateName, d2, c2, j0, jH, jHmN, jHpN, jN, ^rex^) ^rex->R2-only^
        return np.array(predictedRates)

    @staticmethod
    def _localObjectiveFunction(params, diffusionModel, sdModel, neededRates, expRates, expErrors, constantsDict, residueCode):
        """
        The local minimisation function which optimise the densityFunction models parameters per residue.
        Called by the minimiser
        :param params: minimiser Parameter object
        :param diffusionModel. the specific diffusion LipariSzabo Model object . E.g. the Isotropic, AxiallySymmetric model
        :param expRates: 1d array with the experimental rates by rate type, e.g.: R1 per ascending field strength ,e.g.: r1at600,  r2at600, ... r1at800, r2at800...
        :param expErrors: 1d array, same as expRates
        :param constantsDict: a dict of dict. {field:{constants}} e.g.: {600: {c_factor:float, ...}}. see above
        :param residueCode: int. the source of the optimising parameters
        :return: the chi-squared value obtained between the experimental values and the theoretical values calculated by the selected model.
        """
        paramDict = params.valuesdict()  # these are the optimised params from the minimiser: tm, te, rex etc. as a dict
        Dis = _DefaultParameters._getDiValuesFromParams(params)
        ## get Ti and Ci to params to calculate the theoretical rates and scores based on the Diffusion Model
        paramDict[sv.Ci] =  diffusionModel._getCiValues(Dis, residueCode)
        paramDict[sv.Ti] =  diffusionModel._getTiFromDi(Dis)
        predictions = diffusionModel._calculateRatesFromParams(paramDict, sdModel, neededRates, constantsDict)
        score = calculateChiSquared(expRates, predictions, expErrors)
        return score

    def _getConstantsDict(self):
        """
        Get the various constants field dependent based on the Rates dataFrame
        :return: {field:{'dFactor': float,  'cFactor': float,  'omegaH': float, ...  }}
        """
        ratesData = self._diffusionModelHandler.getRatesData()
        frequencies = ratesData[sv.SF].unique()
        SDMdict = {}
        for sf in frequencies:
            SDM = SDMConstants(sf)
            SDMdict[sf] = SDM
        return SDMdict

    def _minimiseResidue(self, residueData, DiValues, varyTensorParams=True, iterationCount=1, sdfModels=None):
        """Minimise the optimisation params based on the setting models for a residue.
         :param: ResidueData: pandas dataFrame for one residue at single/ multiple field rates
         """
        sdfHandler = self._diffusionModelHandler.sdfHandler
        constantsDict = self._getConstantsDict()
        if sdfModels is None:
            sdfModels = self._diffusionModelHandler._getSDFmodel_ids()
        # we expect rates at multiple fields.  sort by ascending (low->high) the spectrometerFrequency value
        residueData.sort_values(by=sv.SF, inplace=True)
        # create a 1D array of rates at different fields. e.g.: R1s, R2s, NOEs in ascending field strength  (r1_600, r2_600, hetNoe_600,  r1_800, r2_800, hetNoe_800,  etc...)
        ratesExp = residueData[self.rateColumns].values.flatten()
        errorsExp = residueData[self.rateErrColumns].values.flatten()
        residueCode =  residueData[sv.NMRRESIDUECODE].values[0]
        # calculate the predicted values at each field and make the same array construct as per the ExpRates.
        results = []
        usedModels = []
        if self._storeMinimiserProgress:
            self._progressData[residueCode] = {}
        for model_id in sdfModels:
            sdModel = sdfHandler.getById(model_id)
            neededParams = sdModel.optimisedParams
            ## create the minimisation param as needed
            params = self._defaultMinimiserParams.getNewParamsByNames(neededParams)
            if self._estimatedS2 is not None:
                if sv.S2 in params:
                    params[sv.S2].value = self._estimatedS2 #stariting point only
            ## we minimise the Diffusion Tensor  Di (not directly the Ti)
            for i in range(self.DiCount):
                i+=1
                diParam = self._defaultMinimiserParams.get(f'{sv.Di}_{i}')
                params.add(diParam)

            if sv.TE in params:
                initialTe, minTe, maxTe = self._estimateTeValues
                params[sv.TE].set(value=initialTe, vary=True, min=minTe, max=maxTe)

            for i, DiValue in enumerate(DiValues):
                params[f'{sv.Di}_{i+1}'].set(value=DiValue, vary=varyTensorParams)

            getModelAnalysisLogger(MA_INTERNAL_LOGGER).info(f'Computing Model id {model_id} with params: {params}')
            if self._storeMinimiserProgress:
                progressDict = self._progressData[residueCode]
                progressDict[model_id] = pd.DataFrame(columns=self._defaultMinimiserParams.names)
                minimizer = Minimizer(self._localObjectiveFunction, params, fcn_args=(self, sdModel, self.rateColumns, ratesExp, errorsExp, constantsDict, residueCode),
                                      method='differential_evolution', iter_cb=self._storeMinimiserIterationProgress)  #this is a callback for each minimisation step sent by the minimiser
            else:
                minimizer = Minimizer(self._localObjectiveFunction, params, fcn_args=(self, sdModel, self.rateColumns, ratesExp, errorsExp, constantsDict, residueCode), method='differential_evolution', )

            # Perform the optimisation
            try :
            # if True:
                result = minimizer.minimize(method='differential_evolution', **self._minimiserSettings)
                result.model_id = model_id
                usedModels.append(sdModel)
                hasConverged = result.success
                if hasConverged: #keep the model for the selection only if it has converged
                    results.append(result)
                else:
                    getModelAnalysisLogger(MA_INTERNAL_LOGGER).info(f'Minimisation not converged for residueCode: {residueCode}. Model id: {model_id}. settings: {self._minimiserSettings} ')
            except Exception as error:
                getModelAnalysisLogger(MA_INTERNAL_LOGGER).warn(f'Minimisation Failed for residueCode: {residueCode}. Model id: {model_id}. Exit with error {error} ')

        n = len(ratesExp)
        bestMinimiserResult = self._modelSelectionObj._getBestModel(residueCode, usedModels, results, n, iterationCount=iterationCount)
        if bestMinimiserResult is None:
            getModelAnalysisLogger(MA_USR_LOGGER).info(f'Minimisation failed for residueCode: {residueCode}. ')
            getModelAnalysisLogger(MA_INTERNAL_LOGGER).info(f'Minimisation failed for residueCode: {residueCode}. ')
            return
        getModelAnalysisLogger(MA_USR_LOGGER).info(f'Minimisation completed for residueCode: {residueCode}. Model_ID: {bestMinimiserResult.model_id}. {bestMinimiserResult.params.valuesdict()}. _modelSelectionScore: {bestMinimiserResult._modelSelectionScore} ')
        return bestMinimiserResult
    
    def _initialiseOutputDataStructure(self, residueCode, addMinimiserObj=False, addRates=False ):
        rowDict = dict()
        rowDict[sv.NMRRESIDUECODE] = residueCode
        rowDict[sv.MODEL_ID] = None
        rowDict[sv.MODEL_SCORE] = np.nan
        rowDict[sv.MODEL_SELECTION_METHOD] = self._modelSelectionMethod
        rowDict[sv.CHISQR] = np.nan
        for i in range(self.TiCount):
            rowDict[f'{sv.Ti}_{i + 1}'] = np.nan
            rowDict[f'{sv.Ti}_{i + 1}{sv._ERR}'] = np.nan
            rowDict[f'{sv.Ci}_{i + 1}'] = np.nan
        rowDict[sv.TC] = np.nan

        rowDict.update(self._defaultMinimiserParams._getAsEmptyDict(True))
        if addMinimiserObj:
            rowDict[sv.MINIMISER_OBJ] = None
        if addRates:
            rowDict['rates'] = []
            rowDict[f'rates{sv._ERR}'] = []
        return rowDict

    def startMinimisation(self):

        getModelAnalysisLogger().info('Minimisation started.')
        getModelAnalysisLogger().info(f'Active model: {self.name}')
        startTime = time.time()
        ratesData = self._diffusionModelHandler.getRatesData()
        dataGroupedByResidue = ratesData.groupby(sv.NMRRESIDUECODE)
        ## ~~~~~~~ Step 1): Initial Ti, Di, S^2  estimation (analyitical) ~~~~~~~~~~~~ #
        stepCount = 1
        self._initialTc = tc = self._getInitialTc()
        self._estimatedS2  = self._getInitialS2()
        self._estimateTeValues = self._getInitialTe(tc, teDropFoldFromTc=30, minTeDropFoldFromTc=1000, maxTeDropFoldFromTc=20)
        self._initialDi = DiValues =  self._getInitialDiEstimatesFromTc(tc)  # just the initial values prior to minimisation (model dependent)
        self._logInitialEstimates()
        stepCount += 1

        ## ~~~~ Step 2): Local Minimisation for the Model selection.  ~~~~ #
        ##  Using the estimated Di, keep the param fix and do a model selection.

        resultRows = []
        getModelAnalysisLogger().info(f'Starting model Selection with initial Tc (s): {tc} ...')
        for residueCode, residueData in dataGroupedByResidue:
            minimiserResult = self._minimiseResidue(residueData, DiValues=DiValues, varyTensorParams=False,  iterationCount=stepCount)
            _rowRes = self._initialiseOutputDataStructure(residueCode, addMinimiserObj=True, addRates=True)
            if minimiserResult is not None:
                _rowRes[sv.MODEL_ID] = minimiserResult.model_id
                _rowRes[sv.MODEL_SCORE] = minimiserResult._modelSelectionScore
                _rowRes[sv.MINIMISER_OBJ] = minimiserResult
                for i, (paramName, param) in enumerate(minimiserResult.params.items()):
                    _rowRes[paramName] = param.value
                    _rowRes[f'{paramName}{sv._ERR}'] = np.nan
                Dis = self._defaultMinimiserParams._getDiValuesFromParams(minimiserResult.params)  # Dis should be the same as DiValues they were fixed in the first minimisation step.
                tiValues = self._getTiFromDi(Dis)
                ciValues = self._getCiValues(Dis, residueCode)
                for i, value in enumerate(tiValues):
                    _rowRes[f'{sv.Ti}_{i + 1}'] = tiValues[i]
                    _rowRes[f'{sv.Ci}_{i + 1}'] = ciValues[i]
            residueData.sort_values(by=sv.SF, inplace=True)
            ratesExp = residueData[self.rateColumns].values.flatten()
            errorsExp = residueData[self.rateErrColumns].values.flatten()
            _rowRes['rates'] = ratesExp
            _rowRes[f'rates{sv._ERR}'] = errorsExp
            resultRows.append(_rowRes)
        globalDataFrame = pd.DataFrame(resultRows)
        tcMedian, tcErrMedian = self._getFinalTc(globalDataFrame)
        globalDataFrame[sv.TC] = tcMedian
        globalDataFrame[sv.TC_ERR] = tcErrMedian
        dataFrameName = f'Step_{stepCount}_Model_Selection'
        self.resultDataFrames[dataFrameName] = globalDataFrame

        stepCount += 1
        # ~~~~ Step 3) individual residues with Tc variable, global X2~~~~ #
        ##  Get the median Tc  as the initial value, keep it fix and do a model selection.
        getModelAnalysisLogger().info('Computing step 3....')


        finalResultRows = defaultdict(list)
        finalResultRowsByBestModel = []
        getModelAnalysisLogger().info(f'Starting final optimisation. Tc variable (s): {tc} ...')
        for ix, row in globalDataFrame.iterrows():
            residueCode = row[sv.NMRRESIDUECODE]
            # Optimise only the best model based on the previous model selection or optimise all models.
            sdModels = []
            bestModel = self._diffusionModelHandler.sdfHandler.getById(row[sv.MODEL_ID])
            if self._optimiseAllModels:
                for model_id in self._diffusionModelHandler._getSDFmodel_ids():
                    sdModels.append(self._diffusionModelHandler.sdfHandler.getById(model_id))
            else:
                sdModels = [bestModel]
            for sdModel in sdModels:
                _mcRowRes = self._initialiseOutputDataStructure(residueCode, addMinimiserObj=False, addRates=False)
                if sdModel is None:
                    continue
                neededParams = sdModel.optimisedParams
                params = self._defaultMinimiserParams.getNewParamsByNames(neededParams)
                if self._estimatedS2 is not None:
                    if sv.S2 in params:
                        params[sv.S2].value = self._estimatedS2  #stariting point only
                for i in range(self.DiCount):
                    i += 1
                    diParam = self._defaultMinimiserParams.get(f'{sv.Di}_{i}')
                    params.add(diParam)

                if sv.TE in params:
                    initialTe, minTe, maxTe = self._estimateTeValues
                    params[sv.TE].set(value=initialTe, vary=True, min=minTe, max=maxTe)

                for i, DiValue in enumerate(self._initialDi):
                    params[f'{sv.Di}_{i + 1}'].set(value=DiValue, vary=True)

                for i in range(self.DiCount):
                    params[f'{sv.Di}_{i + 1}'].set(value=DiValues[i], vary=True)

                ratesExp = row['rates']
                errorsExp = row[f'rates{sv._ERR}']
                constantsDict = self._getConstantsDict()
                minimiserKwargs = {'fcn_args': (self, sdModel, self.rateColumns, ratesExp, errorsExp, constantsDict, residueCode)}
                mc = MonteCarloSimulation(Minimizer, params, self._localObjectiveFunction, minimiserMethod='differential_evolution', nSamples=self._errIter, **minimiserKwargs)
                mcParams = mc.estimateUncertainties(prefixMessage=f'Computing ResidueCode {residueCode}. Model Id {sdModel.model_id}. ')
                _mcRowRes[sv.MODEL_ID] = sdModel.model_id

                _mcRowRes[sv.NMRRESIDUECODE] = residueCode
                for i, (paramName, param) in enumerate(mcParams.items()):
                    _mcRowRes[paramName] = param.value
                    _mcRowRes[f'{paramName}{sv._ERR}'] = param.stderr
                Dis = self._defaultMinimiserParams._getDiValuesFromParams(mcParams)
                DiErrs = self._defaultMinimiserParams._getDiErrValuesFromParams(mcParams)
                tiValues = self._getTiFromDi(Dis)
                tiErrs = self._getTiFromDi(DiErrs)
                ciValues = self._getCiValues(Dis, residueCode)
                paramDict = params.valuesdict()
                paramDict[sv.Ci] = ciValues
                paramDict[sv.Ti] = tiValues
                predictions =  self._calculateRatesFromParams(paramDict, sdModel, neededRates=self.rateColumns, constantsDict=constantsDict)
                x2 = calculateChiSquared(ratesExp, predictions, errorsExp)
                _mcRowRes[sv.CHISQR] = x2
                for i, value in enumerate(tiValues):
                    _mcRowRes[f'{sv.Ti}_{i+1}'] = tiValues[i]
                    _mcRowRes[f'{sv.Ti}_{i+1}{sv._ERR}'] = tiErrs[i]
                    _mcRowRes[f'{sv.Ci}_{i+1}'] = ciValues[i]
                finalResultRows[sdModel.model_id].append(_mcRowRes)
                if sdModel == bestModel:
                    finalResultRowsByBestModel.append(_mcRowRes)
        if self._optimiseAllModels: # create the dataFrame only if necessary
            for modId, rows in finalResultRows.items():
                _mcResult = pd.DataFrame(rows)
                tcMedian, tcErrMedian = self._getFinalTc(_mcResult)
                _mcResult[sv.TC] = tcMedian
                _mcResult[sv.TC_ERR] = tcErrMedian
                dataFrameName = f'Step_{stepCount}_sdModel-{modId}_Final_Optimisation'
                self.resultDataFrames[dataFrameName] = _mcResult

        bestModelDataFrame = pd.DataFrame(finalResultRowsByBestModel)
        tcMedian, tcErrMedian = self._getFinalTc(bestModelDataFrame)
        bestModelDataFrame[sv.TC] = tcMedian
        bestModelDataFrame[sv.TC_ERR] = tcErrMedian
        dataFrameName = f'Step_{stepCount}_bestModels_Final_Optimisation'
        self.resultDataFrames[dataFrameName] = bestModelDataFrame
        self._finalDataFrame = bestModelDataFrame

        endTime = time.time()
        elapsedTime = formatElapsedTime(startTime, endTime)
        getModelAnalysisLogger().info(f'--- Minimisation completed in {elapsedTime} ---')


    def _logInitialEstimates(self):
        _teFactor = 1e12 # convert to ps
        _tcFactor = 1e9 # convert to ns
        _initialTcScaled = self._initialTc*_tcFactor
        _estimateTeValuesScaled = self._estimateTeValues*_teFactor
        getModelAnalysisLogger().info(f'Estimating the starting values for the minimisation...')
        getModelAnalysisLogger().info(f'Estimate Tc (ns): {_initialTcScaled }')
        getModelAnalysisLogger().info(f'Estimate Di: {self._initialDi}')
        getModelAnalysisLogger().info(f'Estimate Global S2: {self._estimatedS2}')
        getModelAnalysisLogger().info(f'Estimate Global Te (ps): {_estimateTeValuesScaled[0]}; Constraints:  {_estimateTeValuesScaled[1]},  {_estimateTeValuesScaled[2]} ')
        getModelAnalysisLogger().info('--- Minimisation started ---')

    def _getFinalTc(self, df):
        """Given the Ti and Ti_Errs do the mean per residue, and the median of all residues to get the global Tc """
        tcMedian = np.nan
        tcErrMedian = np.nan
        tiColumns = [f'{sv.Ti}_{i + 1}' for i in range(self.TiCount)]
        tiErrColumns = [f'{sv.Ti}_{i + 1}{sv._ERR}' for i in range(self.TiCount)]
        tiValues = df[tiColumns].values
        tiErrValues = df[tiErrColumns].values
        means = []
        meanErrs = []
        for tiRow, tiErrRow in zip(tiValues, tiErrValues):
            rowValues = [v for v in tiRow if v not in [None, np.nan]]
            rowErrValues = [v for v in tiErrRow if v not in [None, np.nan]]
            m = np.nanmean(rowValues)
            mE = np.nanmean(rowErrValues)
            if m is not None:
                means.append(m)
                if mE is not None:
                    meanErrs.append(mE)
        if len(means)>0:
            tcMedian = np.nanmedian(np.array(means))
            if len(meanErrs) > 0:
                tcErrMedian = np.nanmedian(np.array(meanErrs))
        #### vectorising this was problematic for nan/Nones
        # tiValues[tiValues == None] = np.nan
        # tiErrValues[tiErrValues == None] = np.nan
        # tcMean = np.nanmean(tiValues, axis=1)
        # tcErrMean =np.nanmean(tiErrValues, axis=1)
        # tcMedian = np.nanmedian(tcMean)
        # tcErrMedian = np.nanmedian(tcErrMean)
        return tcMedian, tcErrMedian

    def _getTotalModelScore(self, df):
        """
        Get the total model Selection score
        :param df:
        :return:
        """

    def _storeMinimiserIterationProgress(self, params, iter, score, diffusionModel , sdModel, neededRates, expRates, expErrors, constantsDict, residueCode, *args, **kwargs):
        """Internal to the minimiser. This is a special callback function to store the progress in a Pandas DataFrame and is only called from within the minimiser iter_cb argument.
        It has a specific defined signature. """
        try:
            paramDict = params.valuesdict()  # these are the optimised params from the minimiser: tm, te, rex etc. as a dict
            Dis = _DefaultParameters._getDiValuesFromParams(params)
            ## get Ti and Ci to params to calculate the theoretical rates and scores based on the Diffusion Model
            paramDict[sv.Ci] = diffusionModel._getCiValues(Dis, residueCode)
            paramDict[sv.Ti] = diffusionModel._getTiFromDi(Dis)
            predictions =  diffusionModel._calculateRatesFromParams(paramDict, sdModel, neededRates=neededRates, constantsDict=constantsDict)
            dfDict = self._progressData[residueCode]
            df = dfDict[sdModel.model_id]
            x2 = calculateChiSquared(expRates, predictions, expErrors)
            scoreFunc = self._modelSelectionObj.methodFunc
            score = scoreFunc(sdModel.model_id, len(expRates), x2)
            df.loc[iter, sv.CHISQR] = x2
            df.loc[iter, self._modelSelectionMethod] = score
            for paramName, param in params.items():
                df.loc[iter,paramName] = param.value
            for i, field in enumerate(constantsDict):
                for j, rate in enumerate(neededRates):
                    ix = i * len(neededRates) + j
                    expValue = expRates[ix]
                    expError = expErrors[ix]
                    pValue = predictions[ix]
                    df.loc[iter, f'{rate}_{field}'] = expValue
                    df.loc[iter, f'{rate}{sv._ERR}_{field}'] = expError
                    df.loc[iter, f'{rate}_{field}_p'] = pValue
                    df.loc[iter, sv.MODEL_ID] = sdModel.model_id
            # getModelAnalysisLogger(MA_INTERNAL_LOGGER).info(f'Progress stored for residue {residueCode}')
        except Exception as e:
            getModelAnalysisLogger().warn(f'Cannot store progress. {e}')

    def _getInitialTc(self):
        """Get the initial TauC, overall correlation time, from the rates, filtering-out values with NOE < 0.65 which are indicative of fast internal mobility.
         We could add filter To allow the anisotropic tumbling effect as
          - values of [(<R2 > - Rei)/<R2 >) - (<R1 > - R1i )/<R1 >)] > 1.5 x the std of this difference to be filtered out
         """
        ratesDataBySF = self._diffusionModelHandler.getRatesDataBySF()
        taucFields = []
        for sf, df in ratesDataBySF.items():
            r1 = df[sv.R1].values
            r2 = df[sv.R2].values
            noe = df[sv.HETNOE].values
            fR1, fR2 = _filterLowNoeFromR1R2(r1, r2, noe, 0.65) # filter-out values with NOE <0.65 indicative of fast internal mobility.
            localTcs = estimateOverallCorrelationTimeFromR1R2(fR1, fR2, spectrometerFrequency=float(sf))
            fieldTc = np.median(localTcs)
            taucFields.append(fieldTc)
        tc = np.mean(taucFields)
        return tc

    def _getInitialS2(self):
        """Get the initial estimate of S2 based on the R2/R1 ratio.  See spectralDensityLib.estimateAverageS2 for documentation and references."""

        ratesDataBySF = self._diffusionModelHandler.getRatesDataBySF()
        s2Fields = []
        for sf, df in ratesDataBySF.items():
            r1 = df[sv.R1].values
            r2 = df[sv.R2].values
            noe = df[sv.HETNOE].values
            s2 = estimateAverageS2(r1, r2, noe=noe, noeExclusionLimit=0.65, method='median', proportiontocut=.1)
            s2Fields.append(s2)
        s2 = np.mean(s2Fields)
        return s2

    def _getInitialTe(self, tc, teDropFoldFromTc=20, minTeDropFoldFromTc=1000, maxTeDropFoldFromTc=2):
        """
        Estimate Te, minTe, and maxTe based on fraction drops from Tc, ensuring no values exceed Tc.

        Parameters:
        :param tc: total correlation time
        :param teDropFoldFromTc (float): Fraction drop from Tc to estimate the initial Te.
        :param minTeDropFoldFromTc (float): a dropping fold factor from Tc to set the Te lower bound
        :param dropMaxTeFraction (float): a dropping fold factor from Tc to set the Te upper bound

        Returns: np.array: Te, minTe, and maxTe in nanoseconds, constrained between the minimum threshold and Tc.
            For Example a Tc of 4ns:  Tc=4, teDropFoldFromTc=20, minTeDropFoldFromTc=1000, maxTeDropFoldFromTc=2
                Te = 0.2 (ns) or 200 ps
                minTe = 0.004
                maxTe = 2
        Typical ranges of internal correlation times (Te) for proteins, DNA, and RNA.
        te_summary = {
            "Proteins": {
                            "Globular Proteins"                : "100 ps to 1 ns",
                            "Membrane Proteins"                : "200 ps to several ns",
                            "Intrinsically Disordered Proteins": "50 ps to 300 ps",
                            "Protein Complexes"                : "1 ns to 10 ns or more"
                            },
            "DNA"     : {
                            "Double-Stranded DNA (dsDNA)": "100 ps to 2 ns",
                            "Single-Stranded DNA (ssDNA)": "50 ps to 200 ps"
                            },
            "RNA"     : {
                            "Messenger RNA (mRNA)"                : "100 ps to 1 ns",
                            "Ribosomal RNA (rRNA)"                : "200 ps to several ns",
                            "Transfer RNA (tRNA)"                 : "200 ps to 1 ns",
                            "Intrinsically Disordered RNA Regions": "50 ps to 300 ps"
                            }
                        }

        """

        # Calculate Tc from DiValues
        # tc = np.nanmean(self._getTiFromDi(DiValues))

        # Calculate Te, minTe, and maxTe
        te = tc / teDropFoldFromTc
        minTe = tc / minTeDropFoldFromTc
        maxTe = tc / maxTeDropFoldFromTc

        # Ensure values do not exceed Tc
        teConstrained = np.minimum(te, tc)
        maxTeConstrained = np.minimum(maxTe, tc)

        # Ensure minTe is less than maxTe, Te, and Tc
        minTeConstrained = np.minimum(minTe, tc)
        minTeConstrained = np.minimum(minTeConstrained, maxTeConstrained)  # Ensure minTe < maxTe
        minTeConstrained = np.minimum(minTeConstrained, teConstrained)  # Ensure minTe < Te

        return np.array([teConstrained, minTeConstrained, maxTeConstrained])

    def _getCiValues(self, DiValues, residueCode):
        """
        Get the Spectral density Coefficients (weights) depending on the Model's Di values
        Subclassed in the various model.
        :param Di: 1D array. different length  based on the diffusional model. (1-3-5 for Iso, Axially-Symmetric, Anisotropic)
        :return: 1D array.
        """
        return np.array([])

    @staticmethod
    def _getDiFromTi(Ti):
        """
        Convert the  Tau Values  to the Diffusional Tensor value depending on the Model
        Subclassed in the various model.
        :param Ti: 1D array. Tau_is. Different length  based on the diffusional model. (1-3-5 for Iso, Axially-Symmetric, Anisotropic)
        :return: 1D array.
        """
        return np.array([])

    @staticmethod
    def _getTiFromDi(Di):
        """
        Convert the Diffusional Tensor value to the Tau Values depending on the Model
        Subclassed in the various model. See docs there.
        :param Di: 1D array. different length  based on the diffusional model. (1-3-5 for Iso, Axially-Symmetric, Anisotropic)
        :return: 1D array.
        """
        return np.array([])

    @staticmethod
    def _getDisoFromTc(Tc):
        """
        Convert the Isotropic single global Correlation time Tc to the single Diffusion parameter Diso.
        :param Tc: float. in s
        :return: Diso: float
        """
        Diso = 1 / (6*Tc)
        return Diso

    def _getInitialDiEstimatesFromTc(self, Tc):
        """Subclassed in the various model.  """
        return np.array([self._getDisoFromTc(Tc)])

    @staticmethod
    def _reorderColumns(df):
        """
         Reorders columns of a DataFrame to ensure that columns with '_err' suffixes follow
        their corresponding base columns, while preserving the original order of columns.
        :param df:
        :return: pd.DataFrame: The DataFrame with columns reordered as described.
        """
        columns = df.columns.tolist()
        # Create a mapping of base columns to their '_err' counterparts
        baseToErr = {col.replace(sv._ERR, ''): col for col in columns if sv._ERR in col}
        reorderedColumns = []
        seenColumns = set()
        # Reorder columns based on the original order
        for col in columns:
            if col in baseToErr:
                # Add base column
                reorderedColumns.append(col)
                seenColumns.add(col)
                # Add corresponding '_err' column if it exists
                if baseToErr[col] not in seenColumns:
                    reorderedColumns.append(baseToErr[col])
                    seenColumns.add(baseToErr[col])
            elif col not in seenColumns:
                reorderedColumns.append(col)
                seenColumns.add(col)
        # Reorder the DataFrame based on the new column order
        return df[reorderedColumns]

    def writeResults(self):
        """ Save the various frames."""
        outputdir = self._outputsHandler._fetchTablesDirPath(self.name)
        for dataFrameName, dataFrame in self.resultDataFrames.items():
            dataFrame = self._reorderColumns(dataFrame)
            outputPath = f'{outputdir}/{dataFrameName}.csv'
            dataFrame.to_csv(outputPath)
            getModelAnalysisLogger().info(f'Exported result: {dataFrameName} to {outputPath}')

        if self._modelSelectionObj._storeEvaluations:
            outputPath = f'{outputdir}/_modelSelectionEvaluations.csv'
            self._modelSelectionObj._save(outputPath)
            getModelAnalysisLogger().info(f'Exported Model Selection Evaluations to {outputPath}')

        if self._storeMinimiserProgress:
            for residueCode, _progressData in self._progressData.items():
                interimDir =  aPath(fetchDir(outputdir, 'minimiserProgress'))
                outputDir = aPath(fetchDir(interimDir, str(residueCode)))
                for modId, dataFrame in _progressData.items():
                    outputPath = outputDir / f'{residueCode}_Model_{modId}.csv'
                    dataFrame = self._reorderColumns(dataFrame)
                    dataFrame.to_csv(outputPath)
                    getModelAnalysisLogger().info(f'Exported Model ID: {modId} minimisation progress to {outputPath}')


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ~~~~~~~~~~~~~~~~~~~~        Isotropic Model           ~~~~~~~~~~~~~~~~~~~
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


class IsotropicModel(LipariSzaboModel):
    name = sv.ISOTROPIC
    model_id = 1
    TiCount = 1  # described total rotational correlation time count
    DiCount = 1
    molecularStructureNeeded = False


    def _getCiValues(self, DiValues, residueCode):
        """ In the isotropic model the single weight is equal to 1"""
        return np.array([1])

    @staticmethod
    def _getTiFromDi(Di):
        """
        The single correlation time T1 is equivalent to the global tumbling time Tc given by  1 / (6*Diso)
        :param Di: 1D array. Length of 1.
        :return: 1D array.
        """
        Ti = LipariSzaboModel._getDisoFromTc(Di)
        return np.array(Ti)

    @staticmethod
    def _getDiFromTi(Ti):
        """ Similarly to Diso From Tc. Di given by  1 / (6*Tc) """
        Di = LipariSzaboModel._getDisoFromTc(Ti)
        return np.array(Di)

    def _getInitialDiEstimatesFromTc(self, Tc):
        """Subclassed in the various model.  """
        return np.array([self._getDisoFromTc(Tc)])

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ~~~~~~~~~~~~~~~~~         Axial Symmetric Model           ~~~~~~~~~~~~~~~~
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


class AxialSymmetricModel(LipariSzaboModel):
    name =  sv.AXIALLY_SYMMETRIC
    model_id = 2
    TiCount = 3
    DiCount = 2 # corresponds to  Di_1 -> Dperpendicular; Di_2 -> Dparallel

    molecularStructureNeeded = True

    def _getCiValues(self, DiValues, residueCode):
        """
        Calculate the coefficients for an Axially Symmetric rotational Diffusion model
        DiValues are not used for this model.
        Reference:
        E.q 12 option1 The role of protein motions in molecular recognition: insights from heteronuclear NMR relaxation measurements. R. Andrew Atkinson, Bruno Kieffer.
        Progress in Nuclear Magnetic Resonance Spectroscopy 44 (2004) 141–187.

        Latex
            J(w) eq. 12 of reference
            J(\omega) = \frac{2}{5} \biggl[ A \frac {\tau_A} {1+\omega^2\tau_A^2} + B \frac {\tau_B} {1+\omega^2\tau_B^2} + C \frac {\tau_C} {1+\omega^2\tau_C^2} \biggr]
            Coefficients
            x =  \cos \theta
            A = \frac{1}{4} \: (3 x^2 -1)^2
            B = 3x^2 (1-x^2)
            C = \frac{3}{4}(x^2 -1)^2
            where theta is the angle between the N-H vector and the unique axis of the diffusion tensor
        """
        if residueCode not in self._NH_anglesDict:
            return np.array([np.nan, np.nan, np.nan])
        theta, thetaStd = self._NH_anglesDict.get(residueCode)
        x = np.cos(theta)
        A = (1/4) * (3 * (x**2) - 1)**2
        B = 3*(x**2) * (1 - x**2)
        C = (3 / 4) * ((x**2) - 1)**2
        return np.array([A, B, C])

    @staticmethod
    def _getTiFromDi(Di):
        """  Convert the Di to Ti for the Axially symmetric model"""
        D_perpendicular,  D_parallel = Di
        ta = 1/(6*D_perpendicular)
        tb = 1/(D_parallel+(5*D_perpendicular))
        tc = 1/((4*D_parallel )+ (2*D_perpendicular))
        return np.array([ta, tb, tc])
    

    def _getInitialDiEstimatesFromTc(self, Tc):
        """The initial Tis,
            - prolate case
                Dx = Dy = Dperpendicular = 0.75*Diso;
                Dz = Dparallel = 1.25*Diso
            - oblate case
                Dx = 0.75*Diso
                Dy = Dz = 1.25*Diso
        """
        structureHandler = self._diffusionModelHandler.structureHandler
        shape = structureHandler.getSpheroidShape()
        Diso = self._getDisoFromTc(Tc)
        Dperpendicular, Dparallel = Diso, Diso

        if shape == sv.PROLATE:
            Dx = Dy = Dperpendicular = 0.75 * Diso
            Dz = Dparallel = 1.25 * Diso

        elif shape == sv.OBLATE:
            Dy = Dz = Dperpendicular = 1.25*Diso
            Dx = Dparallel = 0.75 * Diso
        return np.array([Dperpendicular, Dparallel])

    def _calculateTiFromStructure(self):
        """
        :return: array of Ta, Tb, Tc
        """
        structureHandler = self._diffusionModelHandler.structureHandler
        shape = structureHandler.getSpheroidShape()
        # insert the shape information
        D_perp, D_parallel = structureHandler.getDiffusionCoefficientsForSpheroid()
        Di = np.array([D_perp, D_parallel])
        ta, tb, tc = self._getTiFromDi(Di)
        return np.array([ta, tb, tc])



# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ~~~~~~~~~~~~~~~~~         Fully Anisotropic Model           ~~~~~~~~~~~~~~~~
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

class FullyAnisotropicModel(LipariSzaboModel):
    name = sv.ANISOTROPIC
    model_id = 3
    TiCount = 5
    DiCount = 3 # expressed as Di_1 to Di_3 and correspond to   Dxx; Dyy; Dzz
    molecularStructureNeeded = True


    def _getInitialDiEstimatesFromTc(self, Tc):
        """The initial Tis,
        """
        Diso = self._getDisoFromTc(Tc)
        Dx = 0.75 * Diso
        Dy =  Diso
        Dz = 1.25 * Diso
        Dis = np.array([Dx, Dy, Dz])
        return Dis

    @staticmethod
    def _calculateAnisotropicEnergy(xyz, deltas):
        """A Vectorised function to calculate the Anisotropy Energy.
        Note this is equal to a more explicit version as:
            _et1 = delta1 * ((3 * x**4) + (6 * (y**2 * z**2)) - 1)
            _et2 = delta2 * ((3 * y**4) + (6 * (x**2 * z**2)) - 1)
            _et3 = delta3 * ((3 * z**4) + (6 * (x**2 * y**2)) - 1)
            energy = (_et1 + _et2 + _et3) / 6
        """
        prodTerms = 6 * np.prod(xyz**2, axis=0) / xyz**2
        energy = deltas * (3 * xyz**4 + prodTerms - 1)
        return np.sum(energy) / 6

    def _getCiValues_(self, DiValues, residueCode):
        """
        Get the Spectral density Coefficients (weights) depending on the Model's Di values
        Subclassed in the various model.
        :param Di: 1D array.  length  of 5 for the Anisotropic model.
        :return: 1D array.
        """
        # DiValues = self._initialDi
        x, y, z  = xyz = self._NH_cosineAnglesDict.get(residueCode)
        D1, D2, D3 = DiValues
        ## Calculate R and L^2
        R = np.mean(DiValues)
        L2 = np.mean([D1*D2, D1*D3, D2*D3])
        # ## Calculate deltas
        deltas = (DiValues - R) / np.sqrt(R**2 - L2)
        ## Calculate C1, C2, C3
        C1 = 6 * y**2 * z**2
        C2 = 6 * x**2 * z**2
        C3 = 6 * x**2 * y**2
        ## Calculate e and d
        e = self._calculateAnisotropicEnergy(xyz, deltas)
        d = 0.5 * (3 * (x**4 + y**4 + z**4) - 1)
        ## Calculate C+, C-
        Cplus = d + e
        Cminus = d - e
        return np.array([C1, C2, C3, Cplus, Cminus])

    @staticmethod
    def _getTiFromDi_(Di):
        """  Convert the Di to Ti for the Anisotropic model"""
        D1, D2, D3 = Di
        R = np.mean([D1, D2, D3])
        L2 = np.mean([D1 * D2, D1 * D3, D2 * D3])
        tau1 = (4 * D1) + D2 + D3
        tau2 = D1 + (4 * D2) + D3
        tau3 = D1 + D2 + (4 * D3)
        tauPlus = 6 * (R + np.sqrt(R**2 - L2))
        tauMinus = 6 * (R - np.sqrt(R**2 - L2))
        return 1 / np.array([tau1, tau2, tau3, tauPlus, tauMinus])

    ## Other  implementations of same equations

    @staticmethod
    def _getTiFromDi(Di):
        """  Convert the Di to Ti for the Anisotropic model"""
        Dx, Dy, Dz = Di
        d1 = 4*Dx + Dy + Dz
        d2 = Dx + 4 * Dy + Dz
        d3 = Dx + Dy + 4*Dz
        k1 = Dy - Dx
        k2 = Dz - Dx
        k3 = np.mean(Di)
        k4 = np.sqrt(k1**2 - k1*k2 + k2**2)
        d4 = 6 * k3 + 2 * k4
        d5 = 6 * k3 - 2 * k4
        return 1 / np.array([d1, d2, d3, d4, d5])

    def _getCiValues(self, DiValues, residueCode):
        """
        Get the Spectral density Coefficients (weights) depending on the Model's Di values
        Subclassed in the various model.
        :param Di: 1D array.  length  of 5 for the Anisotropic model.
        :return: 1D array.
        """
        # DiValues = self._initialDi
        x, y, z  = xyz = self._NH_cosineAnglesDict.get(residueCode)
        Dx, Dy, Dz = DiValues
        k1 = Dy - Dx
        k2 = Dz - Dx
        k4 = np.sqrt(k1**2 - k1 * k2 + k2**2)
        delta1 = (-k1 - k2) / k4
        delta2 = (2*k1 - k2) / k4
        delta3 = (2*k2 - k1) / k4

        v1, v2 , v3 = x, y, z
        a1 = 3 * ((v2**2) * (v3**2))
        a2 = 3 * ((v1**2) * (v3**2))
        a3 = 3 * ((v1**2) * (v2**2))
        p1 = 1/4 * ((3 *(v1**4 + v2**4 + v3**4)) -1)
        p2 = 1/12 * ((delta1*(3*(v1**4) +( 2*a1) -1) )+( delta2*(3*(v2**4) + (2*a2) -1)) + (delta3*(3*(v3**4)+(2*a3)-1)))
        a4 = p1 - p2
        a5 = p1 + p2

        return np.array([a1,a2,a3,a4,a5])



    def _getCiValues_Rx(self, DiValues, residueCode):
        """
        Get the Spectral density Coefficients (weights) depending on the Model's Di values
        Subclassed in the various model.
        :param Di: 1D array.  length  of 5 for the Anisotropic model.
        :return: 1D array.
        """
        # DiValues = self._initialDi
        x, y, z  = xyz = self._NH_cosineAnglesDict.get(residueCode)
        Dx, Dy, Dz = DiValues
        Da = Dz - 1/2*(Dx + Dy)
        Dr = (Dy - Dx) / 2*Da
        R = np.sqrt(1+(3*(Dr**2)))
        d = (3 * (x**4 + y**4 + z**4)) -1
        e = 1/R * ((1+(3*Dr))*((x**4) + 2*(y**2)*(z**2)) + (1-3*Dr)*((y**4) + 2*(x**2)*(z**2)) - 2*((z**4) + 2*(x**2)*(y**2)))
        cm2 = 1/4 *(d-e)
        cm1 = 3*(y**2)*(z**2)
        c0 = 3*(x**2)*(z**2)
        c1 = 3*(x**2)*(y**2)
        c2 = 1/4 *(d+e)
        return np.array([cm2, cm1, c0, c1, c2])

    @staticmethod
    def _getTiFromDi_Rx(Di):
        """  Convert the Di to Ti for the Anisotropic model"""
        Dx, Dy, Dz = Di
        Diso = np.mean(Di)
        Da = Dz - 1/2*(Dx + Dy)
        Dr = (Dy - Dx) / 2*Da
        R = np.sqrt(1+(3*(Dr**2)))
        Dm2 = 6*Diso - 2*Da*R
        Dm1 = 6*Diso - Da * (1 + (3*Dr))
        D0 = 6*Diso - Da * (1 - (3*Dr))
        D1 = 6*Diso + 2*Da
        D2 = 6*Diso + 2*Da*R
        return 1 / np.array([Dm2, Dm1, D0, D1, D2])


# ~~~~~~~~~ Register the Models ~~~~~~~~~~ #

DiffusionModelHandler.register(IsotropicModel)
DiffusionModelHandler.register(AxialSymmetricModel)
DiffusionModelHandler.register(FullyAnisotropicModel)


