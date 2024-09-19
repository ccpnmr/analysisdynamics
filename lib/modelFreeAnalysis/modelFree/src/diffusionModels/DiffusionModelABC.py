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
from ..modelSelectionLib import _ModelSelection
from ..minimisationScoringFunctions import calculateChiSquared
from ..SpectralDensityFunctionsConstants import SDMConstants
from ..io.Logger import getLogger, MF_INTERNAL_LOGGER, MF_USR_LOGGER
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
        self._initModelFromSettings()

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
            getLogger().debug(f'Starting Minimisation {model} -- {modelName}')
            self.activeModel = model(self)
        else:
            raise RuntimeError(f'This model is not yet available -- {modelName}')

    def startMinimisation(self):
        if self.activeModel:
            self.activeModel.startMinimisation()
            self.activeModel.writeResults()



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
        self._defaultMinimiserParams = _DefaultParameters(self.TiCount , self.DiCount)
        self._storeMinimiserProgress = False # store each evaluation result in a separate file. (use only for testing)
        self._progressData = {} #this will be a dict of dict of DataFrames! {residueCode1: {model_1: data, model_2: data}}
        self._minimiserAccuracyPreset = self._settingsHandler.minimisationAccuracy
        self._modelSelectionMethod = self._settingsHandler.modelSelectionMethod
        self._modelSelectionObj = _ModelSelection(methodName=self._modelSelectionMethod, evaluationDataFrame=None, storeEvaluations=False)
        self.resultDataFrames = {}
        self._NH_anglesDict = self._structureHandler.get_NH_anglesByResidueDict()
        self. _NH_cosineAnglesDict =  self._structureHandler.get_NH_cosineAnglesByResidueDict()
        # if self._structureHandler.structureObj is None and self.molecularStructureNeeded:
        #     raise RuntimeError('This model requires a valid molecular structure to compute the Parameters')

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

            for i, DiValue in enumerate(DiValues):
                params[f'{sv.Di}_{i+1}'].set(value=DiValue, vary=varyTensorParams)
            getLogger(MF_INTERNAL_LOGGER).info(f'Computing Model id {model_id} with params: {params}')
            if self._storeMinimiserProgress:
                progressDict = self._progressData[residueCode]
                progressDict[model_id] = pd.DataFrame(columns=self._defaultMinimiserParams.names)
                minimizer = Minimizer(self._localObjectiveFunction, params, fcn_args=(self, sdModel, self.rateColumns, ratesExp, errorsExp, constantsDict, residueCode),
                                      method='differential_evolution', iter_cb=self._storeMinimiserIterationProgress)  #this is a callback for each minimisation step sent by the minimiser
            else:
                minimizer = Minimizer(self._localObjectiveFunction, params, fcn_args=(self, sdModel, self.rateColumns, ratesExp, errorsExp, constantsDict, residueCode), method='differential_evolution', )

            # Perform the optimisation
            minSettings = MinimiserSettingsPreset.getPreset(self._minimiserAccuracyPreset)
            getLogger(MF_INTERNAL_LOGGER).info(f'Minimiser settings: {minSettings}')
            try:
                result = minimizer.minimize(method='differential_evolution', **minSettings)
                result.model_id = model_id
                usedModels.append(sdModel)
                hasConverged = result.success
                if hasConverged: #keep the model for the selection only if it has converged
                    results.append(result)
                else:
                    getLogger(MF_INTERNAL_LOGGER).info(f'Minimisation not converged for residueCode: {residueCode}. Model id: {model_id}. settings: {minSettings} ')
            except Exception as error:
                getLogger(MF_INTERNAL_LOGGER).warn(f'Minimisation Failed for residueCode: {residueCode}. Model id: {model_id}. ')

        n = len(ratesExp)
        bestMinimiserResult = self._modelSelectionObj._getBestModel(residueCode, usedModels, results, n, iterationCount=iterationCount)
        if bestMinimiserResult is None:
            getLogger(MF_USR_LOGGER).info(f'Minimisation failed for residueCode: {residueCode}. ')
            getLogger(MF_INTERNAL_LOGGER).info(f'Minimisation failed for residueCode: {residueCode}. ')
            return
        getLogger(MF_USR_LOGGER).info(f'Minimisation completed for residueCode: {residueCode}. Model_ID: {bestMinimiserResult.model_id}. {bestMinimiserResult.params.valuesdict()} ')
        return bestMinimiserResult
    
    def _initialiseOutputDataStructure(self, residueCode, addMinimiserObj=False, addRates=False ):
        rowDict = dict()
        rowDict[sv.NMRRESIDUECODE] = residueCode
        rowDict['model_id'] = None
        for i in range(self.TiCount):
            rowDict[f'{sv.Ti}_{i + 1}'] = np.nan
            rowDict[f'{sv.Ti}_{i + 1}{sv._ERR}'] = np.nan
            rowDict[f'{sv.Ci}_{i + 1}'] = np.nan
        rowDict[sv.TC] = np.nan
        rowDict.update(self._defaultMinimiserParams.asEmptyDict)
        if addMinimiserObj:
            rowDict[sv.MINIMISER_OBJ] = None
        if addRates:
            rowDict['rates'] = []
            rowDict[f'rates{sv._ERR}'] = []
        return rowDict

    def startMinimisation(self):

        getLogger().info('Minimisation started.')
        getLogger().info(f'Active model: {self.name}')
        startTime = time.time()
        ratesData = self._diffusionModelHandler.getRatesData()
        dataGroupedByResidue = ratesData.groupby(sv.NMRRESIDUECODE)

        ## ~~~~~~~ Step 1): Initial Ti, Di, S^2  estimation (analyitical) ~~~~~~~~~~~~ #

        stepCount = 1
        tc = self._getInitialTc()
        self._estimatedS2  = self._getInitialS2()
        DiValues =  self._getInitialDiEstimatesFromTc(tc)  # just the initial values prior to minimisation (model dependent)

        getLogger().info(f'Estimate Tc: {tc}')
        getLogger().info(f'Estimate Di: {DiValues}')
        getLogger().info(f'Estimate S2: {self._estimatedS2}')
        getLogger().info('Fitting started')
        stepCount += 1

        ## ~~~~ Step 2): Local Minimisation for the Model selection.  ~~~~ #
        ##  Using the estimated Di, keep the param fix and do a model selection.

        resultRows = []
        getLogger().info(f'Starting model Selection. Estimated initial Tc: {tc} ...')
        for residueCode, residueData in dataGroupedByResidue:
            minimiserResult = self._minimiseResidue(residueData, DiValues=DiValues, varyTensorParams=False,  iterationCount=stepCount)
            _rowRes = self._initialiseOutputDataStructure(residueCode, addMinimiserObj=True, addRates=True)
            if minimiserResult is not None:
                _rowRes['model_id'] = minimiserResult.model_id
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
        dataFrameName = f'Step_{stepCount}_modelSelection'
        self.resultDataFrames[dataFrameName] = globalDataFrame

        stepCount += 1
        # ~~~~ Step 3) individual residues with Tc variable, global X2~~~~ #
        ##  Get the median Tc  as the initial value, keep it fix and do a model selection.
        getLogger().info('Computing step 3....')
        finalResultRows = []
        getLogger().info(f'Starting final optimisation. Tc variable: {tc} ...')
        for ix, row in globalDataFrame.iterrows():
            residueCode = row[sv.NMRRESIDUECODE]
            _mcRowRes = self._initialiseOutputDataStructure(residueCode, addMinimiserObj=False, addRates=False)
            minimiserResult = row[sv.MINIMISER_OBJ]
            if minimiserResult is None: #this is the case if the minimisation did not converge in the previous step
                finalResultRows.append(_mcRowRes)
                continue
            # we need to unfix Tc
            params = minimiserResult.params
            for i in range(self.DiCount):
                params[f'{sv.Di}_{i + 1}'].set(value=DiValues[i], vary=True)
            ratesExp = row['rates']
            errorsExp = row[f'rates{sv._ERR}']
            sdModel = self._diffusionModelHandler.sdfHandler.getById(minimiserResult.model_id)
            minimiserKwargs = {'fcn_args': (self, sdModel, self.rateColumns, ratesExp, errorsExp, self._getConstantsDict(), residueCode)}
            mc = MonteCarloSimulation(Minimizer, params, self._localObjectiveFunction, minimiserMethod='differential_evolution', nSamples=self._errIter, **minimiserKwargs)
            mcParams = mc.estimateUncertainties(prefixMessage=f'Computing {residueCode}. ')
            _mcRowRes['model_id'] = minimiserResult.model_id
            _mcRowRes[sv.NMRRESIDUECODE] = residueCode
            for i, (paramName, param) in enumerate(mcParams.items()):
                _mcRowRes[paramName] = param.value
                _mcRowRes[f'{paramName}{sv._ERR}'] = param.stderr
            Dis = self._defaultMinimiserParams._getDiValuesFromParams(mcParams)
            DiErrs = self._defaultMinimiserParams._getDiErrValuesFromParams(mcParams)
            tiValues = self._getTiFromDi(Dis)
            tiErrs = self._getTiFromDi(DiErrs)
            ciValues = self._getCiValues(Dis, residueCode)
            for i, value in enumerate(tiValues):
                _mcRowRes[f'{sv.Ti}_{i+1}'] = tiValues[i]
                _mcRowRes[f'{sv.Ti}_{i+1}{sv._ERR}'] = tiErrs[i]
                _mcRowRes[f'{sv.Ci}_{i+1}'] = ciValues[i]
            finalResultRows.append(_mcRowRes)

        _mcResult = pd.DataFrame(finalResultRows)
        tcMedian, tcErrMedian = self._getFinalTc(_mcResult)
        _mcResult[sv.TC] = tcMedian
        _mcResult[sv.TC_ERR] = tcErrMedian
        dataFrameName = f'Step_{stepCount}_finalOptimisation'
        self.resultDataFrames[dataFrameName] = _mcResult
        endTime = time.time()
        elapsedTime = formatElapsedTime(startTime, endTime)
        getLogger().info(f'Minimisation completed in {elapsedTime}')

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
                    df.loc[iter, f'model_id'] = sdModel.model_id
            getLogger(MF_INTERNAL_LOGGER).info(f'Progress stored for residue {residueCode}')
        except Exception as e:
            getLogger().warn(f'Cannot store progress. {e}')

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
        pass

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
            getLogger().info(f'Exported result: {dataFrameName} to {outputPath}')

        if self._modelSelectionObj._storeEvaluations:
            outputPath = f'{outputdir}/_modelSelectionEvaluations.csv'
            self._modelSelectionObj._save(outputPath)
            getLogger().info(f'Exported Model Selection Evaluations to {outputPath}')

        if self._storeMinimiserProgress:
            for residueCode, _progressData in self._progressData.items():
                interimDir =  aPath(fetchDir(outputdir, 'minimiserProgress'))
                outputDir = aPath(fetchDir(interimDir, str(residueCode)))
                for modId, dataFrame in _progressData.items():
                    outputPath = outputDir / f'{residueCode}_Model_{modId}.csv'
                    dataFrame = self._reorderColumns(dataFrame)
                    dataFrame.to_csv(outputPath)
                    getLogger().info(f'Exported Model ID: {modId} minimisation progress to {outputPath}')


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
            - prolate case
                Dx = Dy = Dperpendicular = 0.75*Diso;
                Dz = Dparallel = 1.25*Diso
            - oblate case
                Dx = 0.75*Diso
                Dy = Dz = 1.25*Diso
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

    def _getCiValues(self, DiValues, residueCode):
        """
        Get the Spectral density Coefficients (weights) depending on the Model's Di values
        Subclassed in the various model.
        :param Di: 1D array.  length  of 5 for the Anisotropic model.
        :return: 1D array.
        """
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
    def _calculateTiFromDiso(D1, D2, D3):
        """
        :param D_iso: Diffusion Isotropic value.
        :return: array of Tau1, tau2, tau3, tauPlus, tauMinus
        """
        R = np.mean([D1, D2, D3])
        L2 = np.mean([D1*D2, D1*D3, D2*D3])
        tau1 =  (4*D1) + D2 + D3
        tau2 = D1 + (4*D2) + D3
        tau3 = D1 + D2 + (4*D3)
        tauPlus =  6 * (R + np.sqrt(R**2 - L2))
        tauMinus = 6 * (R - np.sqrt(R**2 - L2))
        return 1/np.array([tau1, tau2, tau3, tauPlus, tauMinus])


    # def startMinimisation(self):
    #
    #     getLogger().info('Minimisation started.')
    #     getLogger().info(f'Active model: {self.name}')
    #     startTime = time.time()
    #     ratesData = self._diffusionModelHandler.getRatesData()
    #     dataGroupedByResidue = ratesData.groupby(sv.NMRRESIDUECODE)
    #
    #     structureHandler = self._diffusionModelHandler.structureHandler
    #     _NH_anglesDict = structureHandler.get_NH_cosineAnglesByResidueDict()
    #
    #
    #     ## ~~~~~~~ Step 1): Local Minimisation for initial Tc estimation ~~~~~~~~~~~~ #
    #     ## we loop residue by residue and we do the first optimisation with Tc variable
    #     n = 1
    #     stepCount = 1
    #     getLogger().info('Fitting started')
    #     resultRows = []
    #
    #     self._estimatedTc = tc = self._getInitialTc()
    #     self._estimatedS2 = self._getInitialS2()
    #
    #     getLogger().info(f'Estimate Tc: {self._estimatedTc}')
    #     getLogger().info(f'Estimate S2: {self._estimatedS2}')
    #
    #     getLogger().info('Fitting started')
    #     Diso = 1 / (6 * tc)
    #     Dx = 0.75 * Diso
    #     Dy =  Diso
    #     Dz = 1.25 * Diso
    #     Dis = (Dx, Dy, Dz)
    #     getLogger().info(f'Initial Diffusion tensor values (Dx, Dy, Dz): {Dis}')
    #     getLogger().info(f'Starting Model-Selection step...')
    #
    #     for residueCode, residueData in dataGroupedByResidue:
    #         cosVector = _NH_anglesDict.get(residueCode)
    #         sdfHandler = self._diffusionModelHandler.sdfHandler
    #         constantsDict = self._getConstantsDict()
    #         sdfModels = self._diffusionModelHandler._getSDFmodel_ids()
    #         # we expect rates at multiple fields.  sort by ascending (low->high) the spectrometerFrequency value
    #         residueData.sort_values(by=sv.SF, inplace=True)
    #         # create a 1D array of rates at different fields. e.g.: R1s, R2s, NOEs in ascending field strength  (r1_600, r2_600, hetNoe_600,  r1_800, r2_800, hetNoe_800,  etc...)
    #         ratesExp = residueData[self.rateColumns].values.flatten()
    #         errorsExp = residueData[self.rateErrColumns].values.flatten()
    #         residueCode = residueData[sv.NMRRESIDUECODE].values[0]
    #         # calculate the predicted values at each field and make the same array construct as per the ExpRates.
    #         results = []
    #         usedModels = []
    #         if self._storeMinimiserProgress:
    #             self._progressData[residueCode] = {}
    #         for model_id in sdfModels:
    #             sdModel = sdfHandler.getById(model_id)
    #             neededParams = sdModel.optimisedParams
    #             params = self._defaultMinimiserParams.getNewParamsByNames(neededParams)
    #             # add the initial Tensor information to params
    #             if self._estimatedS2 is not None:
    #                 if sv.S2 in params:
    #                     params[sv.S2].value = self._estimatedS2
    #             for i, Di in enumerate(Dis):
    #                 i += 1
    #                 diParam = self._defaultMinimiserParams.get(f'{sv.Di}_{i}')
    #                 params.add(diParam)
    #                 params[f'{sv.Di}_{i}'].set(value=Di, min=Di/2, max=Di*2, vary=False) #we don't vary the Tensor at this stage.
    #
    #             if self._storeMinimiserProgress:
    #                 progressDict = self._progressData[residueCode]
    #                 progressDict[model_id] = pd.DataFrame(columns=self._defaultMinimiserParams.names)
    #                 minimizer = Minimizer(self._localObjectiveFunction, params, fcn_args=(self, sdModel, self.rateColumns, ratesExp, errorsExp, constantsDict, residueCode), fcn_kws={'cosVector':cosVector},
    #                                       method='differential_evolution', iter_cb=self._storeMinimiserIterationProgress)  #this is a callback for each minimisation step sent by the minimiser
    #             else:
    #                 minimizer = Minimizer(self._localObjectiveFunction, params, fcn_args=(self, sdModel, self.rateColumns, ratesExp, errorsExp, constantsDict, residueCode),  fcn_kws={'cosVector':cosVector},
    #                                       method='differential_evolution', )
    #
    #             # Perform the optimisation
    #             minSettings = MinimiserSettingsPreset.getPreset(self._minimiserAccuracyPreset)
    #             # try:
    #             result = minimizer.minimize(method='differential_evolution', **minSettings)
    #             result.model_id = model_id
    #             usedModels.append(sdModel)
    #             hasConverged = result.success
    #             if hasConverged:  #keep the model for the selection only if it has converged
    #                 results.append(result)
    #             # except Exception as err:
    #             #     getLogger().warn(f'Could not minimise residue {residueCode}. Exit with error: {err}.')
    #
    #         n = len(ratesExp)
    #         try:
    #             minimiserResult = self._modelSelectionObj._getBestModel(residueCode, usedModels, results, n, iterationCount=1)
    #             print('RESULTS: ',minimiserResult.params)
    #             # Dis = np.array([p.value for n, p in minimiserResult.params.items() if n.startswith(sv.Di)])
    #             # tiValues = FullyAnisotropicModel._calculateTiFromDiso(*Dis)
    #             # ciValues = _calculateAnisotropicCoeficients(cosVector, *Dis)
    #             # for i, (ti, ci) in enumerate(zip(tiValues, ciValues)):
    #             #     i += 1
    #             #     minimiserResult.params.add(f'{sv.Ti}_{i}', value=ti)
    #             #     minimiserResult.params.add(f'{sv.Ci}_{i}', value=ci)
    #             _rowRes = self._defaultMinimiserParams.asEmptyDict
    #             _rowRes[sv.NMRRESIDUECODE] = residueCode
    #             _rowRes['model_id'] = minimiserResult.model_id
    #             _rowRes[sv.MINIMISER_OBJ] = minimiserResult
    #             for i, (paramName, param) in enumerate(minimiserResult.params.items()):
    #                 _rowRes[paramName] = param.value
    #                 _rowRes[f'{paramName}{sv._ERR}'] = None
    #             resultRows.append(_rowRes)
    #             getLogger(MF_USR_LOGGER).info(f'Minimisation completed for residueCode: {residueCode}. Model_ID: {minimiserResult.model_id}. {minimiserResult.params.valuesdict()} ')
    #
    #         except Exception as err:
    #             getLogger().warn(f'Could not minimise residue {residueCode}. Exit with error: {err}.')
    #
    #         if self._storeMinimiserProgress:
    #             outputdir = self._outputsHandler._fetchTablesDirPath(self.name)
    #             _progressData = self._progressData[residueCode]
    #             interimDir = aPath(fetchDir(outputdir, 'minimiserProgress'))
    #             outputDir = aPath(fetchDir(interimDir, str(residueCode)))
    #             for modId, df in _progressData.items():
    #                 outputPath = outputDir / f'{residueCode}_Model_{modId}.csv'
    #                 df.to_csv(outputPath)
    #                 getLogger().info(f'Exported Model ID: {modId} minimisation progress to {outputPath}')
    #
    #     _result = pd.DataFrame(resultRows)
    #     self.resultDataFrames[n] = _result


# ~~~~~~~~~ Register the Models ~~~~~~~~~~ #

DiffusionModelHandler.register(IsotropicModel)
DiffusionModelHandler.register(AxialSymmetricModel)
DiffusionModelHandler.register(FullyAnisotropicModel)


