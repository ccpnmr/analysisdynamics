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


    Note to my self:
    Proposed Actions for Non-Converging Residues

	1.	Increase Population Size (popsize) and max_nfev for longer exploration.
	2.	Increase Mutation or Recombination for more exploration.
	3.	Lower tol (e.g., tol = 1e-4) and Increase atol (e.g., atol = 1e-8) for looser convergence conditions.
	4.	Boundary Penalization: Implement penalties for solutions near boundaries.
	5.	Use Multi-Start Optimization: Restart optimization with different seeds or initial conditions.
	6.	Hybrid Approach: Use DE to explore broadly and switch to a local optimization for fine-tuning.
	7.	Increase Iterations (maxiter or max_nfev) to give the algorithm more time to explore.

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
import sys
import time
import pandas as pd
from lmfit import Parameters, Minimizer
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
from ccpn.util.Common import modifyByFraction
from ccpn.framework.lib.experimentAnalysis.fittingModels.UncertaintyEstimationABC import MonteCarloSimulation
from ccpn.framework.lib.experimentAnalysis.calculationModels.relaxation.spectralDensityLib import estimateOverallCorrelationTimeFromR1R2, estimateAverageS2, _filterLowNoeFromR1R2, _filterByRateRelativeDeviation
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

    @classmethod
    def _availableDiffusionModelNames(cls):
        """ Given the selected diffusionModel, instruct the StructureHandler to load or not the file."""
        return [m.name for k, m in cls.models.items()]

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

    def _getUniqueChainCode(self):
        return self.inputsHandler._getUniqueChainCode()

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
            self.activeModel.startComputation()
            self.activeModel.writeResults()
            if self.settingsHandler.generatePlots:
                self.parent.producePlots()
        else:
            # Run all diffusion models
            for model_id, model in self.models.items():
                self.activeModel = model(self)
                self.activeModel.startComputation()
                self._runModels.append(self.activeModel)
                self.activeModel.writeResults()
                if self.settingsHandler.generatePlots:
                    self.parent.producePlots()

        sys.stdout.write(f'Model Analysis completed.\n')

class NestedDefaultDict(dict):
    def __init__(self, depth, currentLevel=1):
        super().__init__()
        self.depth = depth
        self.currentLevel = currentLevel

    def __getitem__(self, key):
        # Initialize nested structures based on depth
        if key not in self:
            if self.currentLevel < self.depth:
                self[key] = NestedDefaultDict(self.depth, self.currentLevel + 1)
            else:
                self[key] = []
        return super().__getitem__(key)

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

        ## Get the required values from Settings (User's Json file)
        self.rateColumns = self._settingsHandler.computingRates
        self.rateErrColumns = self._settingsHandler.computingRateErrors
        self._errIter = self._settingsHandler.errorCalculationIterations
        self._optimiseAllModels = self._settingsHandler.optimiseAllModels
        self._estimateTc_applyLowNoeFilter = self._settingsHandler.estimateTc_applyLowNoeFilter
        self._estimateTc_NoeThreshold = self._settingsHandler.estimateTc_NoeThreshold
        self._estimateTc_excludedIndicesByNoeThresh = {} # key: spectrometerFreq, values: 1d Array indices
        self._estimateTc_applyRateRelativeDeviationFilter = self._settingsHandler.estimateTc_applyRateRelativeDeviationFilter
        self._estimateTc_rateRelativeDeviationStdThreshold = self._settingsHandler.estimateTc_rateRelativeDeviationStdThreshold
        self._estimateTc_excludedIndicesByRRDThresh = {} # RRD => RateRelativeDeviation # key: spectrometerFreq, values: 1d Array indices
        self._minimiserAccuracyPreset = self._settingsHandler.minimisationAccuracy
        self._modelSelectionMethod = self._settingsHandler.modelSelectionMethod
        self._storeMinimisationProgress = self._settingsHandler.storeModelSelectionMinimisationProgress # store each evaluation result in a separate file. (use only for testing)
        self._defaultMinimiserParams = _DefaultParameters(self._settingsHandler, self.TiCount , self.DiCount)
        self._initialDi = np.full(self.DiCount, np.nan) # array of nans
        self._minimiserSettings = MinimiserSettingsPreset.getPreset(self._minimiserAccuracyPreset, self._settingsHandler)
        self._tcFractionVariabilityFromEstimate = self._settingsHandler.tcFractionVariabilityFromEstimate
        self._teDropFoldFromTc = self._settingsHandler.teDropFoldFromTc
        self._minTeDropFoldFromTc = self._settingsHandler.minTeDropFoldFromTc
        self._maxTeDropFoldFromTc = self._settingsHandler.maxTeDropFoldFromTc

        ## On-the-fly storage
        # Set up nested structure: residueCode -> group -> model_id -> list of iteration data
        self._progress_data_model_selection = self._outputsHandler._progress_data_model_selection
        self._progress_data_final_optimisation = self._outputsHandler._progress_data_final_optimisation
        self._currentProgressGroup =  self._progress_data_model_selection
        self._progressData = NestedDefaultDict(3)

        self._modelSelectionObj = _ModelSelection(methodName=self._modelSelectionMethod, evaluationDataFrame=None, storeEvaluations=True)
        self.resultDataFrames = {}
        self._finalDataFrame = None

        if self.molecularStructureNeeded:
            self._NH_anglesDict = self._structureHandler._getNHThetaBySequenceCodeDict()
            self. _NH_cosineAnglesDict =  self._structureHandler.get_NH_cosineAnglesByResidueDict()

    def startComputation(self):
        """
            Executes the main computation process of the Model Analysis Minimisation.
            The computation consists of three main steps:
            1. **Initial Estimation**:
                - Performs an analytical estimation for correlation times (Ti), diffusion coefficients (Di),
                  and the order parameter (S²) for each residue using initial estimates.
            2. **Model Selection**:
                - During this step, the Di parameters remain fixed, and the best diffusion model for each residue is selected based on local minimization.
            3. **Final Optimisation**:
                - Uses the results from the model selection step to further optimize individual residues, allowing Di to vary.

        """
        getModelAnalysisLogger().info('--- Minimisation started ---')
        startTime = time.time()
        dataGroupedByResidue = self._diffusionModelHandler.getRatesData().groupby(sv.NMRRESIDUECODE)
        self._initialEstimates(stepCount=1)                                                                   # Step 1) Initial analytical estimation for Ti, Di, S^2
        df = self._localModelSelection(dataGroupedByResidue, stepCount=2)           # Step 2) Model selection. Local Minimisation for each residue data at Di fixed
        self._finalOptimisation(df, stepCount=3)                                                           # Step 3) Final Optimisation for individual residues with Di variable
        elapsedTime = formatElapsedTime(startTime, time.time())
        getModelAnalysisLogger().info(f'--- Minimisation completed in {elapsedTime} ---')

    # ~~~~~~ Base Calculation Routines (Subclassed) ~~~~~~~ #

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
        :param Ti: 1D array. Tau_is. Different length  based on the diffusional model. (1-3-5 for Isotropic, Axially-Symmetric, Anisotropic)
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
        Diso = 1 / (6 * Tc)
        return Diso

    # ~~~~~~ Initial Estimates ~~~~~~~ #

    def _getInitialDiEstimatesFromTc(self, Tc):
        """Subclassed in the various model.  """
        return np.array([self._getDisoFromTc(Tc)])

    def _getInitialTc(self):
        """Get the initial TauC, overall correlation time, from the rates, filtering-out outliers based on the user selected options.
            Exclusion filter available:
                - residues showing NOE values below threshold (which are indicative of fast internal mobility)
                - residues where their rates Relative Deviation is above threshold (which are indicative of significant R_ex contributions to R_2eff)

         """
        ratesDataBySF = self._diffusionModelHandler.getRatesDataBySF()
        taucFields = []
        for sf, df in ratesDataBySF.items():
            r1 = df[sv.R1].values
            r2 = df[sv.R2].values
            noe = df[sv.HETNOE].values #Note. Add a check that the NOE are actually in the data! Could be not present/missing
            fR1, fR2 = r1, r2
            if self._estimateTc_applyLowNoeFilter:
                fR1, fR2, excludedNoeInd = _filterLowNoeFromR1R2(r1, r2, noe, noeExclusionLimit=self._estimateTc_NoeThreshold)
                self._estimateTc_excludedIndicesByNoeThresh[sf] = excludedNoeInd
            if self._estimateTc_applyRateRelativeDeviationFilter:
                _, _, excludedByRRDInd = _filterByRateRelativeDeviation(r1, r2, stdevThreshold=self._estimateTc_rateRelativeDeviationStdThreshold, method='median', )  # we do the first time to get the excluded indices.
                self._estimateTc_excludedIndicesByRRDThresh[sf] = excludedByRRDInd
                fR1, fR2, _ = _filterByRateRelativeDeviation(fR1, fR2, stdevThreshold=self._estimateTc_rateRelativeDeviationStdThreshold, method='median')  # we do the second time to exclude previous filtered out values (if the NOE filter was applied).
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
            s2 = estimateAverageS2(r1, r2, noe=noe, noeExclusionLimit=self._estimateTc_NoeThreshold, method='median', proportiontocut=.1)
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
        These are user customisable from Settings.
        Returns: np.array: Te, minTe, and maxTe in nanoseconds, constrained between the minimum threshold and Tc.
            For Example a Tc of 4ns:  Tc=4, teDropFoldFromTc=20, minTeDropFoldFromTc=1000, maxTeDropFoldFromTc=2
            will give a Te estimate of 0.2 ns and the boundary between  0.004 ns and 2 ns
                Te = 0.2 (ns) or 200 ps,  minTe = 0.004, maxTe = 2
        """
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

    def _getExcludedResiduesFromInitialTauCEstimate(self):
        ratesDataBySF = self._diffusionModelHandler.getRatesDataBySF()
        excludedByField = {}
        for sf, df in ratesDataBySF.items():
            resCode = df[sv.NMRRESIDUECODE].values
            noeInd = self._estimateTc_excludedIndicesByNoeThresh.get(sf)
            rrdInd = self._estimateTc_excludedIndicesByRRDThresh.get(sf)
            exclNoeResCodes  = resCode[noeInd]
            exclRRDResCodes  = resCode[rrdInd]
            excludedByField[sf] = [exclNoeResCodes, exclRRDResCodes]


        return excludedByField

    # ~~~~~~ Theoretical Rates ~~~~~~~ #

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
            omegas = [0.0, _.omegaH, _.omegaH - _.omegaN, _.omegaH + _.omegaN, _.omegaN]  # Order is important !!! It mirrors the args signature in the RatesHandler methods.
            jws = [sdModel.calculate(**{**paramDict, sv.W: w}) for w in omegas]  # update the omega in the ParamDict and calculate the j(w)s:  j0, jH, jHmN, jHpN, jN at field
            for rateDef in neededRates:  # loop over the required rate definition, e.g.: R1, R2 etc and compute the predicted rates value given the various j(w)
                if rateDef == sv.R2 and sdModel.plusRex:  # update Rex kwarg if R2 calculation.
                    rex = paramDict.get(sv.REX, 0)
                    _rateArgs = (rateDef, _.dFactor, _.cFactor, *jws, rex)
                else:
                    _rateArgs = (rateDef, _.dFactor, _.cFactor, *jws)
                predictedRates.append(RatesHandler.calculate(*_rateArgs))  # signature: *(rateName, d2, c2, j0, jH, jHmN, jHpN, jN, ^rex^) ^rex->R2-only^
        return np.array(predictedRates)

    # ~~~~~~ Main Processing  Routines ~~~~~~~ #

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
        Dis_local = _DefaultParameters._getDiValuesFromParams(params)
        Dis_global = diffusionModel._initialDi
        ## get Ti and Ci to params to calculate the theoretical rates and scores based on the Diffusion Model
        paramDict[sv.Ci] = diffusionModel._getCiValues(Dis_global, residueCode)
        paramDict[sv.Ti] = diffusionModel._getTiFromDi(Dis_local)
        predictions = diffusionModel._calculateRatesFromParams(paramDict, sdModel, neededRates, constantsDict)
        areSameShape = all(arr.shape == predictions.shape for arr in [expRates, expErrors])
        if not areSameShape:
            return np.nan
        score = calculateChiSquared(expRates, predictions, expErrors)
        return score

    def _initialEstimates(self, stepCount=1):
        self._initialTc = self._getInitialTc()
        self._estimatedS2 = self._getInitialS2()
        self._estimateTeValues = self._getInitialTe(self._initialTc, self._teDropFoldFromTc, self._minTeDropFoldFromTc, self._maxTeDropFoldFromTc)
        self._initialDi = self._getInitialDiEstimatesFromTc(self._initialTc)
        self._logInitialEstimates()
        self._saveToFrameInitialEstimates(stepCount=stepCount)

    def _localModelSelection(self, dataGroupedByResidue, stepCount):
        resultRows = []
        getModelAnalysisLogger().info(f'Starting model Selection with initial Tc (s): {self._initialTc} ...')
        for residueCode, residueData in dataGroupedByResidue:
            minimiserResult = self._minimiseResidue(residueData, DiValues=self._initialDi, varyTensorParams=False, iterationCount=stepCount)
            _rowRes = self._initialiseOutputDataStructure(residueCode, addMinimiserObj=True, addRates=True)
            if minimiserResult is not None:
                _rowRes[sv.MODEL_ID] = minimiserResult.model_id
                _rowRes[sv.MODEL_SCORE] = minimiserResult._modelSelectionScore
                _rowRes[sv.MINIMISER_OBJ] = minimiserResult
                for i, (paramName, param) in enumerate(minimiserResult.params.items()):
                    _rowRes[paramName] = param.value
                    _rowRes[f'{paramName}{sv._ERR}'] = np.nan
                Dis = _DefaultParameters._getDiValuesFromParams(minimiserResult.params)  # Dis should be the same as DiValues they were fixed in the first minimisation step.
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
            if self._storeMinimisationProgress:
                self._writeMinimisationProgressData(residueCode=residueCode, removeDataAfterExport=True)

        globalDataFrame = pd.DataFrame(resultRows)
        tcMedian, tcErrMedian = self._getFinalTc(globalDataFrame)
        globalDataFrame[sv.TC] = tcMedian
        globalDataFrame[sv.TC_ERR] = tcErrMedian
        dataFrameName = f'Step_{stepCount}_Model_Selection'
        self.resultDataFrames[dataFrameName] = globalDataFrame

        return globalDataFrame

    def _finalOptimisation(self, globalDataFrame, stepCount):
        self._currentProgressGroup = self._progress_data_final_optimisation
        finalResultRows = defaultdict(list)
        finalResultRowsByBestModel = []
        getModelAnalysisLogger().info(f'Starting final optimisation. Tc variable (s): {self._initialTc} ...')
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
                        params[sv.S2].value = self._estimatedS2  #starting point only
                for i in range(self.DiCount):
                    i += 1
                    diParam = self._defaultMinimiserParams.get(f'{sv.Di}_{i}')
                    params.add(diParam)

                if sv.TE in params:
                    initialTe, minTe, maxTe = self._estimateTeValues
                    params[sv.TE].set(value=initialTe, vary=True, min=minTe, max=maxTe)

                for i, DiValue in enumerate(self._initialDi):
                    minDi = modifyByFraction(DiValue, -self._tcFractionVariabilityFromEstimate)
                    maxDi = modifyByFraction(DiValue, self._tcFractionVariabilityFromEstimate)
                    params[f'{sv.Di}_{i + 1}'].set(value=DiValue, vary=True, min=minDi, max=maxDi)

                for i in range(self.DiCount):
                    params[f'{sv.Di}_{i + 1}'].set(value=self._initialDi[i], vary=True)

                ratesExp = row['rates']
                errorsExp = row[f'rates{sv._ERR}']
                constantsDict = self._getConstantsDict()
                minimiserKwargs = {
                                    'fcn_args': (self, sdModel, self.rateColumns, ratesExp, errorsExp, constantsDict, residueCode),
                                   'iter_cb':self._storeMinimiserIterationProgress
                                   }
                mc = MonteCarloSimulation(Minimizer, params, self._localObjectiveFunction, minimiserMethod=sv.DIFFERENTIAL_EVOLUTION, nSamples=self._errIter, **minimiserKwargs)
                mc.minimiseOptions = self._minimiserSettings
                mcParams = mc.estimateUncertainties(prefixMessage=f'Computing ResidueCode {residueCode}. Model Id {sdModel.model_id}. ')
                _mcRowRes[sv.MODEL_ID] = sdModel.model_id

                _mcRowRes[sv.NMRRESIDUECODE] = residueCode
                # When the minimiser fails to converge and a parameter’s result hits its boundary (min or max), it often indicates that the minimisation process couldn’t find an optimal solution for that parameter.
                failed = any(
                        param.value == param.min or
                        param.value == param.max or
                        param.value is None or
                        np.isnan(param.value) for param in mcParams.values()
                        )
                _mcRowRes[sv.FAILED] = failed  # Add a flag column to indicate if the fit had issues. We could add another step to go back to these '"failed" residues and re-minimise

                for i, (paramName, param) in enumerate(mcParams.items()):
                    _mcRowRes[paramName] = param.value
                    _mcRowRes[f'{paramName}{sv._ERR}'] = param.stderr if not failed else np.nan

                Dis = _DefaultParameters._getDiValuesFromParams(mcParams)
                DiErrs = _DefaultParameters._getDiErrValuesFromParams(mcParams)
                tiValues = self._getTiFromDi(Dis)
                tiErrs = self._getTiFromDi(DiErrs)
                ciValues = self._getCiValues(Dis, residueCode)
                paramDict = params.valuesdict()
                paramDict[sv.Ci] = ciValues
                paramDict[sv.Ti] = tiValues
                predictions = self._calculateRatesFromParams(paramDict, sdModel, neededRates=self.rateColumns, constantsDict=constantsDict)
                x2 = self._getChiSquared(ratesExp, predictions, errorsExp)
                _mcRowRes[sv.CHISQR] = x2
                for i, value in enumerate(tiValues):
                    _mcRowRes[f'{sv.Ti}_{i + 1}'] = tiValues[i]
                    _mcRowRes[f'{sv.Ti}_{i + 1}{sv._ERR}'] = tiErrs[i]
                    _mcRowRes[f'{sv.Ci}_{i + 1}'] = ciValues[i]
                finalResultRows[sdModel.model_id].append(_mcRowRes)
                if sdModel == bestModel:
                    finalResultRowsByBestModel.append(_mcRowRes)
                getModelAnalysisLogger(MA_USR_LOGGER).info(f'Optimisation completed for residueCode: {residueCode}. Model_ID: {sdModel.model_id}. {mcParams.valuesdict()}.')

            if self._storeMinimisationProgress:
                self._writeMinimisationProgressData(residueCode=residueCode, removeDataAfterExport=True)

        if self._optimiseAllModels:  # create the dataFrame only if necessary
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

    # ~~~~~~ Processing Sub Routines ~~~~~~~ #

    def _minimiseResidue(self, residueData, DiValues, varyTensorParams=True, iterationCount=1, sdfModels=None):
        sdfHandler = self._diffusionModelHandler.sdfHandler
        constantsDict = self._getConstantsDict()
        sdfModels = sdfModels or self._diffusionModelHandler._getSDFmodel_ids()
        residueData.sort_values(by=sv.SF, inplace=True)
        ratesExp, errorsExp = self._getRatesAndErrors(residueData)
        residueCode = residueData[sv.NMRRESIDUECODE].values[0]
        results, usedModels = [], []
        for model_id in sdfModels:
            result, sdModel = self._runMinimisationForModel(model_id, sdfHandler, DiValues, varyTensorParams, ratesExp, errorsExp, constantsDict, residueCode)
            if result:
                results.append(result)
            usedModels.append(sdModel)
        return self._processMinimisationResults(residueCode, usedModels, results, len(ratesExp), iterationCount)

    def _runMinimisationForModel(self, model_id, sdfHandler, DiValues, varyTensorParams, ratesExp, errorsExp, constantsDict, residueCode):
        sdModel = sdfHandler.getById(model_id)
        params = self._setupMinimiserParams(sdModel.optimisedParams, DiValues, varyTensorParams)
        getModelAnalysisLogger(MA_INTERNAL_LOGGER).info(f'Computing Model id {model_id} with params: {params}')
        try:
            minimizer = self._createLocalMinimiser(params, sdModel, ratesExp, errorsExp, constantsDict, residueCode, model_id)
            result = minimizer.minimize(method=sv.DIFFERENTIAL_EVOLUTION, **self._minimiserSettings,  nan_policy='propagate')
            result.model_id = model_id
            return (result if result.success else None, sdModel)
        except Exception as error:
            getModelAnalysisLogger(MA_INTERNAL_LOGGER).warn(f'Minimisation Failed for residueCode: {residueCode}. Model id: {model_id}. Exit with error {error}')
            return None, None

    def _createLocalMinimiser(self, params, sdModel, ratesExp, errorsExp, constantsDict, residueCode, model_id):
        minimiserArgs = (self, sdModel, self.rateColumns, ratesExp, errorsExp, constantsDict, residueCode)
        if self._storeMinimisationProgress:
            return Minimizer(self._localObjectiveFunction, params, fcn_args=minimiserArgs, method=sv.DIFFERENTIAL_EVOLUTION, iter_cb=self._storeMinimiserIterationProgress, nan_policy='propagate')
        return Minimizer(self._localObjectiveFunction, params, fcn_args=minimiserArgs, method=sv.DIFFERENTIAL_EVOLUTION,  nan_policy='propagate')

    def _processMinimisationResults(self, residueCode, usedModels, results, n, iterationCount):
        bestResult = self._modelSelectionObj._getBestModel(residueCode, usedModels, results, n, iterationCount)
        if bestResult:
            getModelAnalysisLogger(MA_USR_LOGGER).info(f'Minimisation completed for residueCode: {residueCode}. Model_ID: {bestResult.model_id}. {bestResult.params.valuesdict()}. _modelSelectionScore: {bestResult._modelSelectionScore}')
            return bestResult
        getModelAnalysisLogger(MA_USR_LOGGER).info(f'Minimisation failed for residueCode: {residueCode}.')
        return None

    # ~~~~~~ Frame  Routines ~~~~~~~ #

    def _getRatesAndErrors(self, residueData):
        ratesExp = residueData[self.rateColumns].values.flatten()
        errorsExp = residueData[self.rateErrColumns].values.flatten()
        return ratesExp, errorsExp

    def _initialiseOutputDataStructure(self, residueCode, addMinimiserObj=False, addRates=False ):
        rowDict = dict()
        rowDict[sv.NMRRESIDUECODE] = residueCode
        rowDict[sv.MODEL_ID] = None
        rowDict[sv.MODEL_SCORE] = np.nan
        rowDict[sv.MODEL_SELECTION_METHOD] = self._modelSelectionMethod
        rowDict[sv.FAILED] = np.nan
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

    def _saveToFrameInitialEstimates(self, stepCount=1):
        dataFrameName = f'Step_{stepCount}_InitialEstimates'
        initialEstimatesDf = pd.DataFrame()
        initialEstimatesDf.loc[0, sv.TC] = self._initialTc
        initialEstimatesDf.loc[0, sv.S2] = self._estimatedS2
        initialEstimatesDf.loc[0, sv.TE] = self._estimateTeValues[0]
        for i, di in enumerate(self._initialDi):
            initialEstimatesDf.loc[0, f'{sv.Di}_{i}'] = self._initialDi[i]
        self.resultDataFrames[dataFrameName] = initialEstimatesDf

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

    def _writeMinimisationProgressData(self, residueCode=None, removeDataAfterExport=True):
        """Write all data if residueCode is None """
        outputdir = self._outputsHandler._fetchTablesDirPath(self.name)
        interimDir = aPath(fetchDir(outputdir, self._currentProgressGroup))

        residueCodes = list(self._progressData.keys())
        if residueCode is not None and residueCode in residueCodes:
            residueCodes = [residueCode]

        for residueCode in residueCodes:
            _progressData = self._progressData.get(residueCode)
            outputDir = aPath(fetchDir(interimDir, str(residueCode)))
            if not self._currentProgressGroup in _progressData:
                continue
            for modId, dataList in _progressData[self._currentProgressGroup].items():
                outputPath = outputDir / f'{residueCode}_Model_{modId}.csv'
                dataFrame = pd.DataFrame(dataList)
                dataFrame = self._reorderColumns(dataFrame)
                dataFrame.to_csv(outputPath)
                del dataFrame # no need to keep in memory (can be 1000s!)
            if removeDataAfterExport:
                self._progressData.pop(residueCode, None)

    def writeResults(self):
        """ Save the various frames."""
        outputdir = self._outputsHandler._fetchTablesDirPath(self.name)
        for dataFrameName, dataFrame in self.resultDataFrames.items():
            dataFrame = self._reorderColumns(dataFrame)
            outputPath = f'{outputdir}/{dataFrameName}.csv'
            dataFrame.to_csv(outputPath)
            getModelAnalysisLogger().info(f'Exported result: {dataFrameName} to {outputPath}')

    def _storeMinimiserIterationProgress(self, params, iteration, score, diffusionModel, sdModel, neededRates, expRates, expErrors, constantsDict, residueCode, *args, **kwargs):
        try:
            # Assuming `model_id` is part of `sdModel`:
            model_id = sdModel.model_id
            # Collect iteration data (like before)
            paramDict = params.valuesdict()
            Dis = _DefaultParameters._getDiValuesFromParams(params)
            paramDict[sv.Ci] = diffusionModel._getCiValues(Dis, residueCode)
            paramDict[sv.Ti] = diffusionModel._getTiFromDi(Dis)
            predictions = diffusionModel._calculateRatesFromParams(paramDict, sdModel, neededRates=neededRates, constantsDict=constantsDict)

            x2 = self._getChiSquared(expRates, predictions, expErrors)
            # Define the iteration data dictionary
            iteration_data = {
                                    'iter'                    : iteration,
                                    sv.CHISQR                 : x2,
                                    self._modelSelectionMethod: score,
                                    sv.MODEL_ID               : model_id
                                    }

            for funcName, func in self._modelSelectionObj._funcDict.items():
                try:
                    score = func(model_id, len(expRates), x2)
                except Exception as err:
                    score = np.nan
                iteration_data[funcName] = score

            # Populate parameters, rates, errors, etc., similar to before
            for paramName, param in params.items():
                iteration_data[paramName] = param.value
            for i, field in enumerate(constantsDict):
                for j, rate in enumerate(neededRates):
                    ix = i * len(neededRates) + j
                    iteration_data[f'{rate}_{field}'] = expRates[ix]
                    iteration_data[f'{rate}{sv._ERR}_{field}'] = expErrors[ix]
                    iteration_data[f'{rate}_{field}_p'] = predictions[ix]

            # Append iteration data to the relevant list within the nested structure
            self._progressData[residueCode][self._currentProgressGroup][model_id].append(iteration_data)

        except Exception as e:
            getModelAnalysisLogger().warn(f'Cannot store progress. {e}')

    # ~~~~~~ Helper  Routines ~~~~~~~ #

    @staticmethod
    def _getChiSquared(expRates, predictions, expErrors):
        """ Calculate the X2 and handle misshapes"""
        areSameShape = all(arr.shape == predictions.shape for arr in [expRates, expErrors])
        if not areSameShape:
            return np.nan
        x2 = calculateChiSquared(expRates, predictions, expErrors)
        return x2

    def _getConstantsDict(self):
        """
        Get the various constants field dependent based on the Rates dataFrame
        :return: {field:{'dFactor': float,  'cFactor': float,  'omegaH': float, ...  }}
        """
        ratesData = self._diffusionModelHandler.getRatesData()
        frequencies = ratesData[sv.SF].unique()
        SDMdict = {}
        for sf in frequencies:
            SDM = SDMConstants(sf, rNH=self._settingsHandler.rNH, N15_CSA=self._settingsHandler.N15_CSA )
            SDMdict[sf] = SDM
        return SDMdict

    def _getFinalTc(self, df):
        """Given the Ti and Ti_Errs do the mean per residue, and the median of all residues to get the global Tc.
             Note. Vectorising this was problematic for nan/Nones"""
        tcMedian = np.nan
        tcErrMedian = np.nan
        tiColumns = [f'{sv.Ti}_{i + 1}' for i in range(self.TiCount)]
        tiErrColumns = [f'{sv.Ti}_{i + 1}{sv._ERR}' for i in range(self.TiCount)]
        allTiPresent = set(tiColumns).issubset(df.columns)
        if not allTiPresent:
            getModelAnalysisLogger().warn('Cannot compute the final Tc. No individual contributions found.')
            return np.nan, np.nan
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
        return tcMedian, tcErrMedian

    # ~~~~ Parameters Setup ~~~~~~~ #

    def _setupMinimiserParams(self, neededParams, DiValues, varyTensorParams):
        params = self._defaultMinimiserParams.getNewParamsByNames(neededParams)
        if self._estimatedS2 and sv.S2 in params:
            params[sv.S2].value = self._estimatedS2
        self._addDiParams(params, DiValues, varyTensorParams)
        self._addTeParam(params)
        return params

    def _addDiParams(self, params, DiValues, varyTensorParams):
        for i, DiValue in enumerate(DiValues):
            params.add(self._defaultMinimiserParams.get(f'{sv.Di}_{i + 1}'))
            params[f'{sv.Di}_{i + 1}'].set(value=DiValue, vary=varyTensorParams)

    def _addTeParam(self, params):
        if sv.TE in params:
            params[sv.TE].set(value=self._estimateTeValues[0], vary=True, min=self._estimateTeValues[1], max=self._estimateTeValues[2])

    # ~~~~~~~ Logging ~~~~~~ #


    def _logInitialEstimates(self):
        _teFactor = 1e12 # convert to ps
        _tcFactor = 1e9 # convert to ns
        _initialTcScaled = self._initialTc*_tcFactor
        _estimateTeValuesScaled = self._estimateTeValues*_teFactor
        getModelAnalysisLogger().info(f'Estimating the starting values for the minimisation...')
        self._logExclusionFromInitialEstimates()
        getModelAnalysisLogger().info(f'Estimate Tc (ns): {_initialTcScaled }')
        getModelAnalysisLogger().info(f'Estimate Di: {self._initialDi}')
        getModelAnalysisLogger().info(f'Estimate Global S2: {self._estimatedS2}')
        getModelAnalysisLogger().info(f'Estimate Global Te (ps): {_estimateTeValuesScaled[0]}; Constraints:  {_estimateTeValuesScaled[1]},  {_estimateTeValuesScaled[2]} ')
        getModelAnalysisLogger().info('--- Minimisation started ---')

    def _logExclusionFromInitialEstimates(self):

        # log excluded residues from calculation
        if any([self._estimateTc_applyLowNoeFilter, self._estimateTc_applyRateRelativeDeviationFilter]):
            msg = f'''Excluded residues from initial estimations: \n'''
            for sf, exclResidues in self._getExcludedResiduesFromInitialTauCEstimate().items():
                msg += f''' ~Dataset {sf} MHz~\n'''
                noeExcl, rrdExcl = exclResidues
                if self._estimateTc_applyLowNoeFilter:
                    if len(noeExcl)>0:
                        noeExcl = np.sort(noeExcl)
                        values = np.array2string(noeExcl, separator=', ')
                        msg += f''' - NOE rates below the threshold ({self._estimateTc_NoeThreshold}): {values}.\n'''
                if self._estimateTc_applyRateRelativeDeviationFilter:
                    rrdExcl = np.sort(rrdExcl)
                    values = np.array2string(rrdExcl, separator=', ')
                    msg += f''' - Rate Relative Difference above threshold ({self._estimateTc_rateRelativeDeviationStdThreshold} stderr): {values}\n'''
            getModelAnalysisLogger().info(msg)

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
        theta = self._NH_anglesDict.get(residueCode)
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

# ~~~~~~~~~ Register the Models ~~~~~~~~~~ #

DiffusionModelHandler.register(IsotropicModel)
DiffusionModelHandler.register(AxialSymmetricModel)
DiffusionModelHandler.register(FullyAnisotropicModel)


