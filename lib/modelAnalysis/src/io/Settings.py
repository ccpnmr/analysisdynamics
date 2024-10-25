"""
I/O module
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
from ccpn.util.traits.CcpNmrJson import Constants, update, CcpNmrJson
from ccpn.util.traits.CcpNmrTraits import Unicode, Dict, List, Bool, Int, Float
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
from collections import defaultdict
import pandas as pd


class SettingsHandler(CcpNmrJson):
    """
    Input handler for the modelAnalysis plugin
    """

    # _internal
    _JSON_FILE = None
    classVersion = 3.1
    saveAllTraitsToJson = True
    ## ~~ General and Model Selection ~~
    modelSelectionMethod = Unicode(allow_none=False, default_value='bic').tag(category='General', info='The name of the (Spectral Density Functions) model selection method. Allowed: aic, aicc, bic, bicc')
    optimiseAllModels = Bool(allow_none=False, default_value=False).tag(category='General', info='Set to True to optimise all spectral density models or just the best model.')
    spectralDensityFuncModels = List(allow_none=False, default_value=[1, 2, 3, 4]).tag(category='General', info='The Spectral density function models to be evaluated. See docs.')
    useExtendedSpectralDensityFuncModels = Bool(allow_none=False, default_value=False).tag(category='General', info='Include the Extended Spectral density function models. See docs.')
    diffusionModel = Unicode(allow_none=False, default_value=sv.ISOTROPIC).tag(category='General', info=f'''The name of the diffusion Model to be evaluated.  Allowed: {sv.ISOTROPIC}, {sv.AXIALLY_SYMMETRIC}, {sv.ANISOTROPIC}, {sv.ALL_MODELS}''')
    computingRates = List(allow_none=False, default_value=[sv.R1, sv.R2, sv.HETNOE]).tag(category='General', info='The default rates to use in the calculations.')
    computingRateErrors = List(allow_none=False, default_value=[sv.R1_ERR, sv.R2_ERR, sv.HETNOE_ERR]).tag(category='General', info='The default rates to use in the calculations.')
    storeModelSelectionMinimisationProgress = Bool(allow_none=False, default_value=False).tag(category='General', info='Set to True to store every single minimisation iteration step during the model selection phase. Note: very slow.')
    estimateTc_NoeThreshold = Float(allow_none=False, default_value=0.65, min=None, max=None).tag(category='General', info='A cut-off value for filtering out residues with NOE less than the defined threshold when performing the initial Tc estimation')
    estimateTc_rateRelativeDeviationStdThreshold = Float(allow_none=False, default_value=1.5, min=None, max=None).tag(category='General', info='A cut-off value for filtering out residues where the R1-R2 filter is greater than x std deviation.')
    estimateTc_applyLowNoeFilter = Bool(allow_none=False, default_value=True).tag(category='General', info='Set to True to apply the Noe filter. Residues with Noe values lower than threshold will be excluded from the initial Tc estimation')
    estimateTc_applyRateRelativeDeviationFilter = Bool(allow_none=False, default_value=True).tag(category='General', info='Set to True to apply the relative deviation comparison between rates values. Residues where the difference exceeds a certain threshold (1.5 std as default),  will be excluded from the initial Tc estimation')

    ## ~~ Minimiser ~~
    minimisationAlgorithm = Unicode(allow_none=False, default_value=sv.DIFFERENTIAL_EVOLUTION).tag(category='Minimiser Settings', info='The name of the minimisation Algorithm. Allowed: Differential_evolution')
    minimisationAccuracy = Unicode(allow_none=False, default_value='high').tag(category='Minimiser Settings', info='The level of minimisation accuracy to reach the convergence. Allowed: low, medium, high')

    ## -- Below, advanced Custom minimiser settings. Only used if minimisationAccuracy is set to custom, otherwise they are taken from the MinimiserSettingsPreset definitions. Which will overwrite these.
    ## Variable names are hardcoded: prefix minimiser_ + variable;  variable must be EXACTLY as the Scipy Solver. See MinimiserSettingsPreset for full documentation --
    minimiser_tol = Float(allow_none=False, default_value=1e-6, min=None, max=None).tag(category='Minimiser Settings', info='See MinimiserSettingsPreset')
    minimiser_atol = Float(allow_none=False, default_value=1e-6, min=None, max=None).tag(category='Minimiser Settings', info='See MinimiserSettingsPreset')
    minimiser_max_nfev = Int(allow_none=False, default_value=10000, min=None, max=None).tag(category='Minimiser Settings', info='See MinimiserSettingsPreset')
    minimiser_popsize = Int(allow_none=False, default_value=100, min=None, max=None).tag(category='Minimiser Settings', info='See MinimiserSettingsPreset')
    minimiser_workers = Int(allow_none=False, default_value=1, min=None, max=None).tag(category='Minimiser Settings', info='See MinimiserSettingsPreset')
    minimiser_seed = Int(allow_none=True, default_value=42, min=None, max=None).tag(category='Minimiser Settings', info='See MinimiserSettingsPreset')
    minimiser_strategy = Unicode(allow_none=False, default_value='best1bin').tag(category='Minimiser Settings', info='See MinimiserSettingsPreset')
    minimiser_recombination = Float(allow_none=False, default_value=0.7, min=None, max=None).tag(category='Minimiser Settings', info='See MinimiserSettingsPreset')
    minimiser_init = Unicode(allow_none=False, default_value='latinhypercube').tag(category='Minimiser Settings', info='See MinimiserSettingsPreset')
    minimiser_updating = Unicode(allow_none=False, default_value='immediate').tag(category='Minimiser Settings', info='See MinimiserSettingsPreset')

    ## ~~ Minimisation Parameters: Initial values and constraints  ~~
    S2 = Float(allow_none=False, default_value=0.85, min=0.5, max=0.999).tag(category='Minimisation', info='Set the lower and upper limits for the Order Parameter S^2 during the minimisation. Min-max should be set depending on the system. See docs')
    S2s = Float(allow_none=False, default_value=0.85, min=0.5, max=0.999).tag(category='Minimisation', info='Set the lower and upper limits for the S^2 slow during the minimisation')
    S2f = Float(allow_none=False, default_value=0.85, min=0.5, max=0.999).tag(category='Minimisation', info='Set the lower and upper limits for the S^2 fast during the minimisation')
    ## -- Te is back-calculated from Tc so that is never larger than Tc --
    teDropFoldFromTc = Int(allow_none=False, default_value=30).tag(category='Minimisation', info='Fraction drop from Tc to estimate the initial Te. E.g.: a Tc of 4ns with a teDropFoldFromTc set to 20 will give a Te estimate of 0.2 ns (200ps)')
    minTeDropFoldFromTc = Int(allow_none=False, default_value=1000).tag(category='Minimisation', info='The dropping fold factor from Tc to set the Te lower bound. E.g.: a Tc of 4ns with a  minTeDropFoldFromTc=1000 will give a lower boundary of 0.004ns (4ps)')
    maxTeDropFoldFromTc = Int(allow_none=False, default_value=20).tag(category='Minimisation', info='The dropping fold factor from Tc to set the Te upper bound. E.g.: a Tc of 4ns with a  maxTeDropFoldFromTc=2 will give a upper boundary of 2 ns')
    REX = Float(allow_none=False, default_value=0.0, min=0, max=1e3).tag(category='Minimisation', info='Constraints for Rex values.')
    tcFractionVariabilityFromEstimate = Float(allow_none=False, default_value=0.10, min=None, max=None).tag(category='Minimisation', info='Fraction variability of Tc value during optimisation from the initial estimates.')

    ## ~~ Error Estimation ~~
    errorCalculationMethod = Unicode(allow_none=False, default_value='MonteCarlo').tag(category='Error Estimation', info='The name of the error Calculation Method. Allowed: MonteCarlo, BootStrapping')
    errorCalculationIterations = Int(allow_none=False, default_value=2).tag(category='Error Estimation', info='The number of iterations to compute for the error Calculation Method')

    ## ~~ Molecular Structure ~~
    ensembleNumber = Int(allow_none=False, default_value=1).tag(category='Molecular Structure', info='The ensemble number to use in the calculation. -1 for last. 0 or 1 for the first.')
    rNH = Float(allow_none=False, default_value=1.015, min=None, max=None).tag(category='Molecular Structure', info='The N-H distance between atoms in an amide group. In Angstroms.')
    N15_CSA = Float(allow_none=False, default_value=-160, min=None, max=None).tag(category='Molecular Structure', info='Absolute value for the N15 chemical shift anisotropy. Value should be set depending on the system. See docs ')

    ## ~~ UI ~~
    generatePlots = Bool(default_value=True).tag(category='GUI', info='Flag to create plots using the output results.')

    def __init__(self, settingsPath):
        super().__init__()
        if settingsPath is not None:
            self._JSON_FILE = settingsPath
            self.loadFromFile(self._JSON_FILE)
            self._updateMinimiserSettingsFromPreset()

    def loadFromFile(self, filePath):
        if filePath is None:
            return
        self.restore(filePath)

    def saveToFile(self, filePath=None):
        """
        :param filePath: A valid path
        :return: the filepath where the json has been saved
        """
        self.save(filePath)
        return filePath

    def asDataFrame(self):
        """Return a DataFrame representation of the trait values."""
        valueDict = defaultdict(list)
        for traitName in self.keys():
            trait = self.getTrait(traitName)
            valueDict['Category'].append(trait.metadata.get('category', ''))
            valueDict['Name'].append(traitName)
            valueDict['Value'].append(str(trait.default_value) if not isinstance(trait.default_value, (int, float, str, bool)) else trait.default_value)
            valueDict['Min'].append(getattr(trait, 'min', '') or '')
            valueDict['Max'].append(getattr(trait, 'max', '') or '')
        df = pd.DataFrame(valueDict).sort_values(by=['Category', 'Name'])  # Sort by Category and then by Name alphabetically
        return df

    def _isStructureFileRequired(self):
        """ Given the selected diffusionModel, instruct the StructureHandler to load or not the file."""
        diffusionModel = self.diffusionModel
        if diffusionModel == sv.ISOTROPIC:
            return False
        return True

    def _updateMinimiserSettingsFromPreset(self):
        """
        Update the minimiserSettings from the Preset Selection
        """
        if self.minimisationAccuracy == sv._custom:
            return
        from ..diffusionModels.MinimiserLib import MinimiserSettingsPreset
        dictValues = MinimiserSettingsPreset.getPreset(self.minimisationAccuracy, self)
        for keyP, valueP in dictValues.items():
            settingsVariable = f'{sv.MINIMISERPREFIX}{keyP}'
            if hasattr(self, settingsVariable):
                setattr(self, settingsVariable, valueP)


SettingsHandler.register()

