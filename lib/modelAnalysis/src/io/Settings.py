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



class SettingsHandler(CcpNmrJson):
    """
    Input handler for the modelAnalysis plugin
    """

    # _internal
    _JSON_FILE = None
    classVersion = 3.1
    saveAllTraitsToJson = True
    _availableDiffusionModels = [sv.ISOTROPIC, sv.AXIALLY_SYMMETRIC, sv.ANISOTROPIC, sv.ALL_MODELS]

    ## calculation settings
    errorCalculationMethod = Unicode(allow_none=False, default_value='MonteCarlo').tag(info='The name of the error Calculation Method. Allowed: MonteCarlo, BootStrapping')
    errorCalculationIterations = Int(allow_none=False, default_value=2, min=1).tag(info='The number of iterations to compute for the error Calculation Method')
    spectralDensityFuncModels = List(allow_none=False, default_value=[1,2,3,4]).tag(info='The Spectral density function models to be evaluated. See docs.')
    optimiseAllModels = Bool(allow_none=False, default_value=False).tag(info='Set to True to optimise All spectral density models or just the best model.')
    minimisationAccuracy = Unicode(allow_none=False, default_value='high').tag(info='The level of minimisation accuracy to reach the convergence. Allowed: low, medium, high')
    modelSelectionMethod = Unicode(allow_none=False, default_value='bic').tag(info='The name of the (Spectral Density Functions) model selection method. Allowed: aic, aicc, bic, bicc')
    useExtendedSpectralDensityFuncModels = Bool(allow_none=False, default_value=False).tag(info='Include the Extended Spectral density function models. See docs.')
    diffusionModel = Unicode(allow_none=False, default_value=sv.ISOTROPIC).tag(info=f'''The name of the diffusion Model to be evaluated.  Allowed: {sv.ISOTROPIC}, {sv.AXIALLY_SYMMETRIC}, {sv.ANISOTROPIC}, {sv.ALL_MODELS}''')
    minimisationAlgorithm = Unicode(allow_none=False, default_value='differential_evolution').tag(info='The name of the minimisation Algorithm. Allowed: Differential_evolution, grid_search')
    computingRates = List(allow_none=False, default_value=[sv.R1, sv.R2, sv.HETNOE]).tag(info='The default rates to use in the calculations.')
    computingRateErrors = List(allow_none=False, default_value=[sv.R1_ERR, sv.R2_ERR, sv.HETNOE_ERR]).tag(info='The default rates to use in the calculations.')
    ensembleNumber = Int(allow_none=False, default_value=1, min=-1).tag(info='The ensemble number to use in the calculation. -1 for last. 0 or 1 for the first. ')
    storeModelSelectionMinimisationProgress =  Bool(allow_none=False, default_value=False).tag(info='Set to True to store every single minimisation iteration step during the model selection phase. Note: very slow.')

    # ## Advanced Custom minimiser settings. Only used if minimisationAccuracy is set to custom.
    # tol = Float(allow_none=False, default_value=1e-6, min=-np.inf, max=np.inf).tag(info='See MinimiserSettingsPreset')
    # atol = Float(allow_none=False, default_value=1e-6, min=-np.inf, max=np.inf).tag(info='See MinimiserSettingsPreset')
    # max_nfev = Int(allow_none=False, default_value=int(1e-6), min=-np.inf, max=np.inf).tag(info='See MinimiserSettingsPreset')
    # popsize = Int(allow_none=False, default_value=int(1e2), min=-np.inf, max=np.inf).tag(info='See MinimiserSettingsPreset')
    # workers = Int(allow_none=False, default_value=1, min=-1, max=np.inf).tag(info='See MinimiserSettingsPreset')
    #   ## ~~ Other avaliable options but not included yet:  strategy, mutation, recombination, seed, polish, updating
    #
    # ## Initial values and constraints for the minimisations (Placeholders - to be added to the code - not in use yet)
    # Tc = Float(allow_none=True, default_value=None, min=1e-9, max=1e-10).tag(info='')
    # TcSlow = Float(allow_none=True, default_value=None, min=1e-9, max=1e-10).tag(info='')
    # TcFast = Float(allow_none=True, default_value=None, min=1e-9, max=1e-10).tag(info='')
    # Te = Float(allow_none=True, default_value=None, min=1e-9, max=1e-10).tag(info='')
    # TeSlow = Float(allow_none=True, default_value=None, min=1e-9, max=1e-10).tag(info='')
    # TeFast = Float(allow_none=True, default_value=None, min=1e-9, max=1e-10).tag(info='')
    # S2 = Float(allow_none=True, default_value=None, min=0.5, max=0.999).tag(info='')
    # S2Slow = Float(allow_none=True, default_value=None, min=0.5, max=0.999).tag(info='')
    # S2Fast = Float(allow_none=True, default_value=None, min=0.5, max=0.999).tag(info='')
    # Rex = Float(allow_none=True, default_value=None, min=-np.inf, max=np.inf).tag(info='')

    generatePlots = Bool(default_value=True).tag(info='Flag to create plots using the output results.')

    def __init__(self, settingsPath):
        super().__init__()
        self._JSON_FILE = settingsPath
        self.loadFromFile(self._JSON_FILE )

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

    def _isStructureFileRequired(self):
        """ Given the selected diffusionModel, instruct the StructureHandler to load or not the file."""
        diffusionModel = self.diffusionModel
        if diffusionModel == sv.ISOTROPIC:
            return False
        return True

SettingsHandler.register()

