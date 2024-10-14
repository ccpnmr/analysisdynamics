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
__dateModified__ = "$dateModified: 2024-06-12 10:56:23 +0100 (Wed, June 12, 2024) $"
__version__ = "$Revision: 3.2.2 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2024-04-04 12:39:28 +0100 (Thu, April 04, 2024) $"

#=========================================================================================
# Start of code
#=========================================================================================

from lmfit import Parameters
from ccpn.framework.lib.experimentAnalysis import SeriesAnalysisVariables as sv
from ccpn.util.DataEnum import DataEnum
import numpy as np


_custom = 'custom'

class MinimiserSettingsPreset(DataEnum):

    """
    A set of options in predefined presets.
    DataEnum described as: name, value, description, dataValue = dict of preset values

    These settings are specific for a Differential Evolution minimisation algorithm.

    'ftol': specifies the tolerance for convergence based on the relative change in the objective function value.  ftol determines how much the objective function value must change
            between iterations before the optimisation process considers the solution to have converged.
            A lower ftol value indicates that a smaller change in the objective function value is required for convergence,
            leading to higher precision but potentially requiring more iterations for convergence.
            Example values:  1e-4 for low accuracy;  use 1e-8 for high accuracy, provides a good balance between precision and computational efficiency.

    'xtol': specifies the tolerance for convergence based on the relative change in the parameter values.  In short, xtol determines how much the parameter
            values must change between iterations before the optimisation process considers the solution to have converged.
            A lower xtol value indicates that a smaller change in the parameter values is required for convergence,
            leading to higher precision but potentially requiring more iterations for convergence.

    'max_nfev':  short for "maximum number of function evaluations," specifies the maximum number of times the objective function
                    is evaluated during the optimisation process.

    'popsize': determines the population size, i.e., the number of candidate solutions (individuals) in each generation of the optimisation process.
                   the algorithm maintains a population of candidate solutions (individuals), where each individual represents a possible solution to the optimisation problem.
                   These individuals are evolved over successive generations through mutation, crossover, and selection operations. A larger population size can sometimes lead to better
                   exploration of the search space and may help to find better solutions, but it also increases the computational cost of each generation.


    """
    DEFAULT = -1, 'default', {
                                            'strategy'                : 'best1bin',  # Differential evolution strategy to use for mutation
                                            'max_nfev'             : 6000,         # Maximum number of generations/iterations
                                            'popsize'               : 15,             # Population size (number of candidate solutions)
                                            'tol'                        : 0.01,          # Relative tolerance for convergence (stopping criteria)
                                            'atol'                      : 0,               # Absolute tolerance for convergence (used with tol)
                                            'mutation'              : (0.5, 1),     # Mutation factor range for creating variations in population
                                            'recombination'     : 0.7,            #  Probability of crossover between individuals (crossover rate)
                                            'seed'                    : None,         # Seed for random number generation (controls reproducibility)
                                            'polish'                  : True,          # If True, use a local optimizer to improve final solution
                                            'callback'              : None,         # Optional callback function to monitor convergence
                                            'disp'                     : False,         # If True, display status messages during optimization
                                            'init'                      : 'latinhypercube',  # Initialization strategy for the population (Latin Hypercube sampling)
                                            'updating'            : 'immediate',  # Method for updating population: 'immediate' or 'deferred'
                                            'workers'            : 1,                   # Number of parallel workers (set -1 for using all cores)
                                            'constraints'       : (),                   # Constraints to apply on the optimization (e.g., bounds)
                                            'x0'                     : None,            # Initial guess for the solution (optional)
                                            'integrality'          : None,          # Specify any integer constraints (for integer-based optimization)
                                            'vectorized'        : False            # Whether the objective function is vectorized for efficiency
                                            }

    LOW_ACCURACY = 0, 'low',  {
                                            'strategy'                : 'best1bin',  # Differential evolution strategy to use for mutation
                                            'max_nfev'              : 6000, # it needs > 6000 to converge
                                            'popsize'               : 15,
                                            'tol'                        : 1e-5,
                                            'atol'                      : 1e-12,
                                            'mutation'              : (0.5, 1),
                                            'recombination'     : 0.7,
                                            'seed'                    : None,
                                            'polish'                  : True,
                                            'callback'              : None,
                                            'disp'                     : False,
                                            'init'                      : 'latinhypercube',
                                            'updating'            : 'immediate',
                                            'workers'            : 1,
                                            }


    MEDIUM_ACCURACY = 1, 'medium', {
                                                                    'strategy'     : 'best1bin',
                                                                    'max_nfev'     : 10000,
                                                                    'popsize'      : 100,
                                                                    'tol'          : 1e-5,
                                                                    'atol'         : 1e-12,
                                                                    'mutation'     : (0.5, 1),
                                                                    'recombination': 0.7,
                                                                    'seed'         : None,
                                                                    'polish'       : True,
                                                                    'callback'     : None,
                                                                    'disp'         : False,
                                                                    'init'         : 'latinhypercube',
                                                                    'updating'     : 'immediate',
                                                                    'workers'      : 1,
                                                                     }

    HIGH_ACCURACY = 2, 'high', {
                                            'strategy':'best1bin',           # Best individual mutation strategy (often works well for precise solutions)
                                            'max_nfev':100000,                 # Increase max iterations for even more generations and better convergence
                                            'popsize':1000,                   # Increase population size to explore more of the parameter space
                                            'tol':1e-9,                      # Decrease tolerance for finer convergence criteria
                                            'mutation':(0.7, 1.2),           # Increase mutation range to encourage more diversity in candidate solutions
                                            'recombination':0.85,            # Increase recombination rate to allow better mixing of candidates
                                            'polish':True,                   # Polish will use a local optimizer to refine the final solution
                                            'callback':None,                 # No callback unless you want to monitor intermediate progress
                                            'init':'latinhypercube',          # Latin Hypercube to maintain diverse population initialization
                                            'atol':1e-14,                    # Decrease absolute tolerance for smaller-scale changes
                                            'updating':'immediate',           # Deferred updates are better for parallelization in larger problems
                                            'workers':1                     # Use all available cores for parallel processing to speed up computation
                                            }

    CUSTOM = 3, _custom, {  # built on-the-fly from Settings. Do not edit here.
                                        'strategy'     : 'best1bin',
                                        'max_nfev'     : 100000,
                                        'popsize'      : 1000,
                                        'tol'          : 1e-9,
                                        'mutation'     : (0.7, 1.2),
                                        'recombination': 0.85,
                                        'polish'       : True,
                                        'callback'     : None,
                                        'init'         : 'latinhypercube',
                                        'atol'         : 1e-14,
                                        'updating'     : 'immediate',
                                        'workers'      : 1
                                     }


    @staticmethod
    def getPreset(key, settingsHandler=None):
        """
        :param key: string or int, one of 'low_accuracy', 'medium_accuracy', 'high_accuracy' or 0-2
        :return: dict of preset values
        """
        if key in [_custom, 3, MinimiserSettingsPreset.CUSTOM] and settingsHandler is not None:
            return MinimiserSettingsPreset.getCustomFromSettings(settingsHandler)

        if isinstance(key, str):
            if key.islower():
                available = MinimiserSettingsPreset.descriptions()
                if key in available:
                    index = available.index(key)
                    return MinimiserSettingsPreset.dataValues()[index]
                else:
                    raise ValueError(f'Invalid key. Use one of {available}.')
        if isinstance(key, int):
            available = MinimiserSettingsPreset.descriptions()
            if key < len(available):
                return MinimiserSettingsPreset.dataValues()[key]
            else:
                raise ValueError(f'Invalid key. Use one of between 0-{len(available)}.')
        else:
            raise ValueError("Invalid key type. Use string or integer.")

    @staticmethod
    def getCustomFromSettings(settingsHandler):
        """Get the values from settings handler """
        optionKeys =  [ 'ftol' , 'xtol', 'gtol', 'max_nfev' ,  'popsize' ,  'workers' ,]
        _newDict = {}
        for key in optionKeys:
            _newDict[key] = getattr(settingsHandler, key)
        return _newDict


class _DefaultParameters(Parameters):
    """
    A class to contain all the default minimisation parameters that are needed during the various models.
    Note, this is a container only, not all parameters are need at each minimisation.
    """

    def __init__(self, TiCount=1, DiCount=1):
        """
        :param TiCount: int. the total number of required Tau per diffusion model needed to calculate the j(w) in the density function models.
                Note this is only needed to initiate the parameter place-holder in the Minimiser.
                Format Ti_1 for isotropic; Ti_1, Ti_2, Ti_3 axially-symmetric. Ti_1 to Ti_5 for anisotropic.
                -   Given the TiCount, the C, coefficient is also added as parameter.
                    C_1 is 1 for the isotropic model (as irrelevant).
                    For axially-symmetric C_1 to 3 are calculated using the NH angles to the principal rotational axis in the gyroscopic tensor.
                    See models for docs and references.

        """
        super().__init__()

        # S2
        self.add(name=sv.S2, value=0.6, min=0.5, max=1, vary=True)
        self.add(name=sv.S2f, value=0.6, min=0.5, max=0.9, vary=True)
        self.add(name=sv.S2s, value=0.6, min=0.5, max=0.9, vary=True)

        # Ti add the Tau parameter based on the diffusion model.  Here they are only initialised.
        tval, tmin, tmax = 1e-8, 1e-9, 1e-8
        for i in range(1, TiCount+1):

            self.add(name=f'{sv.Ti}_{i}', value=tval, min=tmin, max=tmax, vary=True)
            # Ci # the Coefficient C is never set to vary=True.
            tiny = 1e-10
            self.add(name=f'{sv.Ci}_{i}', value=1, min=1-tiny, max=1+tiny, vary=False)

        for i in range(1, DiCount + 1):
            # add the D params for the tensor.
            dval, dmin, dmax = 1/(6*tval), 1/(6*tmin), 1/(6*tmax)
            self.add(name=f'{sv.Di}_{i}', value=dval, min=dmin, max=dmax, vary=True)

        # Te
        self.add(name=sv.TE, value=2e-10, min=1e-12, max=1e-9, vary=True)
        self.add(name=sv.Ts, value=2e-10, min=1e-12, max=1e-9, vary=True)
        self.add(name=sv.Tf, value=2e-10, min=1e-12, max=1e-9, vary=True)

        # Rex
        self.add(name=sv.REX, value=0, min=-1, max=1e3, vary=True)

    @property
    def asDict(self):
        return self.valuesdict()

    @property
    def names(self):
        return list(self.asDict)

    def _getAsEmptyDict(self, includeErr=True):
        """
        Get the
        :return: params as dict with all keys containing None values.
        """
        dd = {}
        for key in self.asDict:
            dd[key] = np.nan
            if includeErr:
                dd[f'{key}{sv._ERR}'] = np.nan
        return dd

    def getNewParamsByNames(self, paramsNeeded:list):
        """
        :return: a new Parameters instance with only the needed arguments needed
        """
        params = Parameters()
        for need in paramsNeeded:
            default = self.get(need)
            params.add(default)
        return params

    @staticmethod
    def extractLocalParams(params, residueCode):
        localParams = Parameters()
        for name, param in params.items():
            if f'_{residueCode}' in name:
                _name = name.split(f'_{residueCode}')[0]
                localParams.add(_name, value=param.value, min=param.min, max=param.max, vary=param.vary)
        return localParams


    @staticmethod
    def _getDiValuesFromParams(params):
        Dis = np.array([p.value for n, p in params.items() if n.startswith(sv.Di)])
        return Dis

    @staticmethod
    def _getDiErrValuesFromParams(params):
        DiErrs = np.array([p.stderr for n, p in params.items() if n.startswith(sv.Di)])
        return DiErrs