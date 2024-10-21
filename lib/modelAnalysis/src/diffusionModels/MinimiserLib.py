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

     ** copied from Scipy - optimize - DifferentialEvolutionSolver **
    strategy : str, optional
        The differential evolution strategy to use. Should be one of:
            - 'best1bin'
            - 'best1exp'
            - 'rand1exp'
            - 'randtobest1exp'
            - 'currenttobest1exp'
            - 'best2exp'
            - 'rand2exp'
            - 'randtobest1bin'
            - 'currenttobest1bin'
            - 'best2bin'
            - 'rand2bin'
            - 'rand1bin'

        The default is 'best1bin'

    maxiter : int, optional
        The maximum number of generations over which the entire population is
        evolved. The maximum number of function evaluations (with no polishing)
        is: ``(maxiter + 1) * popsize * N``
    popsize : int, optional
        A multiplier for setting the total population size. The population has
        ``popsize * N`` individuals. This keyword is overridden if an
        initial population is supplied via the `init` keyword. When using
        ``init='sobol'`` the population size is calculated as the next power
        of 2 after ``popsize * N``.
    tol : float, optional
        Relative tolerance for convergence, the solving stops when
        ``np.std(pop) <= atol + tol * np.abs(np.mean(population_energies))``,
        where and `atol` and `tol` are the absolute and relative tolerance
        respectively.
    mutation : float or tuple(float, float), optional
        The mutation constant. In the literature this is also known as
        differential weight, being denoted by F.
        If specified as a float it should be in the range [0, 2].
        If specified as a tuple ``(min, max)`` dithering is employed. Dithering
        randomly changes the mutation constant on a generation by generation
        basis. The mutation constant for that generation is taken from
        U[min, max). Dithering can help speed convergence significantly.
        Increasing the mutation constant increases the search radius, but will
        slow down convergence.
    recombination : float, optional
        The recombination constant, should be in the range [0, 1]. In the
        literature this is also known as the crossover probability, being
        denoted by CR. Increasing this value allows a larger number of mutants
        to progress into the next generation, but at the risk of population
        stability.
    seed : {None, int, `numpy.random.Generator`, `numpy.random.RandomState`}, optional
        If `seed` is None (or `np.random`), the `numpy.random.RandomState`
        singleton is used.
        If `seed` is an int, a new ``RandomState`` instance is used,
        seeded with `seed`.
        If `seed` is already a ``Generator`` or ``RandomState`` instance then
        that instance is used.
        Specify `seed` for repeatable minimizations.
    disp : bool, optional
        Prints the evaluated `func` at every iteration.
    callback : callable, `callback(xk, convergence=val)`, optional
        A function to follow the progress of the minimization. ``xk`` is
        the current value of ``x0``. ``val`` represents the fractional
        value of the population convergence. When ``val`` is greater than one
        the function halts. If callback returns `True`, then the minimization
        is halted (any polishing is still carried out).
    polish : bool, optional
        If True (default), then `scipy.optimize.minimize` with the `L-BFGS-B`
        method is used to polish the best population member at the end, which
        can improve the minimization slightly. If a constrained problem is
        being studied then the `trust-constr` method is used instead. For large
        problems with many constraints, polishing can take a long time due to
        the Jacobian computations.
    maxfun : int, optional
        Set the maximum number of function evaluations. However, it probably
        makes more sense to set `maxiter` instead.
    init : str or array-like, optional
        Specify which type of population initialization is performed. Should be
        one of:

            - 'latinhypercube'
            - 'sobol'
            - 'halton'
            - 'random'
            - array specifying the initial population. The array should have
              shape ``(S, N)``, where S is the total population size and
              N is the number of parameters.
              `init` is clipped to `bounds` before use.

        The default is 'latinhypercube'. Latin Hypercube sampling tries to
        maximize coverage of the available parameter space.

        'sobol' and 'halton' are superior alternatives and maximize even more
        the parameter space. 'sobol' will enforce an initial population
        size which is calculated as the next power of 2 after
        ``popsize * N``. 'halton' has no requirements but is a bit less
        efficient. See `scipy.stats.qmc` for more details.

        'random' initializes the population randomly - this has the drawback
        that clustering can occur, preventing the whole of parameter space
        being covered. Use of an array to specify a population could be used,
        for example, to create a tight bunch of initial guesses in an location
        where the solution is known to exist, thereby reducing time for
        convergence.
    atol : float, optional
        Absolute tolerance for convergence, the solving stops when
        ``np.std(pop) <= atol + tol * np.abs(np.mean(population_energies))``,
        where and `atol` and `tol` are the absolute and relative tolerance
        respectively.
    updating : {'immediate', 'deferred'}, optional
        If ``'immediate'``, the best solution vector is continuously updated
        within a single generation [4]_. This can lead to faster convergence as
        trial vectors can take advantage of continuous improvements in the best
        solution.
        With ``'deferred'``, the best solution vector is updated once per
        generation. Only ``'deferred'`` is compatible with parallelization or
        vectorization, and the `workers` and `vectorized` keywords can
        over-ride this option.
    workers : int or map-like callable, optional
        If `workers` is an int the population is subdivided into `workers`
        sections and evaluated in parallel
        (uses `multiprocessing.Pool <multiprocessing>`).
        Supply `-1` to use all cores available to the Process.
        Alternatively supply a map-like callable, such as
        `multiprocessing.Pool.map` for evaluating the population in parallel.
        This evaluation is carried out as ``workers(func, iterable)``.
        This option will override the `updating` keyword to
        `updating='deferred'` if `workers != 1`.
        Requires that `func` be pickleable.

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
                                            'seed'                    : 42,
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
                                                                    'seed'         : 42,
                                                                    'polish'       : True,
                                                                    'callback'     : None,
                                                                    'disp'         : False,
                                                                    'init'         : 'latinhypercube',
                                                                    'updating'     : 'immediate',
                                                                    'workers'      : 1,
                                                                     }

    HIGH_ACCURACY = 2, 'high', {
                                            'strategy':'best1bin',           # Best individual mutation strategy (often works well for precise solutions)
                                            'max_nfev':20000,                 # Increase max iterations for even more generations and better convergence
                                            'popsize':500,                   # Increase population size to explore more of the parameter space
                                            'tol':1e-7,                      # Decrease tolerance for finer convergence criteria
                                            'mutation':(0.7, 1.2),           # Increase mutation range to encourage more diversity in candidate solutions
                                            'recombination':0.85,            # Increase recombination rate to allow better mixing of candidates
                                            'polish':True,                   # Polish will use a local optimizer to refine the final solution
                                            'callback':None,                 # No callback unless you want to monitor intermediate progress
                                            'init':'latinhypercube',          # Latin Hypercube to maintain diverse population initialization
                                            'atol':1e-14,                    # Decrease absolute tolerance for smaller-scale changes
                                            'updating':'immediate',           # Deferred updates are better for parallelization in larger problems
                                            'workers':1,                     # Use all available cores for parallel processing to speed up computation
                                            'seed': 42,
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
                                        'workers'      : 1,
                                        'seed': 42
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
        optionKeys =  ['_tol' , '_atol',  '_max_nfev',  '_popsize' ,  '_workers',]
        _newDict = {}
        for key in optionKeys:
            if key.startswith(sv.MINIMISERPREFIX):
                _newDict[key.lstrip(sv.MINIMISERPREFIX)] = getattr(settingsHandler, key)
        return _newDict


class _DefaultParameters(Parameters):
    """
    A class to contain all the default minimisation parameters that are needed during the various models.
    Note, this is a container only, not all parameters are needed at each minimisation and most of them are overridden on-the-fly .
    """

    def __init__(self, settingsHandler, TiCount=1, DiCount=1):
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
        self._settingsHandler = settingsHandler
        
        # S2 (initial value set on-the-fly based on data)
        _s2 = self._settingsHandler.getTrait(sv.S2)
        _s2f = self._settingsHandler.getTrait(sv.S2f)
        _s2s = self._settingsHandler.getTrait(sv.S2s)
        self.add(name=sv.S2, value=_s2.default_value, min=_s2.min, max=_s2.max, vary=True)
        self.add(name=sv.S2f, value=_s2f.default_value, min=_s2f.min, max=_s2f.max, vary=True)
        self.add(name=sv.S2s,value=_s2s.default_value, min=_s2s.min, max=_s2s.max, vary=True)

        # Rex
        _rex = self._settingsHandler.getTrait(sv.REX)
        self.add(name=sv.REX,  value=_rex.default_value, min=_rex.min, max=_rex.max, vary=True)

        # Te (set entirely on-the-fly based on the Tc and user drop factors)
        self.add(name=sv.TE, value=2e-10, min=1e-12, max=1e-9, vary=True)
        self.add(name=sv.Ts, value=2e-10, min=1e-12, max=1e-9, vary=True)
        self.add(name=sv.Tf, value=2e-10, min=1e-12, max=1e-9, vary=True)

        # Ti add the Tau parameter based on the diffusion model.   (set entirely on-the-fly, here is only a placeholder)
        tval, tmin, tmax = 1e-8, 1e-9, 1e-8
        for i in range(1, TiCount+1):
            self.add(name=f'{sv.Ti}_{i}', value=tval, min=tmin, max=tmax, vary=True)
            # Ci # the Coefficient C is never set to vary=True.
            tiny = 1e-10
            self.add(name=f'{sv.Ci}_{i}', value=1, min=1-tiny, max=1+tiny, vary=False)

        for i in range(1, DiCount + 1): # (set entirely on-the-fly, here is only a placeholder )
            # add the D params for the tensor.
            dval, dmin, dmax = 1/(6*tval), 1/(6*tmin), 1/(6*tmax)
            self.add(name=f'{sv.Di}_{i}', value=dval, min=dmin, max=dmax, vary=True)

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