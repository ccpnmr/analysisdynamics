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
        The default is 'best1bin'. See below for more explanation.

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
        See below for more explanation.

    tol : float, optional
        Relative tolerance for convergence, the solving stops when
        ``np.std(pop) <= atol + tol * np.abs(np.mean(population_energies))``,
        where and `atol` and `tol` are the absolute and relative tolerance
        respectively.
        In essence, this condition checks if the population’s diversity has reduced enough to indicate convergence.

    atol : float, optional
        Absolute tolerance for convergence, the solving stops when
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

    seed : DO NOT USE! will break the MonteCarlo setup in the ModelAnalysis by recreating the same population over and over!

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

    ~~~~~~~~~~~~~~~~~~~ More Details ~~~~~~~~~~~~~~~~~

    Strategies:
        1.	best1bin
            •	Mutant vector is created by taking the best solution in the population and adding the difference between two random population members to it.
            •	Formula:  X_{\text{best}} + F \cdot (X_{r1} - X_{r2})
            •	Binary crossover is used.
        2.	best1exp
            •	Same as best1bin, but uses exponential crossover instead of binary.
            •	Crossover continues through consecutive genes until a random stopping point.
        3.	rand1bin
            •	A new vector is generated using three random vectors in the population.
            •	Formula:  X_{r1} + F \cdot (X_{r2} - X_{r3})
            •	Uses binary crossover.
        4.	rand1exp
            •	Same as rand1bin, but with exponential crossover.
        5.	randtobest1bin
            •	Combines the diversity of rand1bin with bias toward the best solution.
            •	Formula:  X_{r1} + F \cdot (X_{\text{best}} - X_{r1}) + F \cdot (X_{r2} - X_{r3})
            •	Uses binary crossover.
        6.	randtobest1exp
            •	Similar to randtobest1bin, but with exponential crossover.
        7.	currenttobest1bin
            •	Mutant vector is generated by moving each current vector towards the best solution, with an additional mutation based on two random population members.
            •	Formula:  X_{\text{current}} + F \cdot (X_{\text{best}} - X_{\text{current}}) + F \cdot (X_{r1} - X_{r2})
            •	Uses binary crossover.
        8.	currenttobest1exp
            •	Same as currenttobest1bin, but with exponential crossover.
        9.	best2bin
            •	Uses the best solution and four other random population members for mutation.
            •	Formula:  X_{\text{best}} + F \cdot (X_{r1} - X_{r2}) + F \cdot (X_{r3} - X_{r4})
            •	Uses binary crossover.
        10.	best2exp
            •	Same    as best2bin, but with exponential crossover.
        11.	rand2bin
            •	Uses five random population members to create the mutant vector, offering maximum diversity.
            •	Formula:  X_{r1} + F \cdot (X_{r2} - X_{r3}) + F \cdot (X_{r4} - X_{r5})
            •	Uses binary crossover.
        12.	rand2exp
            •	Same as rand2bin, but with exponential crossover.

    Type of population initialization options:
        1.	latinhypercube
            •	Uses Latin Hypercube Sampling (LHS), which divides the parameter space into equal probability intervals.
            •	Ensures that the entire range of each parameter is sampled, promoting diversity in the initial population without clustering.
            •	Effective for high-dimensional spaces, as it provides broad coverage and balanced distribution across parameter ranges.
        2. sobol
            •	Uses a Sobol sequence, which is a quasi-random, low-discrepancy sequence.
            •	Generates points that fill the space more evenly than purely random sampling, reducing gaps and clustering.
            •	Useful for generating a uniform, highly structured population, which can be helpful in converging more smoothly.
        3.	halton
            •	Similar to sobol, the Halton sequence also provides a low-discrepancy, quasi-random sequence.
            •	Works well for lower-dimensional spaces and provides better space-filling than random sampling.
            •	Good for ensuring initially uniform coverage of the parameter space, especially for problems with fewer dimensions.
        4.	random
            •	Pure random sampling of initial values for each parameter, within their specified bounds.
            •	Offers simplicity and full randomness but may have clustering or gaps in coverage, especially in higher dimensions.
            •	Useful when you want maximum randomness in the initial population without structured sampling.

    PopSize:
        popsize determines the number of individuals in the population relative to the number of parameters being optimized. Specifically:
            •	The total population size is calculated as popsize * num_parameters, where num_parameters is the number of free parameters in the model.
            •	This means that popsize effectively controls the scale of the population rather than setting the absolute population count.
        Impact of popsize:
            •	Higher popsize values increase the population, which can improve the exploration of the parameter space and reduce the likelihood of premature convergence. However, this also increases the computation time per generation.
            •	Lower popsize values reduce the population, making DE faster but potentially more prone to local minima, especially in complex or high-dimensional problems.
        Typical Values:
            •	Values between 5 and 15 are commonly used, but for challenging optimizations or high-dimensional problems, higher values (20+) may help improve results by diversifying the search.
           NB>:  wrongly high can cause:
               1.	Excessive Computation:
                    •	Since popsize directly scales the total population size, setting it too high means each generation requires significantly more function evaluations. This slows down the convergence and may lead to excessive computation times without meaningful gains in solution quality.
                    •	For example, if you have 10 parameters and set popsize to 200, you’d generate a population of 2000 individuals, which is typically unnecessary and computationally intensive.
               2.	Diminished Returns in Diversity:
                    •	A very high popsize can reach a point where additional individuals add little benefit because the search space is already well-covered by a smaller population. Once there is enough diversity to span the parameter space effectively, further increases do not significantly improve exploration or convergence quality.
               3.	Risk of Overfitting to Noise:
                    •	High populations may lead to the algorithm “overfitting” to minor variations in the objective function (especially if it is noisy), where it tries to fit small fluctuations rather than the broader pattern.
               4.	Memory Usage:
                    •	Each individual in the population requires memory for storing parameter values and objective evaluations. Very high population sizes can lead to large memory consumption, which may be problematic in memory-limited environments.

    Tolerances: tol and atol
        1. tol (Relative Tolerance)
            •	Definition: tol is a relative convergence threshold based on the mean value of the population’s objective function energies.
            •	Purpose: It scales the standard deviation of the population’s objective values, helping the algorithm decide if the solutions are close enough to stop.
            •	Stopping Condition: DE will stop when:
             \text{np.std(pop)} \leq \text{atol} + \text{tol} \times \left| \text{np.mean(population\_energies)} \right|
            This means if the variation among population members is sufficiently low relative to the mean energy, the algorithm assumes it has converged.
            Pros:
                •	Dynamic Scaling: Because tol is multiplied by the mean population energy, it adapts to the scale of the problem, making it effective for large-scale or dynamically changing objectives.
                •	Enhanced Control: Adjusting tol can refine convergence without impacting absolute precision, making it useful for precision tuning in complex problems
            Cons:
                •	Risk of Premature Convergence: A high tol value can cause the algorithm to converge prematurely, especially in problems with multiple local minima.
                •	Longer Computation for Low Values: Low tol values require closer agreement among solutions, increasing runtime.
            Suggested Values for Complex Optimization
                •	tol = 1e-5 to 1e-6: Commonly used for most optimizations, offering a good balance between convergence speed and precision.
                •	tol < 1e-6: Use for very high-precision tasks, though this can significantly increase runtime as it requires very similar solutions.

        2. Absolute Tolerance (atol)
            Definition: atol is a fixed threshold for the standard deviation of the population’s objective values, providing a baseline for convergence regardless of the mean population energy.
	        •	Convergence Condition: If the population’s standard deviation falls below atol, DE stops, which is especially helpful in low or zero-centered objective functions
            •	atol sets a fixed standard deviation cutoff, so even if the mean objective energy is near-zero (or if the problem scale varies widely), atol offers a consistent minimum precision requirement.
            •	It can help prevent overly long runtimes by defining a hard stop when the population converges below a certain objective variation.

            Pros
                •	Stable Baseline for Convergence: atol prevents unnecessary iterations when the objective function values are near zero, as it doesn’t rely on scaling with the mean.
                •	Prevents Endless Refinement: Ensures the DE solver does not continue indefinitely when high precision is unnecessary, especially in cases where tol alone would not be effective.
            Cons
                •	May Be Too Strict in High-Scale Problems: If set too low, atol could require excessive similarity among solutions, which can increase runtime, particularly in problems with a large range of objective values.
                •	Risk of Premature Convergence if Set Too High: If atol is too high, DE might converge prematurely, especially in complex landscapes with small-scale features.
             Suggested atol Values
                •	atol = 1e-8 to 1e-12: Common values for complex problems where a moderate to high level of precision is needed.
                •	atol < 1e-12: Useful for high-precision tasks, though may be computationally intensive.
                •	atol > 1e-8: For problems where reaching an approximate solution is acceptable or where performance takes priority.



    """


    LOW_ACCURACY = 0, 'low',  {
                                            'strategy'                : 'best1bin',
                                            'max_nfev'              : 5000,
                                            'popsize'               : 10,
                                            'tol'                        : 1e-4,
                                            'atol'                      :  1e-12, # we must keep very low, because we deal with tiny numbers, eg.: psec for Te
                                            'mutation'              : (0.1, 0.5),
                                            'recombination'     : 0.7,
                                            'polish'                  : True,
                                            'callback'              : None,
                                            'disp'                     : False,
                                            'init'                      : 'sobol',
                                            'updating'            : 'immediate',
                                            'workers'            : 1,
                                            }

    MEDIUM_ACCURACY = 1, 'medium', {
                                            'strategy'     : 'randtobest1bin',
                                            'max_nfev'     : 10000,
                                            'popsize'      : 15,
                                            'tol'          : 1e-5,
                                            'atol'         :  1e-12, # we must keep very low, because we deal with tiny numbers, eg.: psec for Te
                                            'mutation'     : (0.1, 0.5),
                                            'recombination': 0.7,
                                            'polish'       : True,
                                            'callback'     : None,
                                            'disp'         : False,
                                            'init'         : 'sobol',
                                            'updating'     : 'immediate',
                                            'workers'      : 1,
                                            }

    HIGH_ACCURACY = 2, 'high', {
                                            'strategy':'randtobest1bin',
                                            'max_nfev':15000,
                                            'popsize':20,
                                            'tol':1e-6,
                                            'atol': 1e-12, # we must keep very low, because we deal with tiny numbers, eg.: psec for Te
                                            'mutation':(0.1, 0.5),
                                            'recombination':0.5,
                                            'polish':True,
                                            'callback':None,
                                            'init':'sobol',
                                            'updating':'immediate',
                                            'workers':1,
                                            }

    CUSTOM = 3, _custom, {  # built on-the-fly from Settings. Do not edit here.
                                            'strategy'     : 'best1bin',
                                            'max_nfev'     : 100000,
                                            'popsize'      : 50,
                                            'tol'          : 1e-9,
                                            'mutation'     : (0.7, 1.2),
                                            'recombination': 0.85,
                                            'polish'       : True,
                                            'callback'     : None,
                                            'init'         : 'latinhypercube',
                                            'atol'         : 1e-14,
                                            'updating'     : 'immediate',
                                            'workers'      : 1,
                                            }

    DEFAULT = -1, 'default', { # kept only for reference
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

    @staticmethod
    def _getStrategies():
        return ['best1bin',  'best1exp',  'rand1exp',  'randtobest1exp',  'currenttobest1exp',  'best2exp',  'rand2exp',  'randtobest1bin',  'currenttobest1bin',  'best2bin',  'rand2bin',  'rand1bin']
        
        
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

    def __init__(self, settingsHandler=None, TiCount=1, DiCount=1):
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
        if self._settingsHandler is None: #if we don't have the user settings, then just initialised sensible values
            self.add(name=sv.S2, value=0.85, min=0.75, max=1, vary=True)
            self.add(name=sv.REX, value=1, min=0, max=5000, vary=True)
            self.add(name=sv.TE, value=2e-10, min=1e-12, max=1e-9, vary=True)

        # Ti add the Tau parameter based on the diffusion model.   (set entirely on-the-fly, here is only a placeholder)
        tval, tmin, tmax = 1e-8, 1e-9, 1e-8
        for i in range(1, TiCount + 1):
            self.add(name=f'{sv.Ti}_{i}', value=tval, min=tmin, max=tmax, vary=True)
            # Ci # the Coefficient C is never set to vary=True.
            tiny = 1e-10
            self.add(name=f'{sv.Ci}_{i}', value=1, min=1 - tiny, max=1 + tiny, vary=False)

        for i in range(1, DiCount + 1):  # (set entirely on-the-fly, here is only a placeholder )
            # add the D params for the tensor.
            dval, dmin, dmax = 1 / (6 * tval), 1 / (6 * tmin), 1 / (6 * tmax)
            self.add(name=f'{sv.Di}_{i}', value=dval, min=dmin, max=dmax, vary=True)

        if self._settingsHandler is not None:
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