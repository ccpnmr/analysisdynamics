# scorings, used for comparing peak properties (height, lw, volume)
# These functions are accessed from dataframes or np.arrays. No zeroDivision error trapping here.

import numpy as np
from numba import jit

SimpleRatioLabel = 'V2/V1'
def simpleRatio(v1, v2, ):
    """
    V1/𝑉2
    """
    c = None
    try:
        c = v2/v1
    except Exception as e:
        print('Error in calculating simpleRatio.', e)
    return c

SimplePercentageChangeLabel = '|V2-V1|/V1'
def simplePercentageChange(v1, v2):
    """
    |𝑉2-V1|/V1
    """
    c = None
    try:
        c = abs(v2-v1)/v1
    except Exception as e:
        print('Error in calculating simplePercentageChange.', e)
    return c

PercentageChangeLabel = '|V2-V1|/(|V1+V2|/2)'
def percentageChange(v1, v2):
    """
    |𝑉2−𝑉1|/[(𝑉1+𝑉2)/2]
    """
    c = None
    try:
        n = abs(v2 - v1)
        d = (abs(v1 + v2)) / 2
        c = n / d
    except Exception as e:
        print('Error in calculating percentageChange.', e)
    return c


def efficiencies(off, on):
    """
    E.G. STD efficiencies. FYI STD <=> off-on
    |off−on|/|off|
    """
    c = None
    try:
        c = (abs(off - on)) / abs(off)
    except Exception as e:
        print('Error in calculating efficiencies.', e)
    return c


def _weightedScore(values):
    """score = median(deltas) * len(deltas).
    if len(deltas) <=2 than is only the min
    """
    s = None
    try:
        d = abs(np.array(values))
        c = len(d)
        if c <=2:
            return np.min(d)
        D = np.median(d)
        s = D*c
    except Exception as e:
        print('WeightedScore Error', e)
    return s

def _normaliseArray(array):
    z = None
    if array is None: return z
    if len(array) == 0: return z
    try:
        z = (array-np.min(array))/(np.max(array)-np.min(array))
    except ZeroDivisionError:
        print('Normalisation Error')
    return z

from collections import OrderedDict as od

CalculationEngines = od([
                        (SimpleRatioLabel, simpleRatio),
                        (SimplePercentageChangeLabel, simplePercentageChange),
                        (PercentageChangeLabel, percentageChange)
                        ])