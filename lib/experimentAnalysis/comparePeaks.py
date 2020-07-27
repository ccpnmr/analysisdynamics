# scorings, used for comparing peak properties (height, lw, volume)
# These functions are accessed from dataframes or np.arrays. No zeroDivision error trapping here.

import numpy as np
from numba import jit


SimpleRatioLabel = 'V2/V1'
def simpleRatio(v1, v2, ):
    """
    V1/𝑉2
    """

    # if v1 == 0: return 0
    return v2/v1

SimplePercentageChangeLabel = '|V2-V1|/V1'
def simplePercentageChange(v1, v2):
    """
    |𝑉2-V1|/V1
    """
    # if v1 == 0: return 0
    c = abs(v2-v1)/v1
    return c

PercentageChangeLabel = '|V2-V1|/(|V1+V2|/2)'
def percentageChange(v1, v2):
    """
    |𝑉2−𝑉1|/[(𝑉1+𝑉2)/2]
    """

    n = abs(v2-v1)
    d = (abs(v1+v2))/2
    # if d == 0: return 0
    return n/d

def efficiencies(off, on):
    """
    E.G. STD efficiencies. FYI STD <=> off-on
    |off−on|/|off|
    """
    e = (abs(off - on)) / abs(off)
    return e

def _weightedScore(values):
    """score = median(deltas) * len(deltas).
    if len(deltas) <=2 than is only the min
    """
    d = abs(np.array(values))
    c = len(d)
    if c <=2:
        return np.min(d)
    D = np.median(d)
    s = D*c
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