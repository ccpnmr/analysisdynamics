"""
Scoring functions for Screening. Used for comparing peak properties, e.g. height, lw, volume.
These functions are accessed from dataframes or np.arrays. Arguments are usually not single float/int type but
vectors or pandas series. No zeroDivision error trapping needed here.
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2020"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2020-07-30 11:41:07 +0100 (Thu, July 30, 2020) $"
__version__ = "$Revision: 3.0.1 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: CCPN $"
__date__ = "$Date: 2017-04-07 10:28:41 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================


import numpy as np
from numba import jit


SimpleRatioLabel = 'V2/V1'
def simpleRatio(v1, v2, ):
    """
    V1/𝑉2
    """
    return v2/v1

SimplePercentageChangeLabel = '|V2-V1|/V1'
def simplePercentageChange(v1, v2):
    """
    |𝑉2-V1|/V1
    """
    c = abs(v2-v1)/v1
    return c

PercentageChangeLabel = '|V2-V1|/(|V1+V2|/2)'
def percentageChange(v1, v2):
    """
    |𝑉2−𝑉1|/[(𝑉1+𝑉2)/2]
    """

    n = abs(v2-v1)
    d = (abs(v1+v2))/2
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