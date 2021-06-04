#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2021-06-04 19:38:32 +0100 (Fri, June 04, 2021) $"
__version__ = "$Revision: 3.0.4 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2017-05-28 10:28:42 +0000 (Sun, May 28, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================
import numpy as np


def _getReferencesFromSample(spectrum):
    """
    For a given spectrum recorded for a sample made by a mixture of multiple substances,
    Gets reference spectra recorded for each substance in the mixture.

    Links:
        spectrum -> sample -> sample.sampleComponents
            sampleComponent -> substance
                substance -> referenceSpectra

    """
    spectra = []
    sample = spectrum.sample
    if sample is not None:
        spectra = sample.getSampleComponentsSpectra()
    return spectra

def _normaliseArray(array):
    z = None
    if array is None: return z
    if len(array) == 0: return z
    try:
        z = (array-np.min(array))/(np.max(array)-np.min(array))
    except ZeroDivisionError:
        print('Normalisation Error')
    return z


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
