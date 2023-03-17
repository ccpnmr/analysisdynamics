#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2023"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2023-03-17 12:47:46 +0000 (Fri, March 17, 2023) $"
__version__ = "$Revision: 3.1.1 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2017-05-28 10:28:42 +0000 (Sun, May 28, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================
import numpy as np


# def _getReferencesFromSampleOld(sample):
#     """
#     For a given spectrum recorded for a sample made by a mixture of multiple substances,
#     Gets reference spectra recorded for each substance in the mixture.
#
#     Links:
#         spectrum -> sample -> sample.sampleComponents
#             sampleComponent -> substance
#                 substance -> referenceSpectra
#
#     """
#     spectra = []
#     if sample is not None:
#         spectra = sample.getSampleComponentsSpectra()
#     return spectra


from collections import defaultdict
from ccpn.util.decorators import singleton
from ccpn.framework.Application import getApplication, getProject

@singleton
class SubstanceNames(dict):
    """
    Class to contain substances and their names
    """
    def __init__(self):
        super(SubstanceNames, self).__init__()

        project = getProject()
        ll = filter(None, map(lambda x: (x.name, x if x else None), project.substances))
        ll = list(ll)
        dd = dict(ll)
        self.update(dd)

@singleton
class SubstanceSpectra(dict):
    """
    Class to contain substances and their referenceSpectra
    """
    def __init__(self):
        super(SubstanceSpectra, self).__init__()

        project = getProject()
        ll = list(map(lambda x: (x.pid, x.referenceSpectra[-1] if x.referenceSpectra else None ), project.substances))
        ll = list(ll)
        dd = dict(ll)
        self.update(dd)

@singleton
class SpectrumSubstances(dict):
    """
    Class to contain substances and their referenceSpectra
    """
    def __init__(self):
        super(SpectrumSubstances, self).__init__()

        project = getProject()
        ll = filter(None, map(lambda sp: (sp, sp.referenceSubstances), project.spectra))
        ll = list(ll)
        dd = dict(ll)
        self.update(dd)

@singleton
class SampleReferenceSingletons(dict):
    """
    Class to contain samples and the referenceSpectra linked to their samplecomponents
    """
    def __init__(self):
        super(SampleReferenceSingletons, self).__init__()

        project = getProject()
        suSpectra = SubstanceSpectra()
        dd = {}
        for sa in project.samples:
            ll = list(filter(None, map(lambda x: suSpectra.get(x.substance.pid) if x.substance else None , sa.sampleComponents)))
            dd[sa.pid] = ll
        self.update(dd)

def _getReferencesFromSample(sample):
    """
    For a given spectrum recorded for a sample made by a mixture of multiple substances,
    Gets reference spectra recorded for each substance in the mixture.

    Links:
        spectrum -> sample -> sample.sampleComponents
            sampleComponent -> substance
                substance -> referenceSpectra

    """

    dd = SampleReferenceSingletons()

    return dd.get(sample.pid, [])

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
