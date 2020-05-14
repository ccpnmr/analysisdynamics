#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2019"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2017-07-07 16:32:25 +0100 (Fri, July 07, 2017) $"
__version__ = "$Revision: 3.0.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2017-05-28 10:28:42 +0000 (Sun, May 17, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================


'''

17/02/2017

To compare two spectra, whether ref vs Spectrum with target  or
Spectrum without target vs Spectrum with target.

Matching Peaks


'''

import numpy as np
import inspect
from ccpn.core.lib.peakUtils import _1Dregions
from ccpn.AnalysisScreen.lib.experimentAnalysis.r2CalcutationMethods import correlateProfiles

currentFile = inspect.getfile(inspect.currentframe())


def matchingPosition(data, limitMax, limitMin):

    '''

    Data: the list of peak positions.
    limitRange: the limit to add on the left and on the right

    :return: array with matching positions
    '''

    return data[np.argwhere(np.logical_and(data <= limitMax, data >= limitMin))]


def excludeFromComparing(data, excludeRegions):
    ''' excludeRegions: list of lists E.G. [['start','stop'],  '...', ['start','stop']]'''
    ll = []
    for region in excludeRegions:
        if not region:
            return data
        if region:
            start, stop = region
            ll.append(data[np.argwhere(np.logical_and(data <= start, data >= stop))])
    if ll:
        ll = np.concatenate(ll, axis=0)
        data = [j for j in data if j not in ll]
        return np.array(data)


def matchPeaks(reference, spectrumB, limitRange, refPeakListIndex=0, ):
    '''
    spectrum object type CCPN. Assumes it has a peaklist and peaks object
    :param reference: the reference spectrum object
    :param spectrumB: the spectrum object to match against the reference
    :param limitRange: ppm range where to find a matching peak
    :return:Tuple of reference Peak, target Peak, position of match
    '''

    allMatches = []
    if len(reference.peakLists) > refPeakListIndex:
        referencePeakPositions = np.array([peak.position[0] for peak in reference.peakLists[refPeakListIndex].peaks if peak.position])
        for peakB in spectrumB.peakLists[refPeakListIndex].peaks:
            peakBpos = peakB.position[0]
            matches = matchingPosition(referencePeakPositions, peakBpos + limitRange, peakBpos - limitRange)
            referencePeaks = [peak for peak in reference.peakLists[refPeakListIndex].peaks if peak.position[0] in matches]
            if referencePeaks:
                allMatches.append((referencePeaks[0], peakB, matches))

    return allMatches




class _match1D(object):
    referencePeak = None
    matchedPeak = None
    similarity = None
    deltaShift = None
    shiftedOverTolerance = False
    matchingTolerance = None

def _setMatchedFlag(peaks, matchedFlag, flagValue=False):
    [setattr(peak, matchedFlag, flagValue) for peak in peaks]

def _isMatched(peak, matchedFlag):
    getattr(peak, matchedFlag, False)

def matchPeaks_(reference, target, limitRange=0.01, maxLimitRange=2.00, refPeakListIndex=-1, targetPeakListIndex=-1 ):

    limit = limitRange
    maxLimit = maxLimitRange
    steps= 0
    matchedFlag = '_matched'
    oldStyleMatches = []
    allMatchesObjs = []

    xReference, yReference = reference.positions, reference.intensities
    xTarget, yTarget = target.positions, target.intensities

    if len(reference.peakLists) > refPeakListIndex and len(reference.peakLists)>0:
        if len(target.peakLists) > targetPeakListIndex and len(target.peakLists) > 0:
            # _setMatchedFlag(target.peakLists[targetPeakListIndex].peaks,matchedFlag=matchedFlag, flagValue=False)
            _setMatchedFlag(reference.peakLists[refPeakListIndex].peaks,matchedFlag=matchedFlag, flagValue=False)
            referencePeaks = reference.peakLists[refPeakListIndex].peaks
            targetPeaks = target.peakLists[targetPeakListIndex].peaks
            peakCount = [i for i in range(len(referencePeaks))]
            while limit < maxLimit:
                for i, referencePeak in enumerate(referencePeaks):
                    matchObj = _match1D()
                    referencePosition = referencePeak.position[0]
                    matchedTargetPeaks = []
                    deltaShifts = []
                    similarities = []
                    if not _isMatched(referencePeak, matchedFlag):
                        for targetPeak in targetPeaks:
                            # setattr(targetPeak, matchedFlag, False)
                            targetPeakPosition = targetPeak.position[0]
                            deltaShift = referencePosition - targetPeakPosition
                            if abs(deltaShift) < limit:
                                xROIref, yROIref = _1Dregions(xReference, yReference, referencePosition, limitRange)
                                xROItarget, yROItarget = _1Dregions(xTarget, yTarget, targetPeakPosition, limitRange)
                                similarity = correlateProfiles(yROIref, yROItarget, engine='spearmanr')[0]
                                matchedTargetPeaks.append(targetPeak)
                                deltaShifts.append(deltaShift)
                                similarities.append(similarity)

                        absShiftsArray = np.array([abs(i) for i in deltaShifts])
                        if len(absShiftsArray)>0:  # get the closest match
                            minIdx = absShiftsArray.argmin()
                            closestTargetMatch = matchedTargetPeaks[minIdx]
                            setattr(closestTargetMatch, matchedFlag, True)
                            matchObj.referencePeak = referencePeak
                            matchObj.matchedPeak = closestTargetMatch
                            matchObj.deltaShift = deltaShifts[minIdx]
                            matchObj.similarity = similarities[minIdx]
                            allMatchesObjs.append(matchObj)
                            setattr(referencePeak, matchedFlag, True)
                            # setattr(targetPeak, matchedFlag, True)
                            oldStyleMatches.append([referencePeak, closestTargetMatch, [referencePeak.position]])
                            if len(peakCount)>0:
                                peakCount.pop(-1)
                                print('Reference Position %s matched to target at position %s. Similarities %s. DeltaShift %s.'
                                      %(matchObj.referencePeak.position[0] ,matchObj.matchedPeak.position[0], matchObj.similarity,  matchObj.deltaShift ))
                                print('Steps: %s' %steps)
                                continue

                limit += 0.01
                steps+=1

                if not peakCount:
                    break

    return oldStyleMatches

def matchHitToReference(spectrumHit, referenceSpectra, initialLimitRange=0.01, maxLimitRange = 2,
                        refPeakListIndex=-1, targetPeakListIndex=-1):
    '''

    :param targetHitSpectrum: spectrum calculated as hit (peak linewhidths changed compared to its control)
    :param referenceSpectra: list of reference spectra. Eg mixture or single reference spectrum
    :return: matches of the hit peak to the references
    '''

    hits = []
    if referenceSpectra:
        for referenceSpectrum in referenceSpectra:
            if len(referenceSpectrum.peakLists) > refPeakListIndex:
                matches = matchPeaks_(referenceSpectrum, spectrumHit,
                                      limitRange=initialLimitRange,
                                      maxLimitRange=maxLimitRange,
                                      refPeakListIndex=refPeakListIndex,
                                      targetPeakListIndex=targetPeakListIndex)
                hits.append(matches)
    return hits

def matchHitToReference_old(spectrumHit, referenceSpectra, limitRange=0.01, refPeakListIndex=0):
    '''

    :param targetHitSpectrum: spectrum calculated as hit (peak linewhidths changed compared to its control)
    :param referenceSpectra: list of reference spectra. Eg mixture or single reference spectrum
    :return: matches of the hit peak to the references
    '''

    hits = []
    if referenceSpectra:
        for referenceSpectrum in referenceSpectra:
            if len(referenceSpectrum.peakLists) > refPeakListIndex:
                matches = matchPeaks(reference=referenceSpectrum, spectrumB=spectrumHit, limitRange=limitRange,
                                     refPeakListIndex=refPeakListIndex)
                hits.append(matches)
    return hits