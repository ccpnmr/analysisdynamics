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
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchesObjects import PeakMatches1D, _newDSfromDF, _getUniqueID
from ccpn.AnalysisScreen.lib.experimentAnalysis.comparePeaks import simplePercentageChange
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

def _deleteMatchedFlag(peaks, matchedFlag):
    [delattr(peak, matchedFlag) for peak in peaks if hasattr(peak, matchedFlag)]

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
                                print('Reference %s Position %s matched to target at position %s. Similarities %s. DeltaShift %s.'
                                      %(referencePeak.pid, matchObj.referencePeak.position[0] ,matchObj.matchedPeak.position[0], matchObj.similarity,  matchObj.deltaShift ))
                                print('Steps: %s' %steps)
                                continue

                limit += 0.01
                steps+=1

                if not peakCount:
                    break
            _deleteMatchedFlag(reference.peakLists[refPeakListIndex].peaks, matchedFlag=matchedFlag)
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

# new Matching style
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchesObjects import PeakMatches1D
import ccpn.AnalysisScreen.lib.experimentAnalysis.MatchingVariables.MatchingVariables_301 as mv

def _compareTwoPeaksLineShape(referencePeak, targetPeak, limitRefPeak=0.01, limTargetPeak=0.01, engine='spearmanr'):
    similarity = 0
    xReference, yReference = referencePeak.peakList.spectrum.positions, referencePeak.peakList.spectrum.intensities
    xTarget, yTarget = targetPeak.peakList.spectrum.positions, targetPeak.peakList.spectrum.intensities
    xROIref, yROIref = _1Dregions(xReference, yReference, referencePeak.position[0], limitRefPeak)
    xROItarget, yROItarget = _1Dregions(xTarget, yTarget, targetPeak.position[0], limTargetPeak)
    similarity, *rest = correlateProfiles(yROIref, yROItarget, engine=engine)
    return similarity


def matchReferenceToTarget(reference, target,
                           limitRange=0.01, maxLimitRange=2.00, step=0.01,
                           matchTargetOnlyOnce=False, matchingEngine= 'ClosestChemicalShift',
                           refPeakListIndex=-1, targetPeakListIndex=-1):

    '''
    for each peak in the selected peakList of the reference spectrum find a matching peak in a target spectrum selected peakList.
    Keeps iterating through the reference peaks until a match for each is found in the target spectrum.
    Starts searching within the limitRange (tolerance), if not found within this limit, then the peak is flagged as shifted.
    The loop will continue adding one extra step to the initial limitRange and restart the loop until all peaks are matched or
    reached the maxlimitRange.

    :param reference: ccpn obj. spectrum
    :param target: ccpn obj. spectrum
    :param limitRange: float. in ppm. Initial limit range where to find matching peaks,
                       if not found, that peak is flagged as shifted.
    :param maxLimitRange: float. in ppm. Max limit of search for a shifted peak.
    :param step: float. in ppm. each additional step before reaching the maxLimitRange.
    :param matchTargetOnlyOnce: bool. Disabled dangerous behaviour and needs more testing.
                        Consider a Match only if the target peak was not previously
                        matched to another reference peak (in the same peakList).
                        Default: False
                        Warning. Use True only if you don't expect 'shoulder peaks' or
                        a reference multiplet matching one single broadened target peak.
    :param matchingEngine: str one of 'ClosestChemicalShift', 'LineShapeSimilarity'.
                        LineShapeSimilarity needs more testing.
                        Default: ClosestChemicalShift
    :param refPeakListIndex: int. peakList index for the reference spectrum . used as peaks source
    :param targetPeakListIndex: int. peakList index for the target spectrum

    :return: PeakMatches1D dataFrame object.
            Rows: reference's peak matches;
            Columns: different properties as defined in PeakMatches1D dataFrame object.
            1 row: 1 Reference Peak. Index Reference peak PID

    '''
    limit = limitRange
    maxLimit = maxLimitRange
    steps = 0
    matchedFlag = '_matched'

    peakMatches1D = PeakMatches1D()


    if len(reference.peakLists) > refPeakListIndex and len(reference.peakLists)>0:
        if len(target.peakLists) > targetPeakListIndex and len(target.peakLists) > 0:
            # start of the process
            referencePeaks = reference.peakLists[refPeakListIndex].peaks
            targetPeaks = target.peakLists[targetPeakListIndex].peaks
            _setMatchedFlag(referencePeaks, matchedFlag=matchedFlag, flagValue=False)
            _setMatchedFlag(targetPeaks, matchedFlag=matchedFlag, flagValue=False)
            # Add all rows to the DF from the reference peaks Pids.
            # peakMatches1D._setIndexFromPids(referencePeaks)
            peakCount = [i for i in range(len(referencePeaks))]
            while limit < maxLimit:
                for i, referencePeak in enumerate(referencePeaks):
                    referencePosition = referencePeak.position[0]
                    matchedTargetPeaks = []
                    deltaShifts = []
                    similarities = []
                    if not getattr(referencePeak, matchedFlag, False):
                        for targetPeak in targetPeaks:
                            targetPeakPosition = targetPeak.position[0]
                            deltaShift = referencePosition - targetPeakPosition
                            if abs(deltaShift) < limit:
                                # if matchTargetOnlyOnce: # --> uncomment this block to enable matchOnlyOnce
                                #     if getattr(targetPeak, matchedFlag, False): # there is already a match for this target peak
                                #         print('Already matched', targetPeak.position[0])
                                #         continue
                                # experimental. Needs better way of defining limit (half linewidth) of a peak.
                                similarity = _compareTwoPeaksLineShape(referencePeak, targetPeak, limitRefPeak=0.01,
                                                                       limTargetPeak=0.01, engine='spearmanr')
                                matchedTargetPeaks.append(targetPeak)
                                deltaShifts.append(deltaShift)
                                similarities.append(similarity)

                        absShiftsArray = np.array([abs(i) for i in deltaShifts])
                        if len(absShiftsArray)>0:
                            idx = absShiftsArray.argmin() # get the closest match index
                            if matchingEngine == 'LineShapeSimilarity':
                                absSimilaritiesArray = np.array([abs(i) for i in similarities])
                                idx = absSimilaritiesArray.argmax()  # get the highest similarities index

                            # get a new row from df and start to build a df
                            peakRow = peakMatches1D.getRowTemplate()
                            bestTargetMatch = matchedTargetPeaks[idx]
                            setattr(bestTargetMatch, matchedFlag, True)
                            setattr(referencePeak, matchedFlag, True) # set flags so in next iteration is skipped
                            # fill dataFrame
                            peakRow[mv.Target_PeakPid] = bestTargetMatch.pid # this is used to merge with the control/target dataframe
                            peakRow[mv.Reference_Pid] = referencePeak.peakList.spectrum.pid
                            peakRow[mv.Reference_PeakListPid] = referencePeak.peakList.pid
                            peakRow[mv.Reference_PeakPid] = referencePeak.pid
                            peakRow[mv.Reference_PeakPosition] = referencePeak.position[0]
                            peakRow[mv.Target_PeakPosition] = bestTargetMatch.position[0]
                            peakRow[mv.Reference_PeakDeltaShift] = round(deltaShifts[idx],3)
                            peakRow[mv.Reference_PeakAbsDeltaShift] = round(abs(deltaShifts[idx]), 3)
                            peakRow[mv.Reference_MatchScore] = None # check score for assignment
                            peakRow[mv.Reference_PeakIsConfirmed] = False
                            peakRow[mv.Reference_Similarity] = round(similarities[idx],3)
                            peakRow[mv.Reference_ShiftedOverTolerance] = abs(deltaShifts[idx])>limitRange
                            peakRow[mv.Reference_Colour] = referencePeak.peakList.spectrum.sliceColour
                            peakMatches1D.loc[_getUniqueID()] = peakRow
                            if len(peakCount)>0: # peaks are being matched so step down looping through the reference peaks. Only loop the non matched ones.
                                peakCount.pop(-1)
                                continue

                limit += step # set an extra iteration step if needed
                steps+=1

                if not peakCount:
                    break
            _deleteMatchedFlag(referencePeaks, matchedFlag=matchedFlag)
            _deleteMatchedFlag(targetPeaks, matchedFlag=matchedFlag)

    return peakMatches1D

def _updateDFRow(df, controlPeak, targetPeak, referencePeak, deltaShift, limitRange):
    pdRow = df.getRowTemplate()
    pdRow[mv.Reference_Pid] = referencePeak.peakList.spectrum.pid
    pdRow[mv.Reference_PeakListPid] = referencePeak.peakList.pid
    pdRow[mv.Reference_PeakPid] = referencePeak.pid
    pdRow[mv.Reference_PeakPosition] = referencePeak.position[0]
    pdRow[mv.Reference_PeakDeltaShift] = round(deltaShift, 3)
    pdRow[mv.Reference_PeakAbsDeltaShift] = round(abs(deltaShift), 3)
    pdRow[mv.Reference_MatchScore] = None  # check score for assignment
    pdRow[mv.Reference_PeakIsConfirmed] = False
    pdRow[mv.Reference_ShiftedOverTolerance] = abs(deltaShift) > limitRange
    pdRow[mv.Reference_Colour] = referencePeak.peakList.spectrum.sliceColour

    targetSpectrum = targetPeak.peakList.spectrum
    if controlPeak:
        pdRow[mv.Control_Pid] = controlPeak.peakList.spectrum.pid
        pdRow[mv.Control_PeakPid] = controlPeak.pid
        pdRow[mv.Control_PeakPosition] = controlPeak.position[0]
        pdRow[mv.Control_PeakHeight] = controlPeak.height
        pdRow[mv.Control_PeakLw] = controlPeak.lineWidths[0]
        pdRow[mv.Control_PeakVolume] = controlPeak.volume
        pdRow[mv.Control_Colour] = controlPeak.peakList.spectrum.sliceColour

    pdRow[mv.Target_Pid] = targetSpectrum.pid
    pdRow[mv.Target_PeakPid] = targetPeak.pid
    pdRow[mv.Target_PeakPosition] = targetPeak.position[0]
    pdRow[mv.Target_PeakHeight] = targetPeak.height
    pdRow[mv.Target_PeakLw] = targetPeak.lineWidths[0]
    pdRow[mv.Target_PeakVolume] = targetPeak.volume
    pdRow[mv.Target_PeakListPid] = targetPeak.peakList.pid
    pdRow[mv.Target_Colour] = targetSpectrum.sliceColour

    pdRow[mv.SpectrumHit_Name] = targetSpectrum.name  # spectrumHit Info ( from targetSpectrum)
    pdRow[mv.ExperimentType_Name] = targetSpectrum.experimentType
    if targetSpectrum.sample:
        pdRow[mv.Sample_Name] = targetSpectrum.sample.name
    pdRow[mv.SpectrumHit_PeakScore] = simplePercentageChange(controlPeak.height, targetPeak.height)
    _id = _getUniqueID()
    pdRow[mv._ID] = _id
    df.loc[_id] = pdRow  # add row to df
    
def matchReferenceToTargetPeak(df, reference, targetPeak, controlPeak=None,
                           limitRange=0.01, maxLimitRange=2.00, step=0.01,
                           matchTargetOnlyOnce=False, refPeakListIndex=-1):
    '''
    '''
    
    limit = limitRange
    maxLimit = maxLimitRange
    steps = 0
    matchedFlag = '_matched'

    if len(reference.peakLists) > refPeakListIndex and len(reference.peakLists)>0:
        # start of the process
        referencePeaks = reference.peakLists[refPeakListIndex].peaks
        _setMatchedFlag(referencePeaks, matchedFlag=matchedFlag, flagValue=False)
        _setMatchedFlag([targetPeak], matchedFlag=matchedFlag, flagValue=False)
        # Add all rows to the DF from the reference peaks Pids.
        
        peakCount = [i for i in range(len(referencePeaks))]
        while limit < maxLimit:
            for i, referencePeak in enumerate(referencePeaks):
                referencePosition = referencePeak.position[0]

                if not getattr(referencePeak, matchedFlag, False):
                    targetPeakPosition = targetPeak.position[0]
                    deltaShift = referencePosition - targetPeakPosition
                    if abs(deltaShift) < limit:
                        # found the match
                        setattr(targetPeak, matchedFlag, True)
                        setattr(referencePeak, matchedFlag, True) # set flags so in next iteration is skipped
                        # fill dataFrame
                        _updateDFRow(df, controlPeak, targetPeak, referencePeak, deltaShift, limitRange)
                        if len(peakCount)>0: # peaks are being matched so step down looping through the reference peaks. Only loop the non matched ones.
                            peakCount.pop(-1)
                            continue

            limit += step # set an extra iteration step if needed
            steps+=1

            if not peakCount:
                break
        print('%s Unmatched reference peaks: %s' %(targetPeak.pid, sum([getattr(referencePeak, matchedFlag, False) for referencePeak in referencePeaks])))

        _deleteMatchedFlag(referencePeaks, matchedFlag=matchedFlag)
        _deleteMatchedFlag([targetPeak], matchedFlag=matchedFlag)


    return df
