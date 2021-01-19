#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2021-01-19 15:43:51 +0000 (Tue, January 19, 2021) $"
__version__ = "$Revision: 3.0.3 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2020-05-15 09:30:25 +0000 (Fri, May 15, 2020) $"
#=========================================================================================
# Start of code
#=========================================================================================

"""
load spectra
read excel chemicalshiftlist.
add and assign reference peaks from excel
add substances, samples, sampleComponents 
"""
from ccpn.core.lib.ContextManagers import undoBlock, undoBlockWithoutSideBar, notificationEchoBlocking
from tqdm import tqdm
from ccpn.core.lib.peakUtils import _1DregionsFromLimits, _getAdjacentPeakPositions1D, simple1DPeakPicker, find_nearest
from collections import defaultdict
import numpy as np
import pandas as pd
from ccpn.util.ExcelReader import SAMPLE_NAME, SUBSTANCE_NAME, \
    ChemicalShift, ChemicalShiftLabel, ChemicalShiftAnnotation, \
    ChemicalShiftComment, ChemicalShiftMerit, TimeStamp, Valid, Salt, Other, SUBSTANCE
import math
import glob
from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _getReferencesFromSample
from ccpn.util.Logging import getLogger
import time
import re

### CF3
pathCF3 = '/Users/luca/Desktop/PhD/data/novartis/latest_timeXreferenceMixtures_2020-11-25/'
inFileCF3 = 'ScreeningShiftList_CF3.xlsx'
spectraPathCF3 = '/Users/luca/Desktop/PhD/data/novartis/time0Mixtures_working/Refmix_CF3_hdf5/'
timeXSpectraCF3 = '/Users/luca/Desktop/PhD/data/novartis/latest_timeXreferenceMixtures_2020-11-25/REF_CF3_0ms_Nov20/'

### CFCF2
pathCFCF2 = '/Users/luca/Desktop/PhD/data/novartis/latest_timeXreferenceMixtures_2020-11-25/'
inFileCFCF2 = 'LEF4000_CFCF2-cmplx.xlsx'
spectraPathCFCF2 = '/Users/luca/Desktop/PhD/data/novartis/time0Mixtures_working/Refmix_CFCF2_hdf5/'
timeXSpectraCFCF2 = '/Users/luca/Desktop/PhD/data/novartis/latest_timeXreferenceMixtures_2020-11-25/REF_CFCF2_0ms_Nov20/'

path = pathCFCF2
inFile = inFileCFCF2
spectraPath = spectraPathCFCF2
timeXSpectra = timeXSpectraCFCF2

def atoi(text):
    return int(text) if text.isdigit() else text

def naturalKeys(obj):
    text = obj.name
    return [atoi(c) for c in re.split(r'(\d+)', text) ]

def _fitBins(y, bins):
    # fit a gauss curve over the bins
    mu = np.mean(y)
    sigma = np.std(y)
    fittedCurve = 1 / (sigma * np.sqrt(2 * np.pi)) * np.exp(-(bins - mu) ** 2 / (2 * sigma ** 2))
    return fittedCurve

def _getBins(y, binCount=None):
    """
    :param y:
    :return:
    ### plot example:
    # import matplotlib.pyplot as plt  # to plot
    # plt.hist(y, bins=int(len(y)/2), density=True)
    # plt.plot(edges, fittedCurve, linewidth=2, color='r')
    # plt.show()
    """
    from scipy.stats import binned_statistic
    binCount = binCount or int(len(y)/2)
    statistics, edges, binNumbers = binned_statistic(y, y, bins=binCount, statistic='mean')
    mostCommonBinNumber = np.argmax(np.bincount(binNumbers))
    highestValues = y[binNumbers==mostCommonBinNumber] # values corresponding to most frequent binNumber
    fittedCurve = _fitBins(y, edges)
    fittedCurveExtremum = edges[np.argmax(fittedCurve)] # value at the Extremum of the fitted curve
    return statistics, edges, binNumbers, fittedCurve, mostCommonBinNumber, highestValues, fittedCurveExtremum



def _get1DClosestExtremum(peak, maximumLimit=0.1, useAdjacientPeaksAsLimits=False, doNeg=True, figOfMeritLimit=1):
    from ccpn.core.lib.SpectrumLib import estimateNoiseLevel1D
    from ccpn.util.Logging import getLogger
    spectrum = peak.peakList.spectrum
    x = spectrum.positions
    y = spectrum.intensities
    position, height  = peak.position, peak.height

    if peak.figureOfMerit < figOfMeritLimit:
        height = peak.peakList.spectrum.getIntensity(peak.position)
        return position, height

    if useAdjacientPeaksAsLimits: #  a left # b right limit
        a, b = _getAdjacentPeakPositions1D(peak)
        if not a: # could not find adjacient peaks if the snapping peak is the first or last
            if peak.position[0] > 0: #it's positive
                a = peak.position[0] - maximumLimit
            else:
                a = peak.position[0] + maximumLimit
        if not b:
            if peak.position[0] > 0: # it's positive
                b = peak.position[0] + maximumLimit
            else:
                b = peak.position[0] - maximumLimit
    else:
        a, b = peak.position[0] - maximumLimit, peak.position[0] + maximumLimit

    # refind maxima
    noiseLevel = spectrum.noiseLevel
    minNoiseLevel = spectrum.negativeNoiseLevel
    if not noiseLevel:  # estimate as you can from the spectrum
        # noiseLevel, minNoiseLevel = estimateNoiseLevel1D(y)
        spectrum.noiseLevel, spectrum.negativeNoiseLevel = noiseLevel, minNoiseLevel = estimateNoiseLevel1D(y)

    x_filtered, y_filtered = _1DregionsFromLimits(x, y, [a, b])
    maxValues, minValues = simple1DPeakPicker(y_filtered, x_filtered, noiseLevel, negDelta=minNoiseLevel,
                                              negative=doNeg)
    allValues = maxValues + minValues

    if len(allValues) > 0:
        allValues = np.array(allValues)
        positions = allValues[:, 0]
        heights = allValues[:, 1]
        nearestPosition = find_nearest(positions, peak.position[0])
        nearestHeight = heights[positions == nearestPosition]
        if useAdjacientPeaksAsLimits:
            if a == nearestPosition or b == nearestPosition:  # avoid snapping to an existing peak, as it might be a wrong snap.
                height = peak.peakList.spectrum.getIntensity(peak.position)
            # elif abs(nearestPosition) > abs(peak.position[0] + maximumLimit):  # avoid snapping on the noise if not maximum found
            #
            #     # peak.height = peak.peakList.spectrum.getIntensity(peak.position)
            #     print('#####', peak.pid,)
            #     print('nearestPosition', nearestPosition, 'abs(peak.position[0] + maximumLimit)', abs(peak.position[0] + maximumLimit))
            else:
                position = [float(nearestPosition), ]
                height = nearestHeight[0]
        else:
            position = [float(nearestPosition), ]
            height = nearestHeight[0]

    else:
        height = peak.peakList.spectrum.getIntensity(peak.position)

    return position, height

def snap1DPeaksAndRereferenceSpectrum(peaks, maximumLimit=0.1, useAdjacientPeaksAsLimits=False,
                                    doNeg=True, figOfMeritLimit=1, spectrum=None):

    if not spectrum:
        spectrum = peaks[0].peakList.spectrum
    peaks.sort(key=lambda x: x.position[0], reverse=False)  # reorder peaks by position
    oPositions, oHeights = [x.position for x in peaks], [x.height for x in peaks]
    nPositions, nHeights = [], []
    for peak in peaks:
        if peak is not None:
            position, height = _get1DClosestExtremum(peak, maximumLimit=maximumLimit,
                                                     useAdjacientPeaksAsLimits=useAdjacientPeaksAsLimits, doNeg=doNeg,
                                                     figOfMeritLimit=figOfMeritLimit)
            nPositions.append(position)
            nHeights.append(height)
    deltas = np.array(nPositions) - np.array(oPositions)
    deltas = deltas.flatten()
    stats, edges, binNumbers, fittedCurve, mostCommonBinNumber, highestValues, fittedCurveExtremum = _getBins(deltas)
    shift = max(highestValues)
    spectrum.referenceValues = [spectrum.referenceValues[0] - shift]
    spectrum.positions = spectrum.positions - shift
    for peak in peaks:
        if peak is not None:
            peak.position = [peak.position[0] + shift,]
            position, height = _get1DClosestExtremum(peak, maximumLimit=maximumLimit,
                                                     useAdjacientPeaksAsLimits=useAdjacientPeaksAsLimits, doNeg=doNeg,
                                                     figOfMeritLimit=figOfMeritLimit)
            peak.position = position
            peak.height = height
    return shift

def _snap1DPeakToClosestExtremum(peak, maximumLimit=0.1, doNeg=True, figOfMeritLimit=1):
    '''
    It snaps a peak to its closest extremum, that can be considered as a peak.
    it uses adjacent peak positions as boundaries. However if no adjacent peaks then uses the maximumlimits.
    Uses peak
    :param peak: obj peak
    :param maximumLimit: maximum tolerance left or right from the peak position (ppm)
    '''
    position, height = _get1DClosestExtremum(peak, maximumLimit, doNeg=doNeg, figOfMeritLimit=figOfMeritLimit)
    with undoBlockWithoutSideBar():
        with notificationEchoBlocking():
            peak.position = position
            peak.height = height

st = time.time()
# load data
getLogger().info('Loading spectra')
with undoBlockWithoutSideBar():
    with notificationEchoBlocking():
        paths = glob.iglob('%s*.hdf5'%spectraPath)
        for filepath in list(paths):
            sp = project.loadData(filepath)

sheetName = 'Sheet1'
CF2 = 'CF2'
CF3 = 'CF3'
CF = CF2
df = pd.read_excel(path+inFile, sheet_name=sheetName)

# td = df.groupby(SAMPLE_NAME).agg(lambda x: list(x))
refes = set()
mxs = set()
with undoBlockWithoutSideBar():
    with notificationEchoBlocking():
        for i, sp in enumerate(project.spectra):
            getLogger().info('Processing item: %s of %s'% (str(i), len(project.spectra)))

            for ix, row in df.iterrows():
                substanceName = row['substanceName']
                # sc.substance = su
                if sp.name == substanceName:
                    su = project.fetchSubstance(substanceName)
                    sp.noiseLevel, sp.negativeNoiseLevel = 2e7, -2e7
                    if len(su.referenceSpectra) == 0:
                        su.referenceSpectra = (sp,)
                    refes.add(sp)
                    peakList = sp.peakLists[-1]
                    cs, annotation, comment, merit =  row[ChemicalShift], row[ChemicalShiftAnnotation], row[ChemicalShiftComment], row[ChemicalShiftMerit]
                    if float(merit)>0:
                        annotation =  str(annotation)+'_'+CF
                    else:
                        # if -74.47 <= float(cs) -74.43:
                        if -75.51 <= float(cs) <= - 75.41:
                            annotation =  str(annotation)+'_'+'TFA'
                        elif -119.56 <= float(cs) - 119.46:
                            annotation = str(annotation) + '_' + 'F-'
                        else:
                            annotation = str(annotation) + '_' + 'Imp'
                    peak = peakList.newPeak(ppmPositions = [float(cs)],
                                            height = 0.0,
                                            comment = str(comment),
                                            figureOfMerit = float(merit),
                                            annotation = str(annotation)
                                            )
                    _snap1DPeakToClosestExtremum(peak, maximumLimit=0.05, doNeg=False)
                    peakList.symbolColour = '#000000'
                    peakList.textColour = '#000000'
                    peakList.meritThreshold = 0.5
                    peakList.meritEnabled = True
                    peakList.meritColour = '#b7b7b7'
                    sp.sliceColour = '#FF0000'
                else:
                    saPrefix, saNum = sp.name.split('_')[0], sp.name.split('_')[-1]
                    sampleName = row['sampleName']

                    if str(saNum) == str(sampleName):
                        sa = project.fetchSample(sp.name)
                        # sc = sa._fetchSampleComponent(substanceName)
                    # if 'Refmix_0ms' in sp.name:
                    #     if sp not in mxs:
                        sp.noiseLevel, sp.negativeNoiseLevel = 2e7, -2e7
                        mxs.add(sp)
                        sp.sliceColour = '#0000FF'
                        sa.spectra= [sp]
with undoBlockWithoutSideBar():
    with notificationEchoBlocking():
        for ix, row in df.iterrows():
            substanceName = row['substanceName']
            sampleName = row['sampleName']
            # print('subs name', substanceName, sampleName)
            sa = project.fetchSample('Refmix_0ms_%s' %str(sampleName))
            sc = sa._fetchSampleComponent(substanceName)
            # if project.getByPid('SP:Refmix_0ms_%s' %str(sampleName)):
            #     print('sp:', project.getByPid('SP:Refmix_0ms_%s' %str(sampleName)))

refes = list(refes)
refes.sort(key=naturalKeys)
mxs = list(mxs)
mxs.sort(key=naturalKeys)
with undoBlockWithoutSideBar():
    with notificationEchoBlocking():
        project.newSpectrumGroup('Singletons', spectra=refes)
        controlSpectrumGroup = project.newSpectrumGroup('RefMixtures_t0', spectra=mxs)
        getLogger().info('Transfering peaks to mixtures')
        for controlSpectrum in controlSpectrumGroup.spectra:
            allPeaks = []
            references = _getReferencesFromSample(controlSpectrum)
            for spectrum in references:
                allPeaks += spectrum.peakLists[-1].peaks
            if len(controlSpectrum.peakLists) > 0:
                pl = controlSpectrum.peakLists[-1]
            else:
                pl = controlSpectrum.newPeakList()

            allPeaks.sort(key=lambda x: x.position[0], reverse=False)  # reorder peaks by position
            for peak in allPeaks:
                peak.copyTo(pl)
                pl.symbolColour = '#000000'
                pl.textColour = '#000000'
                pl.meritThreshold = 0.5
                pl.meritEnabled = True
                pl.meritColour = '#b7b7b7'
            if len(allPeaks)>0:
                snap1DPeaksAndRereferenceSpectrum(allPeaks, maximumLimit=0.05, doNeg=False, spectrum=controlSpectrum)

projectPeaks = list(project.peaks)
projectPeaks.sort(key=lambda x: x.position[0], reverse=False)  # reorder peaks by position

for peak in projectPeaks:
    _snap1DPeakToClosestExtremum(peak, maximumLimit=0.05, doNeg=False)

pls = []

for pl in project.peakLists:
    if len(pl.peaks) == 0:
        pls.append(pl)
getLogger().info('Deleting %s not needed peakLists' %len(pls))
project.deleteObjects(*pls)

toDeleteObj= []
for sp in project.spectra:
    if len(sp.peakLists)==0:
        toDeleteObj.append(sp)
getLogger().info('Deleting %s not needed spectra' %len(toDeleteObj))
project.deleteObjects(*toDeleteObj)

toDeleteObj= []
for sa in project.samples:
    if 'Refmix_240ms' in sa.name:
        toDeleteObj.append(sa)
    if 'Refmix_120ms' in sa.name:
        toDeleteObj.append(sa)
getLogger().info('Deleting duplicated %s samples' %len(toDeleteObj))
project.deleteObjects(*toDeleteObj)

#load time x

getLogger().info('Loading time0 spectra')
txSpectraObjs = []
with undoBlockWithoutSideBar():
    with notificationEchoBlocking():
        for filepath in glob.iglob('%s*.hdf5'%timeXSpectra):
            spx = project.loadData(filepath)[0]
            txSpectraObjs.append(spx)
            spx.sliceColour = '#FF00FF'
            spx.noiseLevel, spx.negativeNoiseLevel = 1.2e7, -1.2e7

txSpectraObjs = list(txSpectraObjs)
txSpectraObjs.sort(key=naturalKeys)
txsg = project.newSpectrumGroup('RefMix_tX', spectra=txSpectraObjs)

getLogger().info('Copying from time0 to timeX spectra')

with undoBlockWithoutSideBar():
    with notificationEchoBlocking():
        for sp0, spx in zip(mxs, txsg.spectra):
            # shouldbe the exact match 1:1
            if sa:
                if not sp0.isDeleted:
                    sa = sp0.sample
                    sa.spectra = [sp0, spx]
                    #copypl
                    pl = sp0.peakLists[-1]
                    spx.peakLists[0].delete()
                    spx.noiseLevel, spx.negativeNoiseLevel = 3.2e7, -3.2e7
                    npl = pl.copyTo(spx)
                    npl.symbolColour = '#000000'
                    npl.textColour = '#000000'
                    npl.meritThreshold = 0.5
                    npl.meritEnabled = True
                    npl.meritColour = '#b7b7b7'

                    snap1DPeaksAndRereferenceSpectrum(npl.peaks, maximumLimit=0.05, doNeg=False, spectrum=spx)

pls = []
for pl in project.peakLists:
    if len(pl.peaks) == 0:
        pls.append(pl)
project.deleteObjects(*pls)
ft = time.time()
print('Done in %s Secs' %str(ft-st))

from PyQt5 import QtGui, QtWidgets, QtCore
mainWindow.sideBar.setSortingEnabled(True)
mainWindow.sideBar.sortByColumn(0, QtCore.Qt.AscendingOrder)

#select a peak from the spectrum of interest)
# sp = current.peak.peakList.spectrum
# for peak in current.peaks:
#     if peak.signalToNoiseRatio <= 5:
#         print(peak)
#         peak.figureOfMerit = 0
#     else:
#         peak.figureOfMerit = 1
