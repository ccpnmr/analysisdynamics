
import numpy as np
from ccpn.core.lib.peakUtils import getSpectrumData



def _1Dregions(x,y, value, lim=0.01):
    # centre of position, peak position
    # lim in ppm where to look left and right
    referenceRegion = [value - lim, value + lim]
    point1, point2 = np.max(referenceRegion), np.min(referenceRegion)
    x_filtered = np.where((x <= point1) & (x >= point2))  # only the region of interest for the reference spectrum
    y_filtered = y[x_filtered]
    return x_filtered, y_filtered

def _snap1DPeaksToExtrema(peaks, limit=0.003):

    for peak in peaks: # peaks can be from diff peakLists
        if peak is not None:
            x = peak.peakList.spectrum.positions
            y = peak.peakList.spectrum.intensities
            x_filtered, y_filtered = _1Dregions(x,y, peak.position[0], lim=limit)
            if len(y_filtered)>0:
                idx = y_filtered.argmax()
                peakHeight = y_filtered[idx]
                peakPos = x[x_filtered[0][idx]] # ppm positions
                peak.height = float(peakHeight)
                peak.position = [float(peakPos),]

def find_nearest(array, value):
    array = np.asarray(array)
    idx = (np.abs(array - value)).argmin()
    return array[idx]



def _snapNDPeaksToExtrema(peaks, application):

    minDropFactor = application.preferences.general.peakDropFactor
    searchBoxMode = application.preferences.general.searchBoxMode
    searchBoxDoFit = application.preferences.general.searchBoxDoFit
    fitMethod = application.preferences.general.peakFittingMethod
    for peak in peaks:
        peak.snapToExtremum(halfBoxSearchWidth=4, halfBoxFitWidth=4,
                                            minDropFactor=minDropFactor, searchBoxMode=searchBoxMode,
                                            searchBoxDoFit=searchBoxDoFit, fitMethod=fitMethod)


