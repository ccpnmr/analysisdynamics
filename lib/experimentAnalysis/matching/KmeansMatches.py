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
__dateModified__ = "$dateModified: 2020-08-7 09:32:25 +0000 (Fri, August 7, 2020) $"
__version__ = "$Revision: 3.0.1 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2020-08-7 09:30:25 +0000 (Fri, August 7, 2020) $"
#=========================================================================================
# Start of code
#=========================================================================================

from sklearn.cluster import KMeans
import numpy as np
import matplotlib.pyplot as plt

def computeKMeans(points, **kwargs):
    kmeans = KMeans(**kwargs)
    kmeans.fit(points)
    fitPrediction = kmeans.fit_predict(points)
    return fitPrediction

def _prepareArrays(data):
    '''
    :param data: list of 1D arrays, to be concatenated
    :return: a 2D array, original arrays merged in one flat array, stacked with a ones array.
    '''
    points = np.concatenate(data)
    points1 = np.ones(points.shape)
    return np.stack([points, points1], axis=1)

def _getClusters(fittedData, originalData):
    '''
    :param fittedData:  array after computing Kmeans
    :param originalData: the original nd array used as input for the fitting
    :return: a list of arrays containing the  predicted clusters
    '''
    clusters = []
    for i, j in enumerate(fittedData):
        cluster = originalData[fittedData == i, 0]
        if len(cluster)>0:
            clusters.append(cluster)
    return clusters


################################################################
########################## Testing #############################
################################################################


def _data1():
    d1 = np.array([1.02, 2.7, 3.01, 5.07])
    d2 = np.array([2.78, 5.05, 3.07, 1.05])
    return d1, d2

def _data2():
    d1 = np.array([1.02, 2.7, 3.051, 5.57])
    d2 = np.array([1.05, 2.67, 3.01, 5.67])
    d3 = np.array([1.00, 2.75, 3.11, 5.47])
    return d1, d2, d3

def _data3():
    d1 = np.array([1.02, 2.7, 3.01, 5.07])
    d2 = np.array([1.05, 2.75, 3.03])
    return d1, d2

def _data4():
    # from Christian 
    a = np.array([1.5, 1.8, 3.5, 4.5, ])
    b = np.array([1.2, 2.1, 3.3, 4.3, 5.0])
    return a, b

def _data5():
    a = np.array([-57.71333694, -58.05620193, -59.7235527, -60.28333282,
                  -60.8321228, -60.88710022, -61.19198227, -61.49086761,
                  -61.89270782, -62.07164001, -62.31354523, -62.3735199,
                  -62.42850113, -62.4824791, -62.52046204, -62.53346252,
                  -62.65041351, -62.67640686, -62.80735397, -62.89831543,
                  -63.34514618, -64.19680786, -64.86655426, -65.86816406,
                  -67.16165924, -67.92835999, -69.68467712, -70.43238831,
                  -71.40400696, -72.37463379, -73.91603088, -75.44743347,
                  -75.44743347, -77.53462219, -78.84410858, -79.13699341,
                  -85.26660919])
    b = np.array([-57.71933365, -58.05420303, -59.72655487, -60.26434326,
                  -60.83712006, -61.19098282, -61.47787094, -61.68978882,
                  -61.89570618, -62.1046257, -62.22757721, -62.30554962,
                  -62.3735199, -62.41950226, -62.48048019, -62.52646255,
                  -62.54045868, -62.65840912, -62.83334351, -63.33014679,
                  -64.20980835, -64.86355591, -65.86016846, -67.1496582,
                  -67.93735504, -69.67768097, -70.42138672, -71.41300201,
                  -72.37962341, -73.91403198, -77.53961945, -78.85710144,
                  -85.25761414])
    return a,b

def _plotClusters(fittedData, originalData):
    for i, j in enumerate(fittedData):
        plt.scatter(originalData[fittedData ==i,0], originalData[fittedData == i,1],
                    marker ='o', s=100)
    plt.show()

def testCluster(arrays1D, n_clusters, plot=True):
    points = _prepareArrays(arrays1D)
    ykmeans = computeKMeans(points, n_clusters=n_clusters, max_iter=1000)
    clusters = _getClusters(ykmeans, points)
    print('Clusters found: ',clusters)
    if plot:
        _plotClusters(ykmeans, points)

def _guessClusterCount(data):
    return int(np.max([len(a) for a in data]))


if __name__ == '__main__':
    # test 1
    # data1 = _data1()
    # testCluster(data1, _guessClusterCount(data1))
    # # test 2
    # data2 = _data2()
    # testCluster(data2, _guessClusterCount(data2))
    # test 3
    # data3 = _data3()
    # testCluster(data3, _guessClusterCount(data3))
    # # test 4
    # data4 = _data4()
    # testCluster(data4, _guessClusterCount(data4))
    # test 5
    data5 = _data5()
    testCluster(data5, _guessClusterCount(data5))

# if True:
#     from ccpn.AnalysisScreen.lib.experimentAnalysis.NewHit import _getReferencesFromSample
#
#     controlSpectrumGroup = project.spectrumGroups[1]
#     targetSpectrumGroup = project.spectrumGroups[2]
#     referencePeak = current.peak
#
#     referencePeakListInd = rIndx =  -1
#
#     for controlSpectrum, targetSpectrum in zip(controlSpectrumGroup.spectra, targetSpectrumGroup.spectra):
#         references = _getReferencesFromSample(targetSpectrum)
#         referencesPeaks = [p for reference in references for p in reference.peakLists[rIndx].peaks]  # all peaks in all references for the mixture
#         referencesPeaks.sort(key=lambda x: x.position, reverse=True)
#         referencesPeakPositions = rp =  np.array([p.position[0] for p in referencesPeaks])
#         #--
#         targetPeakList = targetSpectrum.peakLists[rIndx]
#         targetPeaks = targetPeakList.peaks
#         targetPeaks.sort(key=lambda x: x.position, reverse=True)
#         targetPeakPositions = tp = np.array([p.position[0] for p in targetPeaks])
#         #--
#         controlPeakList = controlSpectrum.peakLists[rIndx]
#         controlPeaks = controlPeakList.peaks
#         controlPeaks.sort(key=lambda x: x.position, reverse=True)
#         controlPeakPositions = cp = np.array([p.position[0] for p in controlPeaks])
#         # find clusters
#         peaks = [referencesPeaks, targetPeaks, controlPeaks]
#         peaksConcat =  _prepareArrays(peaks)
#         points =  _prepareArrays([rp, tp, cp])
#         y_km = computeKMeans(points, n_clusters=tp.shape[0], max_iter=10000)
#
#         peakClusters = _getClusters(y_km, peaksConcat)
#         seenControlPeaks = []
#         seenTargetPeaks = []
#         for peakCluster in peakClusters:
#             cPeaks, tPeaks, rPeaks = [], [], []
#             for peak in peakCluster:
#                 if peak.peakList.spectrum == controlSpectrum:
#                     cPeaks.append(peak)
#                 elif peak.peakList.spectrum == targetSpectrum:
#                     tPeaks.append(peak)
#                 else:
#                     rPeaks.append(peak)
#
#             if len(cPeaks) == len(rPeaks) == 1:
#
#                 print('controls', cPeaks)
#                 print('tPeaks', tPeaks)
#                 print('rPeaks', rPeaks)
#                 # testingDataCLS_X = _buildData(rPeaks[0], cPeaks[0], tPeaks[0], referencesPeakPositions, targetPeakPositions)
#                 # current.peaks = rPeaks[0], cPeaks[0], tPeaks[0]
#             else:
#                 if len(cPeaks) != len(tPeaks):
#                     print('something wrong',cPeaks, tPeaks)
#         _plotClusters(y_km, points)
#
#
