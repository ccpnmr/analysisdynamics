from matplotlib import pyplot as plt
import numpy as np
import time


###### Testing Examples #####

def data19F():
    """
    19F peak heights for reference and target peaks
    """
    tar = np.array([-57.71333694, -58.05620193, -59.7235527, -60.28333282,
                    -60.8321228, -60.88710022, -61.19198227, -61.49086761,
                    -61.89270782, -62.07164001, -62.31354523, -62.3735199,
                    -62.42850113, -62.4824791, -62.52046204, -62.53346252,
                    -62.65041351, -62.67640686, -62.80735397, -62.89831543,
                    -63.34514618, -64.19680786, -64.86655426, -65.86816406,
                    -67.16165924, -67.92835999, -69.68467712, -70.43238831,
                    -71.40400696, -72.37463379, -73.91603088, -75.44743347,
                    -75.44743347, -77.53462219, -78.84410858, -79.13699341,
                    -85.26660919])
    ref = np.array([-57.71933365, -58.05420303, -59.72655487, -60.26434326,
                    -60.83712006, -61.19098282, -61.47787094, -61.68978882,
                    -61.89570618, -62.1046257, -62.22757721, -62.30554962,
                    -62.3735199, -62.41950226, -62.48048019, -62.52646255,
                    -62.54045868, -62.65840912, -62.83334351, -63.33014679,
                    -64.20980835, -64.86355591, -65.86016846, -67.1496582,
                    -67.93735504, -69.67768097, -70.42138672, -71.41300201,
                    -72.37962341, -73.91403198, -77.53961945, -78.85710144,
                    -85.25761414])
    return ref, tar


def data1H():
    """
    1H peak heights for reference and target peaks
    """
    ref = np.array([7.75884914, 7.74471378, 7.29773903, 7.28360367, 7.1575737,
                    7.14441299, 7.13076496, 7.07276058, 7.05765009, 7.05375099,
                    7.04985142, 7.04643917, 6.82124615, 6.81685925, 6.80564833,
                    6.80174875, 7.70746422, 7.7050271, 7.69332886, 7.58804369,
                    7.57634497, 7.56318426, 7.54173756, 7.52906418, 7.5168786,
                    7.23303318, 7.21938515, 7.20622444, 7.01856327, 7.00442791,
                    6.4697156, 6.45655489, 6.94511795, 6.93098211, 6.90271139,
                    6.89881182, 6.88565111, 6.88175154, 6.87151575, 6.86712885,
                    7.42511892, 7.41049623, 7.39782286, 7.23453331, 7.2213726,
                    7.20869923, 7.20285034, 7.19017696, 7.65005159, 7.63689089,
                    7.51210833, 7.48383713, 7.43899345, 7.42632055, 7.41315985,
                    7.36490393, 7.35271835, 7.3405323, 7.2820406, 7.25376987,
                    6.58878899])
    tar = np.array([7.75939894, 7.74550867, 7.70737171, 7.69396877, 7.65022707,
                    7.6369462, 7.59222937, 7.57846117, 7.56627655, 7.54422331,
                    7.53252602, 7.51156902, 7.48317957, 7.44138718, 7.42774057,
                    7.41482496, 7.39788866, 7.3675499, 7.35524368, 7.34391212,
                    7.2984643, 7.28165007, 7.28165007, 7.25326061, 7.23595858,
                    7.22231245, 7.20878744, 7.15822268, 7.144454, 7.13092947,
                    7.07171345, 7.05124378, 7.0211482, 7.00664902, 6.94511795,
                    6.93049669, 6.90113258, 6.88346529, 6.8690877, 6.82156849,
                    6.80609417, 6.58433914, 6.47346115, 6.46042395, 7.20403576,
                    7.19124222])
    return ref, tar

def getStringData():
    abc = [i for i in 'abcdefgkifdsfss']
    cba = sorted(abc, reverse=True)
    ref = np.array(abc)
    tar = np.array(cba)
    return ref, tar


def _plotMatches(ref, tar, matchesPairs, title=''):
    for i, pair in enumerate(matchesPairs):
        plt.plot((pair[0], pair[1]), [0, 1])  #
    plt.plot(ref, [0] * len(ref), 'o', color='red', label='ref')
    plt.plot(tar, [1] * len(tar), '+', color='black', label='tar')
    plt.title(title)
    plt.legend()
    plt.show()


def _testNearestMatch(ref, tar, expType=''):
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingAlgorithms import NearestMatch

    mm = NearestMatch()
    matchedPairs = mm.getMatchingPair(ref, tar)
    _plotMatches(ref, tar, matchedPairs, title='Nearest Match  for Exp Type: %s' % expType)

def _testStringMatch(ref, tar, expType=''):
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingAlgorithms import StringMatch

    mm = StringMatch()
    matchedPairs = mm.getMatchingPair(ref, tar)
    _plotMatches(ref, tar, matchedPairs, title='String Match  for Exp Type: %s' % expType)

def _testMatAlign(ref, tar, expType=''):
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingAlgorithms import MatAlignMatch

    mm = MatAlignMatch()
    matchedPairs = mm.getMatchingPair(ref, tar)
    _plotMatches(ref, tar, matchedPairs, title='Matrix Match for Exp Type: %s' % expType)


def _testDTW(ref, tar, expType=''):
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingAlgorithms import DTWMatch

    mm = DTWMatch()
    matchedPairs = mm.getMatchingPair(ref, tar)
    _plotMatches(ref, tar, matchedPairs, title='DTW  Match for Exp Type: %s' % expType)


def _testKMeans(ref, tar, n_clusters=None, expType=''):
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingAlgorithms import KmeansMatch

    mm = KmeansMatch()
    matchedPairs = mm.getMatchingPair(ref, tar, n_clusters=n_clusters)
    _plotMatches(ref, tar, matchedPairs, title='KMeans  Match for Exp Type: %s' % expType)


def _testMultiPlot(ref, tar, title=''):
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingAlgorithms import NearestMatch, MatAlignMatch, DTWMatch, KmeansMatch

    algs = [
        NearestMatch,
        DTWMatch,
        KmeansMatch,
        MatAlignMatch
        ]

    fig, axs = plt.subplots(len(algs), sharex=True, sharey=True, gridspec_kw={'hspace': 0.1})
    fig.suptitle(title)

    for i, match in enumerate(algs):
        mm = match()
        it = time.time()
        print('Computing %s...' % mm.name)
        matchesPairs = mm.getMatchingPair(ref, tar)
        et = time.time()
        for pair in matchesPairs:
            axs[i].plot((pair[0], pair[1]), [0, 1])  #
        axs[i].plot(ref, [0] * len(ref), 'o', color='red', label='ref')
        axs[i].plot(tar, [1] * len(tar), '+', color='black', label='tar')
        axs[i].set_title('%s. Time: %.3fs' % (mm.name, et - it))
    for ax in axs:
        ax.label_outer()
    plt.legend()
    plt.show()


def _macroTesting():
    pass


if __name__ == '__main__':
    ## multiPlots:
    # testMultiPlot(*data1H(), '1H')
    # _testMultiPlot(*data19F(), '19F')

    #### single plots:
    # r, t = data1H()
    # _testKMeans(r, t, n_clusters=len(t), expType = '1H')
    # r, t = data19F()
    # _testKMeans(r, t, n_clusters=len(t), expType = '19F')
    _testNearestMatch(*data1H(), '1H')
    _testStringMatch(*getStringData(), 'test')
    # _testNearestMatch(*data19F(), '19F')
    # _testDTW(*data1H(), '1H')
    # _testDTW(*data19F(), '19F')
    # _testMatAlign(*data1H(), '1H')
    # _testMatAlign(*data19F(), '19F')
