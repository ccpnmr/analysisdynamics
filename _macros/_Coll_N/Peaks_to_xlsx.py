"""
Create an excel file containing all peaks information on the project
"""

outputPath = '/Users/luca/Desktop/ccpnpeaks.xlsx'

import pandas as pd

Headers = [
        'spectrumName',
        'annotation', 
        'position',
        'height',
        'comment',
        'figureOfMerit',
        'positiveNoiseLevel',
        'negativeNoiseLevel',
        'snr',
        ]

spectrumNames = []
annotations = []
positions = []
heights = []
comments = []
figureOfMerits = []
positiveNoiseLevels = []
negativeNoiseLevels = []
snrs = []

vv = [
    spectrumNames,
    annotations,
    positions,
    heights,
    comments,
    figureOfMerits,
    positiveNoiseLevels,
    negativeNoiseLevels,
    snrs,
    ]

# for peak in project.peaks:
sgpid = 'SG:RefMixtures_t0'
sg = project.getByPid(sgpid)
if not sg:
    print('No SG with pid: %s' %sgpid)
if sg:
    sps = [sp for sp in sg.spectra]
    pls = [pl for sp in sps for pl in sp.peakLists]
    pks = [pk for pl in pls for pk in pl.peaks]
    for i, pk in enumerate(pks):
        spectrumNames.append(pk.peakList.spectrum.name)
        annotations.append(pk.annotation)
        positions.append(pk.position[0])
        heights.append(pk.height)
        comments.append(pk.comment)
        figureOfMerits.append(pk.figureOfMerit)
        positiveNoiseLevels.append(pk.peakList.spectrum.noiseLevel)
        negativeNoiseLevels.append(pk.peakList.spectrum.negativeNoiseLevel)
        snrs.append(pk.signalToNoiseRatio)
    df = pd.DataFrame(vv)
    df = df.transpose()
    df.columns = Headers
    df.to_excel(outputPath)
print('Done. File exported in %s' %outputPath)