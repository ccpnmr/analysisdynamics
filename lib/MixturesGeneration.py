import math

import pandas as pd

from ccpn.AnalysisScreen.lib.SimulatedAnnealing import randomDictMixtures, iterateAnnealing, \
    getOverlappedCount, scoreMixture, calculateOverlapCount, randomDictMixturesByCompoundCount, _calculateExtraPropertyOverlap
from ccpn.util.Logging import getLogger
from ccpn.core.Spectrum import Spectrum
from ccpn.ui.gui.widgets.MessageDialog import _stoppableProgressBar
from ccpn.core.lib.ContextManagers import notificationEchoBlocking
from ccpn.core.lib.ContextManagers import undoBlockWithoutSideBar
from pprint import pformat
import time
from string import ascii_uppercase
from itertools import product, zip_longest, cycle

MIXTURE_PREFIX = 'Mixture'
mode_SNOM = 'Select number of Mixtures'
mode_SNOC = 'Select number of components'
MODES = [mode_SNOM, mode_SNOC]

def _initialiseMixtures(params):
    calculationMethod = params.get('calculationMethod')
    simulatedAnnealingParm = params.get('simulatedAnnealingParm')
    mode = params.get('mode')
    modeNumber = params.get('number')
    minimalDistance = params.get('minimalDistance')
    spectra = params.get('spectra')
    sampleName_prefix = params.get('sampleName_prefix')
    wellSize =  params.get('wellSize', None)
    wellPlateNumberDigits = params.get('wellPlateNumberDigits', 4)
    wellPrefix = params.get('wellPrefix', '')
    wellSeparator = params.get('wellSeparator', '.')
    wellPlateStartingNum = params.get('wellPlateStartingNum', 1)
    createSpectrumGroups = params.get('createSpectrumGroups', False)

    samples = []
    if len(spectra) > 0:
        with notificationEchoBlocking():
            getLogger().info(f'''Generating Mixtures with Params:{pformat(dict(simulatedAnnealingParm))}, \nMode:{mode}, \nModeNumber:{modeNumber}, \nMinimalDistance:{minimalDistance}''')
            project =  spectra[0].project
            currentVirtualSamples = _getCurrentVirtualSamples(project)
            _deleteMixtures(project, currentVirtualSamples)
            samples = _generateMixtures(project, spectra, calculationMethod, simulatedAnnealingParm, mode, modeNumber,
                              minimalDistance, sampleName_prefix=sampleName_prefix )
            _assignRowColumn(samples, wellSize=wellSize,
                             plateZeroFill=wellPlateNumberDigits,
                             platePrefix=wellPrefix,
                             sampleName_prefix=sampleName_prefix,
                             wellSeparator=wellSeparator,
                             wellPlateStartingNum=wellPlateStartingNum
                             )
            if createSpectrumGroups:
                sgs = _createSpectrumGroups(project, samples)
                collection = _createSpectrumGroupsCollection(project, sgs)
    else:
        getLogger().warning('No spectra found')

    return samples

def _deleteMixtures(project, currentMixtures):
    if len(currentMixtures)>0:
        project.deleteObjects(*currentMixtures)

# def _getCompounds(spectra):
#     compounds = []
#     peakLists = []
#     for spectrum in spectra:
#         if isinstance(spectrum, Spectrum):
#             if len(spectrum.peakLists) > 0:
#                 peakLists.append(spectrum.peakLists[0])
#
#     for peakList in peakLists:
#         if peakList is not None:
#             spectrum = peakList.spectrum
#             if len(spectrum.referenceSubstances)>0:
#                 substance = spectrum.referenceSubstances[-1]
#                 name = substance.name
#             else:
#                 name = spectrum.name
#             compound = [name, [peak.position[0] for peak in peakList.peaks]]
#             compounds.append(compound)
#     return compounds


def _getCompounds(spectra, peakListIndex=-1,  extraSubstanceProperty='molecularMass'):

    peakLists = []
    for spectrum in spectra:
        if isinstance(spectrum, Spectrum):
            if len(spectrum.peakLists) > 0:
                peakLists.append(spectrum.peakLists[peakListIndex])

    compounds = []
    for peakList in peakLists:
        if peakList is not None:
            spectrum = peakList.spectrum
            name = None
            extraProperty = None
            if len(spectrum.referenceSubstances)>0:
                substance = spectrum.referenceSubstances[-1]
                if substance is not None:
                    name = substance.name
                    extraProperty = getattr(substance, extraSubstanceProperty, None)

            else:
                name = spectrum.name
                extraProperty = None

            compound = [name, [peak.position[0] for peak in peakList.peaks], extraProperty]
            compounds.append(compound)
    return compounds

def _generateMixtures(project, spectra, method, methodParam, mode, n, minDistance, minTotalScore=None, sampleName_prefix='Mixture',  extraSubstanceProperty='molecularMass',
                      extraSubstancePropertyThreshold=1):

    s = time.time()
    # compounds = _getCompounds(spectra)
    compounds = _getCompounds(spectra, extraSubstanceProperty=extraSubstanceProperty)
    startTemp, finalTemp, maxSteps, k, coolingMethod, nIterations = list(methodParam.values())
    samples = []

    if mode == 'Select number of Mixtures':
        randomMixtures = randomDictMixtures(sampleName_prefix, compounds, n)
    else:
        randomMixtures = randomDictMixturesByCompoundCount(sampleName_prefix, compounds, n)

    if method == 'Simulated Annealing':
        mixtures = iterateAnnealing(randomMixtures, startTemp, finalTemp, maxSteps, k, coolingMethod, nIterations, minDistance, minTotalScore)
        samples = _createSamples(project, mixtures, minDistance)
        # datatable = _createDataTable(project, mixtures, minDistance, extraSubstancePropertyThreshold)

    e = time.time()
    getLogger().info(f'Mixture generation. Done in {(e-s)*1000}s')
    return samples


# def _createDataTable(project, mixtures, minDistance,extraSubstancePropertyThreshold):
#     df = pd.DataFrame()
#     with undoBlockWithoutSideBar():
#         for mixtureName, mixtureCompounds in _stoppableProgressBar(mixtures.items()):


def _getMixturesNumber(lenght, mode, n):
    if mode == 'Select number of Mixtures':
        return n
    else:
        return math.floor(lenght / n)

def _createSamples(project, mixtures, minDistance):
    msg = '(2/2) Creating Mixtures...'
    samples = []
    with undoBlockWithoutSideBar():
        for mixtureName, mixtureCompounds in _stoppableProgressBar(mixtures.items(), msg):
            sample = project.newSample(name=str(mixtureName))
            sample.isVirtual = True
            _setMixtureScores(mixtureCompounds, sample, minDistance)
            _setSampleComponentScores(sample, mixtureCompounds, minDistance)
            samples.append(sample)
    return samples

def _setMixtureScores(mixtureCompounds, sample, minDist=0.01):
    sample.spectralOverlapScore = round(scoreMixture(mixtureCompounds, minDist), 3)
    sample.spectralOverlapCount = getOverlappedCount(mixtureCompounds, minDist)
    # o =  _calculateExtraPropertyOverlap(mixtureCompounds, 1)
    # sample.substancePropertyOverlapCount = o

def _getMixtureFromSample(sample):
    mixtureName = str(sample.name)
    spectra = []
    for sampleComponent in sample.sampleComponents:
        if sampleComponent.substance.referenceSpectra:
            spectrum = sampleComponent.substance.referenceSpectra[0]
            spectra.append(spectrum)
        else:
            getLogger().warning('Could not find referenceSpectra for SampleComponent/Substance %s' %sampleComponent.pid)
    return {mixtureName: _getCompounds(spectra)}

def _getMixturesFromVirtualSamples(virtualSamples):
    mixtures = {}
    for sample in virtualSamples:
        mixture = _getMixtureFromSample(sample)
        mixtures.update(mixture)
    return mixtures

def _getCurrentVirtualSamples(project):
    """ gets all virtual samples from project and converts them to dictionary mixtures"""
    currentVirtualSamples = []
    for sample in project.samples:
        if sample.isVirtual:
            virtualSample = sample
            currentVirtualSamples.append(virtualSample)
    return currentVirtualSamples

def _pickPeaks(spectra, filter, factor, filterMode, ignoredRegions, noiseThreshold):
    for spectrum in _stoppableProgressBar(spectra, '(1/2) Picking Peaks...'):
        spectrum.peakLists[0].pickPeaks1dFiltered(size=filter, mode=filterMode, excludeRegions=ignoredRegions,
                                                  positiveNoiseThreshold=noiseThreshold, factor=factor)

def _setSampleComponentScores(sample, mixtureCompounds,  minDist=0.01):
    totalScore = 0
    for compound in mixtureCompounds:
        compoundName, compoundPeakList, *extra = compound
        newSampleComponent = sample._fetchSampleComponent(str(compoundName))
        compoundsToCompare = [c[1] for c in mixtureCompounds if c[0] != compoundName]
        overlaped = calculateOverlapCount(compoundPeakList, compoundsToCompare, minDist)
        if overlaped is None:
            newSampleComponent.spectralOverlapScore = 0
        else:
            try:
                score = len(overlaped) / len(compoundPeakList)
            except ZeroDivisionError:
                score = 0
            newSampleComponent.spectralOverlapScore = round(score, 2)
            totalScore += score
            newSampleComponent.spectralOverlapCount = list(set(overlaped))

def _createSpectrumGroupFromSample(project, sample):
    """ Create a  spectrum group containing the spectra linked to the sample via the substance.referenceSpectra"""
    spectra = sample.getSampleComponentsSpectra()
    sg = project.newSpectrumGroup(name=str(sample.name), spectra=spectra)
    return sg

def _createSpectrumGroups(project, samples):
    """ Create  spectrumGroups containing the spectra linked to the sample via the substance.referenceSpectra """
    msg = 'Creating SpectrumGroups...'
    getLogger().info(f'''{msg}''')
    sgs = []
    with undoBlockWithoutSideBar():
        for sample in _stoppableProgressBar(samples):
            sg = _createSpectrumGroupFromSample(project, sample)
            sgs.append(sg)
    return sgs

def _createSpectrumGroupsCollection(project, spectrumGroups, collectionName=None):
    """ Create  spectrumGroups containing the spectra linked to the sample via the substance.referenceSpectra.
    Add all SpectrumGroups to a collection . (New from 3.1)"""
    msg = 'Creating a collection of SpectrumGroups ...'
    getLogger().info(f'''{msg}''')
    with undoBlockWithoutSideBar():
        collection = project.newCollection(name=collectionName, items=spectrumGroups)
    return collection

def _rescoreMixture(sample, minDist=0.01):
    spectra = [s.substance.referenceSpectra[0] for s in sample.sampleComponents]
    compounds = _getCompounds(spectra)
    _setMixtureScores(compounds, sample)
    _setSampleComponentScores(sample, compounds)



CommonWellSizes = {
                    6   :   (2,3), #count:(row, column)
                    12  :   (3,4),
                    24  :   (4, 6),
                    48  :   (6, 8),
                    96  :   (8, 12),
                    384 :   (16, 24),
                    1536:   (32, 48),
                    3456:   (48, 72),
                    }

def getAlphanumWellPosition(wellSize=96, columnSubgroup=False, subgroupSize=4):
    """
    :param wellSize: int: one of the common Well: [6, 12, 24, 48, 96, 384, 1536, 3456]
    :param columnSubgroup: bool: False default. Only used for well >= 1536.
    :return: list of tuple (row value, column number)
     The alphanumeric well position on a plate:
        96-well plate coordinates range from A1 to H12
        384-well plates coordinates range from A1 to P24
        1536-well plates coordinates range in groups:
            - A-H with 4 subgroup of rows  and 1-48 columns
                AA01 to AA48, AB01 to AB48 ...
                BA01 to BD48...
            -With columnSubgroup set to True:
                A-H with 4 subgroup of rows  and 1-12 columns each of 4 subgroups:
                first row:
                    AA11-AA14;  AA21-AA24; AA31-AB34 ... AA121-AA124
                ...
                last row:
                    HA11-HA14; HA21-HA24; HA31-HA34 ... HA121-HA124
    """
    if wellSize not in CommonWellSizes:
        raise ValueError(f"Well size not available. Use one of: {list(CommonWellSizes.keys())}")
    rowCount, columnCount = CommonWellSizes.get(wellSize)
    if rowCount < len(ascii_uppercase):
        rowsAscii = ascii_uppercase[:rowCount]
        wells = [i for i in product(rowsAscii, range(1, columnCount+1))]
    else:
        ## this is the case for robotic well plates. like the 1536, 3456 ...
        maxFirstLetter = int(rowCount/subgroupSize)
        if not columnSubgroup:
            wells = []
            for col in range(1,columnCount+1):
                if maxFirstLetter < len(ascii_uppercase):
                    for i in ascii_uppercase[:maxFirstLetter]:
                        for j in (ascii_uppercase[:subgroupSize]):
                            wells.append((f'{i}{j}', col))
        else:
            wells = []
            for colGroup in range(1,int(columnCount/subgroupSize)+1):
                for colSubGroup in range(1,subgroupSize+1):
                    col=int(str(colGroup)+str(colSubGroup))
                    if maxFirstLetter < len(ascii_uppercase):
                        for i in ascii_uppercase[:maxFirstLetter]:
                            for j in (ascii_uppercase[:subgroupSize]):
                                wells.append((f'{i}{j}', col))
    return wells

def _getSampleWellIdentifiers(samples,  wellSize=96, maxRowNumber=None, maxColumnNumber=None,
                              columnSubgroup=False, subgroupSize=4, wellPlateStartingNum=1):
    """
    distribute cyclically samples in increasing plates with a well value
    If a total number of samples is greater than the well count, than a new plate is started.
     wellSize: int: one of the common Well: [6, 12, 24, 48, 96, 384, 1536, 3456]
    :param samples: list of objects
    :return list of dicts {plateNumber:(row, column)}
    """

    if wellSize not in CommonWellSizes or wellSize is None:
        if maxColumnNumber is None:
            raise ValueError(f"Well size not available. For custom well use maxRowNumber and maxColumnNumber")
        if maxRowNumber is None:
            raise ValueError(f"Well size not available. For custom well use maxRowNumber and maxColumnNumber")
        if maxRowNumber < len(ascii_uppercase):
            rowsAscii = ascii_uppercase[:maxRowNumber]
            wells = [i for i in product(rowsAscii, range(1, maxColumnNumber+1))]
        else: # it's a custom large well size with more tha 26 rows.
            maxSubRows = int(maxRowNumber/len(ascii_uppercase))+1
            wells = []
            for col in range(1, maxColumnNumber+1):
                for i in ascii_uppercase:
                    for j in range(1, maxSubRows+1):
                        wells.append((f'{i}{j}', col))
    else: # we have a predefined well
        wells = getAlphanumWellPosition(wellSize=wellSize, columnSubgroup=columnSubgroup, subgroupSize=subgroupSize)
    plateCount = wellPlateStartingNum-1
    wellCycle = cycle(wells)
    data = []
    for sample, (row, columnNum) in zip_longest(samples, wellCycle):
        if not sample:
            break
        if (row,columnNum) == wells[0]:
            plateCount+=1 # start a new plate
        data.append({plateCount:(row,columnNum)})
    return data

def _assignRowColumn(samples,
                     wellSize=96, maxRowNumber=4,
                     maxColumnNumber=6, plateZeroFill=1, platePrefix='',
                     renameFromPlateIdentifier=True,
                     sampleName_prefix=MIXTURE_PREFIX,
                     wellSeparator='.',
                     wellPlateStartingNum=1
                     ):
    """
    distribute cyclically samples in increasing plates with a well value

    :param: plateZeroFill : number of 0 to put before the plate number. Default 1
    :param samples: list of objects
    """
    wellValues = _getSampleWellIdentifiers(samples,  wellSize=wellSize,
                                           maxRowNumber=maxRowNumber,
                                           maxColumnNumber=maxColumnNumber,
                                           wellPlateStartingNum=wellPlateStartingNum)
    with undoBlockWithoutSideBar():
        for n, (sample, wellValue) in enumerate(zip(samples, wellValues), start=wellPlateStartingNum):
            plateCount, rowColValues = list(wellValue.keys())[0], list(wellValue.values())[0]
            row, columnNum = rowColValues
            plateValue = str(plateCount).zfill(plateZeroFill)
            plateValue = f'{platePrefix}{plateValue}'
            sample.sampleNumber = n
            sample.plateIdentifier = f'{plateValue}{wellSeparator}{row}{columnNum}'
            sample.rowNumber = int(ascii_uppercase.index(row)+1)
            sample.columnNumber = int(columnNum)
            if renameFromPlateIdentifier:
                newSampleName = f'{sampleName_prefix}{n}' # . is not allowed in the obj name
                sample.rename(newSampleName)

