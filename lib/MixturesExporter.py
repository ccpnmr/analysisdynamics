"""
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2022"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2022-05-04 18:44:47 +0100 (Wed, May 04, 2022) $"
__version__ = "$Revision: 3.1.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2022-05-03 11:09:35 +0100 (Tue, May 03, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================


from collections import defaultdict
import pandas as pd
from ccpn.util.Path import aPath
from ccpn.util.Logging import getLogger
import ccpn.util.ExcelReader as excelReader

##### Variables

SampleSpectralScore = 'SampleSpectralScore'
SampleSpectralOverlaps = 'SampleSpectralOverlaps'
SamplePlateIdentifier = excelReader.plateIdentifier
SampleName = excelReader.SAMPLE_NAME
SampleComponentNames = excelReader.SAMPLE_COMPONENTS
SubstanceNames = 'SubstanceNames'
SampleNumber = excelReader.SAMPLE_NUMBER

SEPARATOR = ';' # string separator for multi-value column cell

class MixtureExporterABC(object):
    """
    Base class for exporting mixtures
    """

    name = 'MixtureExporterABC'
    info = ''

    def __init__(self, project, samples, filePath=None, **kwargs):
        self.project = project
        self._filePath = filePath
        self.samples = samples
        self.columnNames = []

    @property
    def filePath(self):
        return aPath(self._filePath)

    @filePath.setter
    def filePath(self, filePath):
        self._filePath = aPath(filePath)

    def createDataFrame(self, *args, **kwargs) -> pd.DataFrame:
        """
        Create the dataFrame to be exported from the samples.
        :return: DataFrame
        """
        return pd.DataFrame(columns=self.columnNames)

    def toFile(self, *args, **kwargs):
        pass

    @staticmethod
    def _getSubstancesPropertyAsStr(sample, theProperty, separator=SEPARATOR):
        substances = sample.getSubstances()
        substanceProperties = [getattr(su, theProperty, None) for su in substances]
        substanceProperties = [str(i) for i in substanceProperties if i is not None]
        return separator.join(substanceProperties)

class SimpleMixtureExporter(MixtureExporterABC):
    name = 'SimpleMixtureExporter'
    info = 'Export mixture with names and general scores'

    columnDefinitions = {
        SampleName              : 'The sample name.',
        SampleNumber            : 'The sample number.',
        SamplePlateIdentifier   : '''the sample plate unique value. In the Format Prefix_PlateNumber.RowColumn. E.g.: Px_0001.A1, Px_0002.B4, Px_0010.AA48.''',
        SampleComponentNames    : 'All the sampleComponent/Substance names for a mixture, semicolon separated.',
        SampleSpectralScore     : 'The total spectral overlap score.',
        SampleSpectralOverlaps  : 'The total spectral count overlap.',
        }

    def createDataFrame(self, sortBy=SampleNumber):
        """Create the exporting table"""
        dataDict = defaultdict(list)
        for sample in self.samples:
            # columns to appear in the table
            dataDict[SampleNumber].append(sample.sampleNumber)
            dataDict[SampleName].append(sample.name)
            dataDict[SamplePlateIdentifier].append(sample.plateIdentifier)
            dataDict[SampleComponentNames].append(self._getSubstancesPropertyAsStr(sample, 'name'))
            dataDict[SampleSpectralScore].append(sample.spectralOverlapScore)
            dataDict[SampleSpectralOverlaps].append(sample.spectralOverlapCount)
        df = pd.DataFrame(data=dataDict)
        if sortBy in df.columns:
            df = df.sort_values(by=sortBy)
        self.columnNames = df.columns
        return df

class ScreeningLookupMixtureExporter(MixtureExporterABC):
    name = 'ScreeningLookupMixtureExporter'
    info = 'Export mixture ready to be re-imported to CCPN for starting a screening.'


class BrukerMixtureExporter(MixtureExporterABC):
    name = 'BrukerMixtureExporter'
    info = 'Export mixture with Bruker-formatting. Used to create an input file for the Bruker SampleProTubeL.'



#### testing macro, example
# from ccpn.AnalysisScreen.lib.MixturesExporter import SimpleMixtureExporter
# me = SimpleMixtureExporter(project, project.samples, '~')
