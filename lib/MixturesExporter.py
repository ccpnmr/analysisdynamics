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
__dateModified__ = "$dateModified: 2022-05-04 17:38:06 +0100 (Wed, May 04, 2022) $"
__version__ = "$Revision: 3.1.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2022-05-03 11:09:35 +0100 (Tue, May 03, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================


import time
from collections import defaultdict
import pandas as pd
from ccpn.AnalysisScreen.lib.SimulatedAnnealing import randomDictMixtures, iterateAnnealing, getOverlappedCount, scoreMixture, calculateOverlapCount
from ccpn.util.Logging import getLogger
from ccpn.ui.gui.widgets.MessageDialog import _stoppableProgressBar
from ccpn.core.lib.ContextManagers import notificationEchoBlocking
from ccpn.core.lib.ContextManagers import undoBlockWithoutSideBar

import ccpn.util.ExcelReader as excelReader

##### Variables

SampleSpectralScore = 'SampleSpectralScore'
SampleSpectralOverlaps = 'SampleSpectralOverlaps'
SamplePlateIdentifier = excelReader.plateIdentifier
SampleName = excelReader.SAMPLE_NAME
SampleComponentNames = excelReader.SAMPLE_COMPONENTS
SubstanceNames = 'SubstanceNames'


SEPARATOR = ';' # string separator for multi-value column cell

class MixtureExporterABC(object):
    """
    Base class for exporting mixtures
    """

    name = 'MixtureExporterABC'
    info = ''

    def __init__(self, project, samples, filePath, **kwargs):
        self.project = project
        self.filePath = filePath
        self.samples = samples
        self.columnNames = []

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

    def createMixturesDataFrame(self):
        """Create the exporting table"""
        dataDict = defaultdict(list)
        for sample in self.samples:
            # columns to appear in the table
            dataDict[SampleName].append(sample.name)
            dataDict[SamplePlateIdentifier].append(sample.plateIdentifier)
            dataDict[SampleComponentNames].append(self._getSubstancesPropertyAsStr(sample, 'name'))
            dataDict[SampleSpectralScore].append(sample.spectralOverlapScore)
            dataDict[SampleSpectralOverlaps].append(sample.spectralOverlapCount)
        df = pd.DataFrame(data=dataDict)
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
