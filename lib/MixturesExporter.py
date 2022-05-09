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
__dateModified__ = "$dateModified: 2022-05-09 15:51:10 +0100 (Mon, May 09, 2022) $"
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
    info = '' # used to create ToolTips
    title = '' # used as the sheet title when exporting to Excel
    columnDefinitions = {'ColumnName': 'The Column docs.'} # used to create Documentation on the GUI and general information

    def __init__(self, project, samples, filePath=None, **kwargs):
        self.project = project
        self._filePath = filePath
        self.samples = samples or self.project.samples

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
        return pd.DataFrame()

    def toXLSX(self, **kwargs):
        """ Export dataframe to an excel XLSX format.
        Sheet name: taken from the class title
        Header formatting: bold and black margin grid,
        Frozen Header (everything scroll except the first row).
        """
        df = self.createDataFrame()
        filePath = self.filePath
        if filePath is not None:
            filePath = filePath.assureSuffix('.xlsx')
            with pd.ExcelWriter(filePath) as writer:
                index = kwargs.pop('index', False)
                df.to_excel(writer, sheet_name=self.title, index=index, **kwargs)
                workbook = writer.book
                worksheet = writer.sheets[self.title]
                ## setup the first row.
                worksheet.freeze_panes(1, 0)  # Freeze the first row.
                header_format = workbook.add_format({'bold': True, 'border': True})
                ## adjust column the size to fit the contents
                for column in df:
                    column_length = max(df[column].astype(str).map(len).max(), len(column))
                    col_idx = df.columns.get_loc(column)
                    worksheet.set_column(col_idx, col_idx, column_length)
        return df

    ##### the various exports to file. #####

    def toCSV(self, **kwargs):
        df = self.createDataFrame()
        filePath = self.filePath
        if filePath is not None:
            filePath = filePath.assureSuffix('.csv')
            df.to_csv(filePath, **kwargs)

    def toTSV(self, **kwargs):
        df = self.createDataFrame()
        filePath = self.filePath
        if filePath is not None:
            filePath = filePath.assureSuffix('.tsv')
            df.to_csv(filePath, sep='\t', **kwargs)

    def toJSON(self, **kwargs):
        df = self.createDataFrame()
        filePath = self.filePath
        if filePath is not None:
            filePath = filePath.assureSuffix('.json')
            orient = kwargs.pop('orient', 'split')
            df.to_json(filePath, orient=orient, **kwargs)

    def toFile(self, extension, index=False, **kwargs):
        """
        Generic exporter to file from Pandas.
        :param extension: one of ['csv','tsv','json', 'xlxs']
        :param kwargs: any supported for the Pandas DataFrame exporter.
        :return: dataFrame
        """
        extensions = {
                    'csv':  'toCSV',
                    'tsv':  'toTSV',
                    'json': 'toJSON',
                    'xlsx': 'toXLSX',
                    }
        if extension not in extensions.keys():
            raise ValueError(f'Mixture file export not supported. Please use one of {extensions}')
        filePath = self.filePath
        index = kwargs.pop('index', index) #avoid duplicated kwargs
        if filePath is not None:
            filePath.assureSuffix(extension)
            methodName = extensions.get(extension, None)
            if methodName:
                func = getattr(self, methodName)
                try:
                    func(index=index, **kwargs)
                except Exception as err:
                    getLogger().warning(f'Error exporting Mixtures: {err}')

    @staticmethod
    def _getSubstancesPropertyAsStr(sample, theProperty, separator=SEPARATOR):
        """Convenient function to get a list of properties for the substances attached to a sample.
         E.g.: name  -> return a string containing all substance Names for a sample.
         """
        substances = sample.getSubstances()
        substanceProperties = [getattr(su, theProperty, None) for su in substances]
        substanceProperties = [str(i) for i in substanceProperties if i is not None] # need to add a check if is not a tuple.
        return separator.join(substanceProperties)

    @staticmethod
    def _getObjAtt(obj, attr):
        return getattr(obj, attr, '')


class SimpleMixtureExporter(MixtureExporterABC):
    name  = 'Simple_MixtureExporter'
    info  = 'Export mixture to Excel with names and general scores'
    title = 'Mixture'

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
        return df

class SamplesLookupExporter(MixtureExporterABC):
    name  = 'CcpNmr_Samples_Lookup'
    info  = 'Export mixture in format ready to be re-imported to CcpNmr Analysis for starting a screening workflow.'
    title = 'SampleMixtures'

    columnDefinitions = {
        excelReader.SAMPLE_NAME     :'',
        excelReader.SPECTRUM_GROUP_NAME:'',
        excelReader.SPECTRUM_PATH   :'',
        excelReader.SPECTRUM_NAME   :'',
        excelReader.SAMPLE_COMPONENTS: 'All the sampleComponent/Substance names for a mixture, semicolon (;) separated.',
        excelReader.comment         :'',
        excelReader.pH              :'',
        excelReader.ionicStrength   :'',
        excelReader.amount          :'',
        excelReader.amountUnit      :'',
        excelReader.isHazardous     :'',
        excelReader.creationDate    :'',
        excelReader.batchIdentifier :'',
        excelReader.plateIdentifier :'''the sample plate unique value. In the Format Prefix_PlateNumber.RowColumn. E.g.: Px_0001.A1, Px_0002.B4, Px_0010.AA48.''',
        excelReader.rowNumber       :'',
        excelReader.columnNumber    :'',
        }

    def createDataFrame(self, sortBy=SampleNumber):
        """Create the exporting table"""
        dataDict = defaultdict(list)
        for sample in self.samples:
            # columns to appear in the table
            dataDict[excelReader.SAMPLE_NUMBER].append(sample.sampleNumber)
            dataDict[excelReader.SAMPLE_NAME].append(sample.name)
            dataDict[excelReader.SAMPLE_COMPONENTS].append(self._getSubstancesPropertyAsStr(sample, 'name'))
            dataDict[excelReader.SPECTRUM_GROUP_NAME].append('Mixtures')
            dataDict[excelReader.SPECTRUM_PATH].append('/Replace/With/Spectrum/Full/Path')
            dataDict[excelReader.SPECTRUM_NAME].append('ReplaceWithSpectrumName')
            alreadyIncluded = [excelReader.SAMPLE_NUMBER, excelReader.SAMPLE_NAME,
                               excelReader.SAMPLE_COMPONENTS, excelReader.SPECTRUM_GROUP_NAME,
                               excelReader.SPECTRUM_PATH, excelReader.SPECTRUM_NAME,]
            for att in self.columnDefinitions:
                if att not in alreadyIncluded:
                    dataDict[att].append(self._getObjAtt(sample, att))

        df = pd.DataFrame(data=dataDict)
        if sortBy in df.columns:
            df = df.sort_values(by=sortBy)
        return df


class SubstancesLookupExporter(MixtureExporterABC):
    name = 'CcpNmr_Substances_Lookup'
    info = 'Export Substances in format ready to be re-imported to CcpNmr Analysis for starting a screening workflow.'
    title = 'Substance'

    columnDefinitions = {
        excelReader.SUBSTANCE_NAME: '',
        excelReader.SPECTRUM_GROUP_NAME: '',
        excelReader.SPECTRUM_PATH: '',
        excelReader.SPECTRUM_NAME: '',
        excelReader.smiles: '',
        # excelReader.synonyms: '', # this causes problems
        excelReader.molecularMass: '',
        excelReader.empiricalFormula: '',
        excelReader.atomCount: '',
        excelReader.hBondAcceptorCount: '',
        excelReader.hBondDonorCount: '',
        excelReader.bondCount: '',
        excelReader.ringCount: '',
        excelReader.polarSurfaceArea: '',
        excelReader.logPartitionCoefficient: '',
        excelReader.userCode: '',
        excelReader.sequenceString: '',
        excelReader.casNumber: '',
        excelReader.comment: '',
         }

    def _getSubstanceSpectrumAttr(self, substance, attr):
        value = ''
        for sp in substance.referenceSpectra:
            value += getattr(sp, attr, '')
            break # only the first / should be only one anyway!
        return value

    def createDataFrame(self, sortBy=None):
        """Create the exporting table"""
        dataDict = defaultdict(list)
        substances = set()
        for sample in self.samples:
            for sampleComponent in sample.sampleComponents:
                if sampleComponent is not None and sampleComponent.substance is not None:
                    substances.add(sampleComponent.substance)
        for substance in substances:
            dataDict[excelReader.SUBSTANCE_NAME].append(substance.name)
            dataDict[excelReader.SPECTRUM_GROUP_NAME].append('References')
            dataDict[excelReader.SPECTRUM_PATH].append(self._getSubstanceSpectrumAttr(substance, 'filePath'))
            dataDict[excelReader.SPECTRUM_NAME].append(self._getSubstanceSpectrumAttr(substance, 'name'))
            alreadyIncluded = [excelReader.SUBSTANCE_NAME, excelReader.SPECTRUM_GROUP_NAME,
                               excelReader.SPECTRUM_PATH, excelReader.SPECTRUM_NAME]
            for att in self.columnDefinitions:
                if att not in alreadyIncluded:
                    dataDict[att].append(self._getObjAtt(substance, att))
        df = pd.DataFrame(data=dataDict)
        if sortBy in df.columns or sortBy is not None:
            df = df.sort_values(by=sortBy)
        return df


################################################################## 
########### Bruker column definitions as May/2022 ################
##################################################################

BRUKER_WorkStep_No = 'WorkStep No'
BRUKER_Sample_ID = 'Sample ID'
BRUKER_SrcPosList = 'SrcPosList' # list of singleton Substances name that form the mixture, ; separated.
BRUKER_Destination_Container_ID = 'Destination Container ID' ## '''the sample plate unique value. In the Format Prefix_PlateNumber.RowColumn. E.g.: Px_0001.A1, Px_0002.B4, Px_0010.AA48.''',
BRUKER_DMSO_Container_ID = 'DMSO Container ID'
BRUKER_Method = 'Method'
BRUKER_Volume_SA1 = 'Volume (SA1)'
BRUKER_Volume_SD1 = 'Volume (SD1)'
BRUKER_User_P1 = 'User P1'
BRUKER_User_P2 = 'User P2'
BRUKER_User_P3 = 'User P3'
BRUKER_Sample_Workstep = 'Sample/Workstep Title'
BRUKER_Date_Started = 'Date Started'
BRUKER_Date_Finished = 'Date Finished'
BRUKER_Workstep_State = 'Workstep State'
BRUKER_State_Comment = 'State Comment'
BRUKER_Workstep_ID = 'Workstep ID'
BRUKER_NMR_Disk = 'NMR Disk'
BRUKER_NMR_Experiment = 'NMR Experiment'
BRUKER_NMRLock_Solvent = 'NMRLock Solvent'
BRUKER_NMR_EXPNO = 'NMR EXPNO'
BRUKER_NMR_P1 = 'NMR P1'
BRUKER_NMR_P2 = 'NMR P2'
BRUKER_NMR_P3 = 'NMR P3'

class BrukerMixtureExporter(MixtureExporterABC):
    name  = 'Bruker_SampleProTube'
    info  = 'Export mixture with Bruker-formatting. Used to create an input file for the Bruker SampleProTubeL (2022).'
    title = 'WorkstepList'

    columnDefinitions = {
                    BRUKER_WorkStep_No      : 'The sample number.',
                    BRUKER_Sample_ID        : 'The sample name.',
                    BRUKER_SrcPosList       : 'List of singleton Substances name that form the mixture, ; separated.',
                    BRUKER_Destination_Container_ID : '''the sample plate unique value. In the Format Prefix_PlateNumber.RowColumn. E.g.: Px_0001.A1, Px_0002.B4, Px_0010.AA48.''',
                    BRUKER_DMSO_Container_ID: 'Check Bruker docs for more info.',
                    BRUKER_Method           : 'Check Bruker docs for more info.',
                    BRUKER_Volume_SA1       : 'Check Bruker docs for more info.',
                    BRUKER_Volume_SD1       : 'Check Bruker docs for more info.',
                    BRUKER_User_P1          : 'Check Bruker docs for more info.',
                    BRUKER_User_P2          : 'Check Bruker docs for more info.',
                    BRUKER_User_P3          : 'Check Bruker docs for more info.',
                    BRUKER_Sample_Workstep  : 'Check Bruker docs for more info.',
                    BRUKER_Date_Started     : 'Check Bruker docs for more info.',
                    BRUKER_Date_Finished    : 'Check Bruker docs for more info.',
                    BRUKER_Workstep_State   : 'Check Bruker docs for more info.',
                    BRUKER_State_Comment    : 'Check Bruker docs for more info.',
                    BRUKER_Workstep_ID      : 'Check Bruker docs for more info.',
                    BRUKER_NMR_Disk         : 'Check Bruker docs for more info.',
                    BRUKER_NMR_Experiment   : 'Check Bruker docs for more info.',
                    BRUKER_NMRLock_Solvent  : 'Check Bruker docs for more info.',
                    BRUKER_NMR_EXPNO        : 'Check Bruker docs for more info.',
                    BRUKER_NMR_P1           : 'Check Bruker docs for more info.',
                    BRUKER_NMR_P2           : 'Check Bruker docs for more info.',
                    BRUKER_NMR_P3           : 'Check Bruker docs for more info.',
                    }
    
    def createDataFrame(self, sortBy=SampleNumber):
        """Create the exporting table"""
        dataDict = defaultdict(list)
        for sample in self.samples:
            ### columns to appear in the table
            dataDict[BRUKER_WorkStep_No].append(sample.sampleNumber)
            dataDict[BRUKER_Sample_ID].append(sample.name)
            dataDict[BRUKER_SrcPosList].append(self._getSubstancesPropertyAsStr(sample, 'name'))
            dataDict[BRUKER_Destination_Container_ID].append(sample.plateIdentifier)
            ### add the rest. (definitions not available (yet) from CCPN)
            alreadyIncluded = [BRUKER_WorkStep_No, BRUKER_Sample_ID, BRUKER_SrcPosList, BRUKER_Destination_Container_ID]
            for att in self.columnDefinitions:
                if att not in alreadyIncluded:
                    dataDict[att].append('')
            
        df = pd.DataFrame(data=dataDict)
        if sortBy in df.columns:
            df = df.sort_values(by=sortBy)
        return df


MixtureExportersDict = {
                    SimpleMixtureExporter.name : SimpleMixtureExporter,
                    BrukerMixtureExporter.name : BrukerMixtureExporter,
                    SamplesLookupExporter.name : SamplesLookupExporter,
                    SubstancesLookupExporter.name : SubstancesLookupExporter
                    }
