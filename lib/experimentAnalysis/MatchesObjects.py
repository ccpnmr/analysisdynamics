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
__dateModified__ = "$dateModified: 2020-05-15 09:32:25 +0000 (Fri, May 15, 2020) $"
__version__ = "$Revision: 3.0.1 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2020-05-15 09:30:25 +0000 (Fri, May 15, 2020) $"
#=========================================================================================
# Start of code
#=========================================================================================


import typing
import pandas as pd
from ccpn.util.Logging import getLogger
from ccpn.util import Sorting
from ccpn.util.ListFromString import listFromString
from functools import partial
from ccpn.core.lib.ContextManagers import undoStackBlocking, undoBlock, notificationBlanking
from ccpn.AnalysisScreen.lib.experimentAnalysis.comparePeaks import simpleRatio, _weightedScore, _normaliseArray,\
    simplePercentageChange, percentageChange, efficiencies, CalculationEngines
import ccpn.AnalysisScreen.lib.experimentAnalysis.MatchingVariables.MatchingVariables_301 as mv
import collections
import numpy as np
from functools import reduce, wraps
import decorator

def _type(theType):
    """
    used to change the type of a DataFrame to a custom Object when dealing
    with pandas operations that can result in a reversing of the type
    """
    @decorator.decorator
    def theDecorator(*args, **kwds):
        func = args[0]
        args = args[1:]
        if args and isinstance(args[0], pd.DataFrame):
            args[0].__class__ = theType
        result = func(*args, **kwds)
        return result
    return theDecorator

class MatchesDataFrame(pd.DataFrame):
    """

    Base class for matches dataFrame object.
    Pandas dataFrame (df) object containing reserved namespaces for a specific analysis.
    This dataFrame can be be stored in a Data object as parameter. N.B. Data are DataSet's children.

    """

    parameterDataKey = 'dataKey' # Optional, used has key identifier in a Data object, when saved in a dataset

    # _reservedColumns: columns names
    # Key:   str, columnName in camelCase without spaces. It will appear in the table and can be directly accessed from the df, e.g. df.columnName
    # Value: any of int, float, str, list or None
    _reservedColumns = collections.OrderedDict((
                                                ('columName' , 'value'),
                                                ))


    def __init__(self, columns = None, *args, **kwargs) -> None:
        if not columns:
            columns = self._reservedColumns
        super().__init__(columns=columns, *args, **kwargs)


    def __setattr__(self, key: str, value: typing.Any) -> None:

        columnTypeData = self._reservedColumns.get(key)
        if columnTypeData:
            self[key] = value
        else:
            super().__setattr__(key, value)

    def __setitem__(self, key: str, value: typing.Any) -> None:
        """If the key is a single string with a reserved column name
        the value(s) must be of the right type, and the operation is echoed and undoable.
        Other keys are treated like native Pandas operations: no echoing, no undoing,
        and no type checking.
        """

        columnTypeData = self._reservedColumns.get(key)
        if columnTypeData is None:
            # print(' Not a reserved column name - set the value. No echoing or undo.')
            super().__setitem__(key, value)

        else:
            # print('Reserved column name (which must be a plain string)')
            # TODO add with undo features?
            super().__setitem__(key, value)

    def getRowTemplate(self) -> collections.OrderedDict:
        '''
        :return: a copy of the reserved columns as orderedDict. Used for adding a new row to the dataFrame
        :rtype:
        '''
        return self._reservedColumns.copy()

    def getRowByIndex(self, ix):
        '''
        get a row by  index label using .loc method.
        dataFrame is assumed to be index by strings
        :param ix: str, a value to identify the index
        :return: a series row for the relative index label
        '''
        ix = str(ix)
        if ix in self.index:
            row = self.loc[ix]
            return row
        else:
            getLogger().debug('Index %s not found in data' % ix)
            return

    def _setIndexFromPids(self, pids):
        '''
        Overridden in subclasses. Set the dataframe index from the pid columns
        :param pids: list of strings
        :return: None
        '''
        pass

    def addRowFromDict(self, theDict):
        pass

    def addColumn(self, *args):
        pass

    def removeRow(self, *args):
        pass

    def deleteRowByValue(self, queryHeader:str, value):
        '''
        :param queryHeader: str. header name where to search for a value
        :param value: any value to search
        :return: self without the deleted row.
        '''
        df = self
        if queryHeader in df:
            df = df[df[queryHeader] != value]
        return df



########################################################################################################################
################################################ Reference Matches 1D ##################################################
########################################################################################################################


class ReferenceMatches1D(MatchesDataFrame):
    """

    Pandas dataFrame (df) object containing reserved namespaces for 1D peak matches used in
    AnalysisScreen.
    This dataFrame is stored in a Data object as parameter. N.B. Data are DataSets children.
    This dataFrame is used for populating the table in the HitAnalysis module


    """

    parameterDataKey = mv.Matches1Dname

    _reservedColumns = collections.OrderedDict((

        # Basics info

        (mv.Serial, ''),
        (mv.Reference_Name, ''),
        (mv.Reference_Score, None),
        (mv.SpectrumHit_Name, ''),
        (mv.SpectrumHit_Score, None),
        (mv.Sample_Name, ''),
        (mv.ExperimentType_Name, ''),

        # more scores
        (mv.SNR, None),
        (mv.Reference_isConfirmed, None),
        (mv.Reference_MatchedStatus, None),
        (mv.Reference_Level, None),
        (mv.Reference_MatchScore, None),

        # pids
        (mv.Reference_Pid, None),
        (mv.Reference_PeakListPid, None),

    ))

    def __init__(self, *args, **kwargs):
        columns = self._reservedColumns
        super().__init__(columns, *args, **kwargs)

    def _setIndexFromPids(self, references):
        # Add all rows to the DF from the reference  Pids.
        for idx, reference in enumerate(references):
            newRowDF = self.getRowTemplate()
            newRowDF[mv.Reference_Pid] = reference.pid
            self.loc[idx] = newRowDF
        self.set_index(mv.Reference_Pid, inplace=True, drop=False)


########################################################################################################################
########################################## PeakMatches1D ###############################################################
########################################################################################################################

class PeakMatches1D(MatchesDataFrame):
    """
    Pandas dataFrame (df) object containing reserved namespaces for 1D peak matches used in
    AnalysisScreen.
    This dataFrame is stored in a Data object as a parameter. N.B. Data are DataSets children.
    This dataFrame is used for populating a sub Table in the HitAnalysis module.

    """

    _reservedColumns = collections.OrderedDict((

        # peaks
        (mv.Reference_PeakPosition, None),
        (mv.Reference_PeakHeight, None),
        (mv.Reference_PeakVolume, None),
        (mv.Reference_PeakLw, None),
        (mv.Reference_PeakIsConfirmed, None),
        (mv.Target_PeakPosition, None),
        (mv.Target_PeakHeight, None),
        (mv.Target_PeakVolume, None),
        (mv.Target_PeakLw, None),
        (mv.Control_PeakPosition, None),
        (mv.Control_PeakHeight, None),
        (mv.Control_PeakVolume, None),
        (mv.Control_PeakLw, None),
        # scores
        (mv.Reference_DeltaShift, None),
        (mv.Reference_AbsDeltaShift, None),
        (mv.SpectrumHit_PeakDeltaShift, None),
        (mv.SpectrumHit_PeakScore, None),
        (mv.Reference_PeakMatchScore, None),
        (mv.Reference_MatchScore, None),
        (mv.Reference_Similarity, None),
        (mv.Reference_ShiftedOverTolerance, None),
        # pids
        (mv.Reference_PeakPid, None),
        (mv.Control_PeakPid, None),
        (mv.Target_PeakPid, None),
        (mv.Reference_PeakListPid, None),
        (mv.Reference_Pid, None),
        (mv.Control_Pid, None),
        (mv.Target_Pid, None),
        (mv.Target_PeakListPid, None),
        (mv.Sample_Name, None),
        (mv.SpectrumHit_Name, None),
        (mv.ExperimentType_Name, None),

        # ID
        (mv._ID, None),
         ))

    parameterDataKey = 'PeakMatches1D' # it will be dynamically assigned from the pid


    def __init__(self, *args, **kwargs):
        columns = self._reservedColumns
        super().__init__(columns, *args, **kwargs)
        self._applyID()


    def _applyID(self):
        '''
        :return: DF with an unique ID for each row.
        '''
        self[mv._ID] = self[mv._ID].apply(_getID, args=[self[mv._ID].values,])

    def _setIndexFromPids(self, referencePeaks):
        # Add all rows to the DF from the reference peaks Pids.
        for idx, referencePeak in enumerate(referencePeaks):
            newRowDF = self.getRowTemplate()
            newRowDF[mv.Reference_PeakPid] = referencePeak.pid
            self.loc[idx] = newRowDF
        self.set_index(mv.Reference_PeakPid, inplace=True, drop=False)

    def _getColumnsByPrefix(self, prefix:str):
        '''
        :param prefix: str. One of column header prefix like Reference_
        :return: list of str. List of column headers containing the prefix in their name.
        '''
        columns = [i for i in self._reservedColumns if prefix in i]
        return columns



########################################################################################################################
######################################## run-time calculations #########################################################
########################################################################################################################

def unlinkReferencePeak(df, index):
    '''
    remove all values relative to the reference peak in a selected row
    :return: df same shape but without the reference columns.

    '''
    referenceColumns = df._getColumnsByPrefix(mv.Reference_)
    df.set_index(df[mv._ID], inplace=True, drop=False)
    row = df.getRowByIndex(index)
    newRow = row.copy()
    df = df.drop(index)  # remove the old row
    newRow[referenceColumns] = [''] * len(referenceColumns) # clear the reference values
    df = df.append(newRow, ignore_index=False) # insert the new row(s) in the main df
    df.__class__ = PeakMatches1D
    return df

def linkReferenceByPid(df, index, refPeakPid, project=None, targetPeakPid=None, controlPeakPid=None):
    '''
    adds the reference peak Pid to a selected row.
    If project and peaks are found within, it will also add the peak properties.
    :param index: the _ID value. unique identifier for the row
    :param refPeakPid:  reference peak pid
    :param targetPeakPid: target PeakPid to link to the reference
    :param controlPeakPid: target PeakPid to link to the reference
    :return: amended dataFrame
    '''

    referenceColumns = df._getColumnsByPrefix(mv.Reference_)
    df.set_index(df[mv._ID], inplace=True, drop=False)
    row = df.getRowByIndex(index)
    row = row.copy() # needes to be a copy to modify it, or will get warnings.
    df = df.drop(index) # remove the old row
    row[referenceColumns] = ['']*len(referenceColumns)
    row[mv.Reference_PeakPid] = refPeakPid # modify it
    # fill properties:
    if project:
        refPeak = project.getByPid(refPeakPid)
        if refPeak:
            row[mv.Reference_PeakListPid] = refPeak.peakList.pid
            row[mv.Reference_PeakPosition] = refPeak.position[0]
            row[mv.Reference_PeakHeight] = refPeak.height
            row[mv.Reference_PeakVolume] = refPeak.volume
            row[mv.Reference_PeakLw] = refPeak.lineWidths[0]

    df = df.append(row, ignore_index=False)  # insert the new row(s) in the main df
    df.__class__ = PeakMatches1D
    return df

def getRowsFromPids(df, refPeakPid=None, targetPeakPid=None, controlPeakPid=None):
    '''
    get a masked df where just the selected pids are present
    :return: masked df

    '''

    df.set_index(df[mv._ID], inplace=True, drop=False)
    masks = []
    for header, value in zip([mv.Reference_PeakPid, mv.Target_PeakPid, mv.Control_PeakPid ],
                             [refPeakPid, targetPeakPid, controlPeakPid]):
        if value is not None:
            masks.append(df[header] == value)
    masks = []
    for header, value in zip([mv.Reference_PeakPid, mv.Target_PeakPid, mv.Control_PeakPid],
                             [refPeakPid, targetPeakPid, controlPeakPid]):
        if value is not None:
            masks.append([header, value])
    if len(masks)==0: return PeakMatches1D()
    masked = [(df[masks[i][0]] == masks[i][1]) for i in range(len(masks))]
    mask = reduce(np.logical_and, masked)
    indices = df.index[mask].tolist()
    maskedRows = df[mask]
    maskedRows.__class__ = PeakMatches1D
    return maskedRows

def _onReferencePeakChange(df, referencePeak, useTargetPeakForDeltaShift=True, rebuildAll=True):
    '''
    # find all rows where the peak pid is present
    # replace old value with new value
    # recalculate scores
    :param df:
    :param peak:
    :param rebuildAll:
    :return: amended df
    '''
    maskedDf = getRowsFromPids(df, referencePeak.pid)
    referenceColumns = df._getColumnsByPrefix(mv.Reference_)
    df.set_index(df[mv._ID], inplace=True, drop=False)
    for index, row in df.iterrows():
        row = row.copy()  # needes to be a copy to modify it, or will get warnings.
        df = df.drop(index)  # remove the old row
        row[referenceColumns] = [''] * len(referenceColumns)
        row[mv.Reference_PeakPid] = referencePeak.pid  # modify it
        # fill properties:
        row[mv.Reference_PeakListPid] = referencePeak.peakList.pid
        row[mv.Reference_PeakPosition] = referencePeak.position[0]
        row[mv.Reference_PeakHeight] = referencePeak.height
        row[mv.Reference_PeakVolume] = referencePeak.volume
        row[mv.Reference_PeakLw] = referencePeak.lineWidths[0]
        if useTargetPeakForDeltaShift:
            row[mv.Reference_DeltaShift] = row[mv.Reference_PeakPosition] - row[mv.Target_PeakPosition].round(3)
            row[mv.Reference_AbsDeltaShift] = row[mv.Reference_DeltaShift].abs()
        df = df.append(row, ignore_index=False)  # insert the new row(s) in the main df
    df.__class__ = PeakMatches1D
    return df

def _onObjectDeletion(df, object):
    '''
    # find all rows where the object pid is present
    # delete object properties from row
    # recalculate scores
    :param df:
    :return: amended df
    '''

def _getDFforReference(df, referencePid):
    '''
    :param referencePid:
    :return: a dataframe containing info relative to a reference from the main df (containing all screening data)
    '''
    return df[df[mv.Reference_Pid] == referencePid]

def _applyReferenceScoreCalcMode(referenceDf, referenceScoreCalcMode='sum'):
    '''

    :param referenceDf: series containing floats relative to a score.
    :param referenceScoreCalcMode: str. one of:  min, max, std, mean, sum
    :return: a float or None
    '''
    if referenceScoreCalcMode in ['min', 'max', 'std', 'mean', 'sum']:
        func = getattr(referenceDf, referenceScoreCalcMode)
        if func is not None:
            return func()
    if referenceScoreCalcMode == 'weighted':
        return _weightedScore(referenceDf.values)

def _updateReferenceDFfromMainDF(reference, referenceDf, referenceMatches1DRow,  project,
                                 referenceDeltaScoreCalcMode='sum'):

    referenceMatches1DRow[mv.Reference_Name] = reference.name
    referenceMatches1DRow[mv.Reference_Score] = _applyReferenceScoreCalcMode(
        referenceDf[mv.SpectrumHit_PeakScore], referenceDeltaScoreCalcMode)
    referenceMatches1DRow[mv.Reference_isConfirmed] = referenceDf[mv.Reference_PeakIsConfirmed].all()
    referenceMatches1DRow[mv.Reference_MatchedStatus] = _calculatePercPeakMatch(referenceDf, project)
    if len(referenceDf[mv.SpectrumHit_Name].values) > 0:
        referenceMatches1DRow[mv.SpectrumHit_Name] = referenceDf[mv.SpectrumHit_Name].values[0]
    if len(referenceDf[mv.Sample_Name].values) > 0:
        referenceMatches1DRow[mv.Sample_Name] = referenceDf[mv.Sample_Name].values[0]
    if len(referenceDf[mv.ExperimentType_Name].values) > 0:
        referenceMatches1DRow[mv.ExperimentType_Name] = referenceDf[mv.ExperimentType_Name].values[0]

def buildReferencesDataFrame(df, references, project, referenceDeltaScoreCalcMode='sum', scaleDeltaScores=False):
    '''

    :param df: PeakMaches1D. main df containing all the info from an automated calculation
    :param references: spectra used as references in the screening calculation
    :param project:
    :param referenceDeltaScoreCalcMode: method to use for calculating the total score for a reference based on single
                                        matched peaks to the control/target deltaScore
    :param scaleDeltaScores: rescale to have values 0-1
    :return:
    '''
    df.__class__ = PeakMatches1D

    referenceMatches1D = ReferenceMatches1D()
    referenceMatches1D._setIndexFromPids(references)

    for reference in references:
        # filter input DF by reference pid (if not any matches and the reference not in DF, then append empty rows)
        referenceDf = _getDFforReference(df, reference.pid)
        referenceMatches1DRow = referenceMatches1D.getRowByIndex(reference.pid)
        _updateReferenceDFfromMainDF(reference=reference, referenceDf=referenceDf,
                                     referenceMatches1DRow=referenceMatches1DRow,  project=project,
                                     referenceDeltaScoreCalcMode=referenceDeltaScoreCalcMode,
                                     )

    if scaleDeltaScores:
        scaledValues =_normaliseArray(referenceMatches1D[mv.Reference_Score].values)
        referenceMatches1D[mv.Reference_Score] = scaledValues
    referenceMatches1D[mv.Serial] = np.arange(1, len(references)+1)
    return referenceMatches1D

def _calculatePercPeakMatch(df, project):
    '''
    :param df:
    :param peaks:
    :return:  float. calculate how many peaks they have been matched out of the total available in the peaklist
    '''
    peakListPids = df[mv.Reference_PeakListPid].values
    if len(peakListPids)>0:
        peakList = project.getByPid(peakListPids[0])
        if peakList:
            peaks = peakList.peaks
            availPeaks = len(peaks)
            foundMatches = len(df[mv.Reference_PeakPid].unique())
            if foundMatches == 0: return 0.0
            return foundMatches/availPeaks
    return 0.0

def _applyFuncToDf(df, header1:str, header2:str, resultHeader:str, func) -> pd.DataFrame:
    '''

    :param df: pd.DataFrame. the dataframe of interest, E.G. PeakMatches1D
    :param header1: str. header name for the column containing the first array. E.G. controlPeak heights
    :param header2: str. header name for the column containing the second array. E.G. targetPeak heights
    :param resultHeader: str. header name where to add the results. existing header or will create a new one.
    :param func: the function to apply to the arrays to get the desired result. E.G. percentageChange. The function must take two args.
    :return: df
    '''
    if pd.Series([header1, header2]).isin(df.columns).all():
        df[resultHeader] = func(df[header1], df[header2])
    return df

def reCalculateDeltaScores(df, header1, header2, func):
    '''
    Recalculates the single peak deltaScore based on the column values in header1 and header2.
    :param df:
    :param header1: str. column header present in the PeakMatches df. e.g Control_PeakHeight
    :param header2: str. same as header1
    :param func: callable. One of [simpleRatio, simplePercentageChange, percentageChange, efficiencies]
    :return: the amended df
    '''
    allowedFuncs = list(CalculationEngines.values())
    if func in allowedFuncs:
        df = _applyFuncToDf(df, header1, header2, mv.SpectrumHit_PeakScore, func)
    return df

def reCalculateDeltaScoresFromEval(df, header1, header2, text):
    '''
    Recalculates the single peak deltaScore based on the column values in header1 and header2 and an eval text.
    :param df:
    :param header1: str. column header present in the PeakMatches df. e.g Control_PeakHeight
    :param header2: str. same as header1
    :param func: callable. One of [simpleRatio, simplePercentageChange, percentageChange, efficiencies]
    :return: the amended df
    '''
    V1 = df[header1]
    V2 = df[header2]

    try:
        if pd.Series([header1, header2]).isin(df.columns).all():
            result = eval(str(text).upper())
            df[mv.SpectrumHit_PeakScore] = result
    except Exception as err:
        getLogger().warn('Function not understood: %s. Use a Python syntax and the variables'
                         ' V1 and V2 for the Control and Target peak property. Error: %s' %(text, err))

    return df

def reCalculateDeltaScoresByMode(df, mode=mv.Height, useControlAsFirstArg = True, func=simpleRatio):
    '''
    Recalculates the single peak deltaScore based on the peak property.
    :param df:
    :param mode: str. One of: mv.Height/LW/Volume
    :param useControlAsFirstArg: bool. if the Peak property of the Control spectrum will be used as first argument
                                in the calculation equation
    :param func: callable. One of [simpleRatio, simplePercentageChange, percentageChange, efficiencies]
    :return: the amended df
    '''
    modes = {
             mv.Height: (mv.Control_PeakHeight, mv.Target_PeakHeight),
             mv.LW: (mv.Control_PeakLw, mv.Target_PeakLw),
             mv.Volume: (mv.Control_PeakVolume, mv.Target_PeakVolume)
            }
    if mode not in modes:
        getLogger().warn('Mode not available. use one of: "%s". ' % ', '.join(list(modes.keys())))
        return df
    header1, header2 = modes.get(mode)
    if isinstance(func, str):
        df = reCalculateDeltaScoresFromEval(df, header1, header2, func)
        return df
    if useControlAsFirstArg:
        df = reCalculateDeltaScores(df, header1, header2, func)
    else:
        df = reCalculateDeltaScores(df, header2, header1, func)
    return df

def _reCalculateReferenceMatchingStatus(df):
    '''
    calculate how many peak for reference spectrum has been matched to the control/target peak.
    '''
    return df

def _getID(value, currrentValues):
    import uuid
    if not pd.isna(value):  # there is already an ID, don't change it.
        return value
    id = uuid.uuid4()
    shortID = str(id).split('-')[-1]
    while shortID in currrentValues:
        shortID = _getID(value, currrentValues)
    return str(shortID)


#### TODO: convert this in a subclass of Dataset (e.g. Structure Ensemble)?

def newMatchingDataSet(project, name):
    dataFrame = PeakMatches1D()
    return _newDSfromDF(dataFrame, project, name)

def getDataFrameFromMatchingDataset(dataset):
    '''
    Get a screening matching Dataframe from a ccpn Dataset.
    The dataFrame containing the Matching Pandas DataFrame is stored in the Data object of a dataset.
    Data is named with the uuid defined in the MatchingVariable file.
    The actual dataframe is stored in the Data dict and retrieved with the dataset uuid.
    '''
    if dataset:
        data = dataset.getData(dataset.uuid)
        if data:
            df = data.parameters.get(dataset.uuid)
            if isinstance(df, pd.DataFrame):
                return df

def _newDSfromDF(dataFrame, project, dsName):
    dataSet = project.newDataSet(title=dsName, uuid=mv.DSkey)
    ccpnData = dataSet.newData(name=dataSet.uuid, attachedObjectPid=dataSet.pid)
    ccpnData.setParameter(dataSet.uuid, dataFrame)
    return dataSet

def _getScreeningDataSets(project):
    '''
    :return: a list of Datasets containing the specific uuid. These are used for storing screening dataFrames.
    '''
    return [ds for ds in project.dataSets if ds.uuid == mv.DSkey]

