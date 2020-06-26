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
import collections
import numpy as np
from functools import reduce, wraps
import time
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
################################################ Reference Matches 1D###################################################
########################################################################################################################

#  1D namespaces for creating the Screening MatchesDataFrame obj

Pid = 'Pids'
ReferenceName = 'References'                              # -> Str   | name of the spectrum used as reference
SpectrumHitName = 'SpectrumHits'                          # -> Str   | name of the spectrum used to identified the hits. Like STDs of sample with target
ReferencePeakListName = 'Reference\nPeakLists'            # -> Str   | name of the peakList used for calculating the peak Matches
SpectrumHitPid = SpectrumHitName+'_'+Pid                  # -> Str   | Pid needed for getting the ccpn object
ReferencePid = ReferenceName+'_'+Pid                      # -> Str   | Pid needed for getting the ccpn object
ReferencePeakListPid = ReferencePeakListName+'_'+Pid      # -> Str   | Pid needed for getting the ccpn object
SampleName = 'SampleNames'                                # -> Str   | name of the sample
ExperimentTypeName = 'ExperimentTypes'                    # -> Str   | name of ccpn ExperimentType
SpectrumHitMerit = 'SpectrumHit\nTotalScores'             # -> Float | score like efficiency for each spectrumHit/sample
ReferenceTotalScore = 'Reference\nTotalScores'            # -> float | score from peak Merits
ReferenceTotalPeaksCount = 'Reference\nPeakCounts'        # -> Int   | tot count of peak per each reference spectrum identified as hit.
ReferenceLevel = 'Levels'                                 # -> Int   | the hit level based on  how many experiment type the reference has appeared to be a hit.
OtherExpHits = 'Others'                                   # -> str   | Other experiment types the reference has appeared to be a hit.
SNR = 'SNRs'                                              # -> Float | signal-to-noise ration for the spectrumHit
MatchesScore = 'MatchesScores'                            # -> Float | score  each reference to the hit
ReferencePeakPositions = 'AllPeak\nPositions'             # -> list  | list of reference 1D peak position
DeltaPositions = 'AllDelta\nPositions'                    # -> list  | list of Delta positions between reference peak and target peak
ReferencePeakMerits = 'AllPeak\nMerits'                   # -> list  | list of single figure of merits
Matches1Dname = 'matches1D'                               # -> str   |  key identifier for Data object

class ReferenceMatches1D(MatchesDataFrame):
    """

    Pandas dataFrame (df) object containing reserved namespaces for 1D peak matches used in
    AnalysisScreen.
    This dataFrame is stored in a Data object as parameter. N.B. Data are DataSets children.
    This dataFrame is used for populating the table in the HitAnalysis module


    """

    parameterDataKey = Matches1Dname

    _reservedColumns = collections.OrderedDict((

        # Basics info
        (ReferenceName, ''),
        (ReferenceTotalScore, None),
        (SpectrumHitName, ''),
        (SpectrumHitMerit, None),
        (SampleName, ''),
        (ExperimentTypeName, ''),

        # more scores
        (SNR, None),
        (ReferenceTotalPeaksCount, None),
        (ReferenceLevel, None),
        (OtherExpHits, None),
        (MatchesScore, None),

        # lists of values
        (ReferencePeakPositions, None),
        (ReferencePeakMerits, None),
        (DeltaPositions, None),

        # pids
        (SpectrumHitPid, None),
        (ReferencePid, None),
        (ReferencePeakListPid, None),

    ))

    def __init__(self, *args, **kwargs):
        columns = self._reservedColumns
        super().__init__(columns, *args, **kwargs)

    def _setIndexFromPids(self, references):
        # Add all rows to the DF from the reference  Pids.
        for idx, reference in enumerate(references):
            newRowDF = self.getRowTemplate()
            newRowDF[ReferencePid] = reference.pid
            self.loc[idx] = newRowDF
        self.set_index(ReferencePid, inplace=True, drop=False)


########################################################################################################################
########################################## PeakMatches1D ###############################################################
########################################################################################################################
Reference_ = 'Reference_'                                 # Prefix: Used to create and query headers, e.g. when un-linking matches
Control_ = 'Control_'                                     # Prefix: Used to create and query headers when un-linking matches
Target_ = 'Target_'                                       # Prefix: Used to create and query headers when un-linking matches
Peak = 'Peak'
PeakList = 'PeakList'
_ID = '_ID'                                               # -> str.  | Private. Used to create a unique row identifier
Reference_PeakPid = Reference_ + Pid                      # -> Str   | peak pid for the reference Peak
Control_PeakPid = Control_+Pid                            # -> Str   | peak pid for the contral spectrum peak which has been matched to the reference Peak
Target_PeakPid = Target_+Pid                              # -> Str   | peak pid for the target spectrum peak which has been matched to the reference Peak
Target_PeakListPid = Control_+PeakList+Pid                # -> Str   | peakList pid used for the target spectrum. Used to group the dataframe
Reference_PeakListPid = Reference_+PeakList+Pid           # -> Str   | peakList pid used for the reference spectrum. Used to group the dataframe


##
Reference_PeakPosition = Reference_+'PeakPositions'       # -> Float | position of the reference peak
Reference_PeakHeight = Reference_+'PeakHeights'           # -> Float | Height of the reference peak
Reference_PeakVolume = Reference_+'PeakVolumes'           # -> Float | Volume of the reference peak
Reference_PeakLw = Reference_+'PeakLWs'                   # -> Float | Lw of the reference peak
##
Target_PeakPosition = Target_+'PeakPositions'             # -> Float | position of the target peak
Target_PeakHeight = Target_+'PeakHeights'                 # -> Float | Height of the target peak
Target_PeakVolume = Target_+'PeakVolumes'                 # -> Float | Volume of the target peak
Target_PeakLw = Target_+'PeakLWs'                         # -> Float | Lw of the target peak
##
Control_PeakPosition = Control_+'PeakPositions'           # -> Float | position of the control peak
Control_PeakHeight = Control_+'PeakHeights'               # -> Float | Height of the control peak
Control_PeakVolume = Control_+'PeakVolumes'               # -> Float | Volume of the control peak
Control_PeakLw = Control_+'PeakLWs'                       # -> Float | Lw of the control peak

## scores ## --> calculated 'on-the-fly'
Reference_DeltaShift = Reference_+'DeltaShifts'             # -> Float | deltas in positions between the reference peak and the control/target peak
Reference_AbsDeltaShift = Reference_+'|DeltaShifts|'        # -> Float | abs deltas in positions
ControlTarget_DeltaShift = 'ControlTarget_DeltaShifts'      # -> Float | deltas in positions between the reference peak and the control/target peak
ControlTarget_AbsDeltaShift = '|ControlTarget_DeltaShifts|' # -> Float | abs deltas in positions
SingleScore = Reference_+'SingleScore'                      # -> Float | single peak merit, derived from the screening calculation method, e.g. %change in peak Intensity, Volume or LW between the control/target peak
MatchScore = Reference_+'MatchScores'                       # -> Float | single peak matching score between the reference peak and the control/target peak
Similarity = Reference_+'LineShapeSimilarities'             # -> Float | similarity score based on the lineshape calculation mode between the reference peak and the control/target peak
ShiftedOverTolerance = Reference_+'ShiftedOverTolerances'   # -> Bool  | when the matched (reference-control/target) peak has shifted over a given tolerance


class PeakMatches1D(MatchesDataFrame):
    """
    Pandas dataFrame (df) object containing reserved namespaces for 1D peak matches used in
    AnalysisScreen.
    This dataFrame is stored in a Data object as a parameter. N.B. Data are DataSets children.
    This dataFrame is used for populating a sub Table in the HitAnalysis module.

    """

    parameterDataKey = 'PeakMatches1D' # it will be dynamically assigned from the pid

    _reservedColumns = collections.OrderedDict((

        # peaks
        (Reference_PeakPosition, None),
        (Reference_PeakHeight, None),
        (Reference_PeakVolume, None),
        (Reference_PeakLw, None),
        (Target_PeakPosition, None),
        (Target_PeakHeight, None),
        (Target_PeakVolume, None),
        (Target_PeakLw, None),
        (Control_PeakPosition, None),
        (Control_PeakHeight, None),
        (Control_PeakVolume, None),
        (Control_PeakLw, None),
        # scores
        (Reference_DeltaShift, None),
        (Reference_AbsDeltaShift, None),
        (ControlTarget_DeltaShift, None),
        (ControlTarget_AbsDeltaShift, None),
        (SingleScore, None),
        (MatchScore, None),
        (Similarity, None),
        (ShiftedOverTolerance, None),
        # pids
        (Reference_PeakPid, None),
        (Control_PeakPid, None),
        (Target_PeakPid, None),
        (Reference_PeakListPid, None),
        (Target_PeakListPid, None),
        # ID
        (_ID, None),
                                            ))

    def __init__(self, *args, **kwargs):
        columns = self._reservedColumns
        super().__init__(columns, *args, **kwargs)
        self._applyID()


    def _applyID(self):
        '''
        :return: DF with an unique ID for each row.
        '''
        self[_ID] = self[_ID].apply(_getID, args=[self[_ID].values,])

    def _setIndexFromPids(self, referencePeaks):
        # Add all rows to the DF from the reference peaks Pids.
        for idx, referencePeak in enumerate(referencePeaks):
            newRowDF = self.getRowTemplate()
            newRowDF[Reference_PeakPid] = referencePeak.pid
            self.loc[idx] = newRowDF
        self.set_index(Reference_PeakPid, inplace=True, drop=False)

    def _getColumnsByPrefix(self, prefix:str):
        '''
        :param prefix: str. One of column header prefix like Reference_
        :return: list of str. List of column headers containing the prefix in their name.
        '''
        columns = [i for i in self._reservedColumns if prefix in i]
        return columns


    def unlinkReference(self, index):
        '''
        remove all values relative to the reference peak in a selected row
        :return: df same shape but without the reference columns.

        '''
        df = self
        referenceColumns = df._getColumnsByPrefix(Reference_)
        df.set_index(df[_ID], inplace=True, drop=False)
        row = df.getRowByIndex(index)
        newRow = row.copy()
        df = df.drop(index)  # remove the old row
        newRow[referenceColumns] = [''] * len(referenceColumns) # clear the reference values
        df = df.append(newRow, ignore_index=False) # insert the new row(s) in the main df
        df.__class__ = PeakMatches1D
        return df


    def getRowsFromPids(self, refPeakPid=None, targetPeakPid=None, controlPeakPid=None):
        '''
        get a masked df where just the selected pids are present
        :return: masked df

        '''
        df = self
        df.set_index(df[_ID], inplace=True, drop=False)
        masks = []
        for header, value in zip([Reference_PeakPid, Target_PeakPid, Control_PeakPid ],
                                 [refPeakPid, targetPeakPid, controlPeakPid]):
            if value is not None:
                masks.append(df[header] == value)
        masks = []
        for header, value in zip([Reference_PeakPid, Target_PeakPid, Control_PeakPid],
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

    def linkReferenceByPid(self, index, refPeakPid, project=None, targetPeakPid=None, controlPeakPid=None):
        '''
        adds the reference peak Pid to a selected row.
        If project and peaks are found within, it will also add the peak properties.
        :param index: the _ID value. unique identifier for the row
        :param refPeakPid:  reference peak pid
        :param targetPeakPid: target PeakPid to link to the reference
        :param controlPeakPid: target PeakPid to link to the reference
        :return: amended dataFrame
        '''
        df = self
        referenceColumns = df._getColumnsByPrefix(Reference_)
        df.set_index(df[_ID], inplace=True, drop=False)
        row = df.getRowByIndex(index)
        row = row.copy() # needes to be a copy to modify it, or will get warnings.
        df = df.drop(index) # remove the old row
        row[referenceColumns] = ['']*len(referenceColumns)
        row[Reference_PeakPid] = refPeakPid # modify it
        # fill properties:
        if project:
            refPeak = project.getByPid(refPeakPid)
            if refPeak:
                row[Reference_PeakListPid] = refPeak.peakList.pid
                row[Reference_PeakPosition] = refPeak.position[0]
                row[Reference_PeakHeight] = refPeak.height
                row[Reference_PeakVolume] = refPeak.volume
                row[Reference_PeakLw] = refPeak.lineWidths[0]

        df = df.append(row, ignore_index=False)  # insert the new row(s) in the main df
        df.__class__ = PeakMatches1D
        return df









########################################################################################################################
######################################## run-time calculations #########################################################
########################################################################################################################

def _applayFuncToDf(df, header1:str, header2:str, resultHeader:str, func) -> pd.DataFrame:
    '''

    :param df: pd.DataFrame. the dataframe of interest, E.G. PeakMatches1D
    :param header1: str. header name for the column containing the first array. E.G. controlPeak heights
    :param header2: str. header name for the column containing the second array. E.G. targetPeak heights
    :param resultHeader: str. header name where to add the results. existing header or will create a new one.
    :param func: the function to apply to the arrays to get the desired result. E.G. percentageChange.
    :return: df
    '''
    if pd.Series([header1, header2]).isin(df.columns).all():
        df[resultHeader] = func(df[header1], df[header2])
    return df

def _recalculateSingleScore(df):
    '''
    calculate the score for each pair control/target peak property (e.g. height).
    '''
    return df

def _reCalculateReferenceScore(df):
    '''
    calculate the score for each reference spectrum if any of its peak has been matched to the control/target peak.
    mode: any of 'height','lw','volume'
    '''
    return df

def _reCalculateSampleScore(df):
    '''
    calculate the total score for each sample based on the singleScore control/target.
    mode: any of 'height','lw','volume'
    '''
    return df

def _linkSingleScoreToReferencePeak(df):
    '''
    link the singleScore from the pair control/target peak property (e.g. height change) and give this value to
    each reference peak that has been matched. This will be then used for calculating the reference total score.
    '''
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
    return shortID
