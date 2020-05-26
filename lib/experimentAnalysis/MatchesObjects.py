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


class MatchesDataFrame(pd.DataFrame):
    """

    Base class for matches dataFrame object.
    Pandas dataFrame (df) object containing reserved namespaces for a specific analysis.
    This dataFrame can be be stored in a Data object as parameter. N.B. Data are DataSets children.

    """

    parameterDataKey = 'dataKey' # Optional, used has key identifier in a Data object, when saved in a dataFrame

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

    def getRowByIndex(self, pid):
        '''
        get a row by  index label using .loc method.
        dataFrame is assumed to be index by Pids

        :param pid: str, Ccpn Obj Pid
        :return: a dataframe row for the relative index label

        '''
        pid = str(pid)
        if pid in self.index:
            row = self.loc[pid]
            return row
        else:
            getLogger().debug('Index %s not found in data' % pid)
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
RelativeScore = 'RelativeScores'                          # -> Float | relative score per each reference spectrum identified as hit.
NormalisedScore = 'NormalisedScores'                      # -> Float | relative score per each reference spectrum identified as hit.
ReferenceTotalScore = 'TotalScores'                       # -> Float | tot score per each reference spectrum identified as hit.
SpectrumHitMerit = 'SpectrumHit\nMerits'                  # -> Float | score like efficiency for each spectrumHit/sample
ReferenceMerit = 'ReferenceMerits'                        # -> float | score from peak Merits
ReferenceTotalPeaksCount = 'Reference\nPeakCounts'        # -> Int   | tot count of peak per each reference spectrum identified as hit.
ReferenceLevel = 'Levels'                                 # -> Int   | the hit level based on  how many experiment type the reference has appeared to be a hit.
OtherExpHits = 'Others'                                   # -> str   | Other experiment types the reference has appeared to be a hit.
SNR = 'SNRs'                                              # -> Float | signal-to-noise ration for the spectrumHit
MatchesScore = 'MatchesScores'                            # -> Float | score  each reference to the hit
ControlVsTarget = 'ControlVsTargets'                      # -> Float | score  absolute percentage changes between control and target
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
        (ReferenceMerit, None),
        (SpectrumHitName, ''),
        (SpectrumHitMerit, None),
        (SampleName, ''),
        (ExperimentTypeName, ''),

        # more scores
        (SNR, None),
        (ReferenceTotalPeaksCount, None),
        (ReferenceLevel, None),
        (OtherExpHits, None),
        (NormalisedScore, None),
        (RelativeScore, None),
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


ReferencePeakPid = 'ReferencePeak_'+Pid                     # -> Str   | peak pid
MatchedPeakPid = 'MatchedPeak_'+Pid                         # -> Str   | peak pid for the target spectrum peak which has been matched to the reference Peak
ShiftedOverTolerance = 'ShiftedOver\nTolerances'            # -> Bool  | when the matched peak has shifted over a given tolerance
ReferencePeakPosition = 'Reference\nPeakPositions'          # -> Float | position of the reference peak
ReferencePeakHeight = 'Reference\nPeakHeights'              # -> Float | Height of the reference peak
ReferencePeakVolume = 'Reference\nPeakVolumes'              # -> Float | Volume of the reference peak
ReferencePeakLw = 'Reference\nPeakLWs'                      # -> Float | Lw of the reference peak
MatchedPeakPosition = 'Matched\nPeakPositions'              # -> Float | position of the matched peak
MatchedPeakHeight = 'Matched\nPeakHeights'                  # -> Float | Height of the matched peak
MatchedPeakVolume = 'Matched\nPeakVolumes'                  # -> Float | Volume of the matched peak
MatchedPeakLw = 'Matched\nPeakLWs'                          # -> Float | Lw of the matched peak
DeltaShift = 'DeltaShifts'                                  # -> Float | deltas in positions
AbsDeltaShift = '|DeltaShifts|'                             # -> Float | abs deltas in positions
PeakMerit = 'PeakMerits'                                    # -> Float | single peak merit, derived from the screening calculation method, e.g. %change in peak Intensity, Volume or LW
MatchScore = 'MatchScores'                                  # -> Float | single peak matching score
Similarity = 'LineShape\nSimilarities'                      # -> Float | similarity score based on the lineshape calculation mode


class PeakMatches1D(MatchesDataFrame):
    """

    Pandas dataFrame (df) object containing reserved namespaces for 1D peak matches used in
    AnalysisScreen.
    This dataFrame is stored in a Data object as parameter. N.B. Data are DataSets children.
    This dataFrame is used for populating a sub Table in the HitAnalysis module

    """

    parameterDataKey = 'referenceSpectrum.pid' # it will be dynamically assigned from the pid

    _reservedColumns = collections.OrderedDict((

        # scores
        (ReferencePeakPosition, None),
        (MatchedPeakPosition, None),
        (PeakMerit, None),
        (DeltaShift, None),
        (AbsDeltaShift, None),
        (MatchScore, None),
        (Similarity, None),
        (ShiftedOverTolerance, False),

        # pids
        (ReferencePeakPid, None),
        (MatchedPeakPid, None),
        (ReferencePeakListPid, None),
                                            ))

    def __init__(self, *args, **kwargs):
        columns = self._reservedColumns
        super().__init__(columns, *args, **kwargs)


    def _setIndexFromPids(self, referencePeaks):
        # Add all rows to the DF from the reference peaks Pids.
        for idx, referencePeak in enumerate(referencePeaks):
            newRowDF = self.getRowTemplate()
            newRowDF[ReferencePeakPid] = referencePeak.pid
            self.loc[idx] = newRowDF
        self.set_index(ReferencePeakPid, inplace=True, drop=False)




########################################################################################################################
############################################### Testing ################################################################
########################################################################################################################

def _testMatches1D():
    from numpy.random import randint
    df = ReferenceMatches1D()

    for i in range(10):
        newRow = df.getRowTemplate()
        newRow[ReferenceName] = 'ReferenceName_' + str(i)
        newRow[ReferenceMerit] = randint(10)
        newRow[SpectrumHitName] = 'SpectrumHitName_' + str(i)
        newRow[SpectrumHitMerit] = randint(10)
        newRow[SampleName] = 'SampleName_' + str(i)
        newRow[ExperimentTypeName] = 'H'

        # more scores
        newRow[SNR] = randint(10)
        newRow[ReferenceTotalPeaksCount] = randint(10)
        newRow[ReferenceLevel] = randint(10)
        newRow[OtherExpHits] = randint(10)
        newRow[NormalisedScore] = randint(10)
        newRow[RelativeScore] = randint(10)
        newRow[MatchesScore] = randint(10)

        # lists of values
        newRow[ReferencePeakPositions] = [randint(5)] * 5
        newRow[ReferencePeakMerits] = [randint(5)] * 5
        newRow[DeltaPositions] = [randint(5)] * 5

        # pids
        newRow[SpectrumHitPid] = 'SpectrumHitPid_' + str(i)
        newRow[ReferencePid] = 'SpectrumHitPid_' + str(i)
        newRow[ReferenceMerit] = randint(10)
        df.loc[i] = newRow
    return df

