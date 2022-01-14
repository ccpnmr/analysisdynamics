"""

    This file contains the core DataFrames used in AnalysisScreen.
    The main and most important DataFrame is the PeakMatches1D.
    This DataFrame is stored/accessed via the DataTable V3 core object.
    By interrogating the PeakMatches1D, new DataFrames are then created on-the-fly, such as the ReferenceMatches1D
    and SamplesMatches1D.
    Those dataframes are then used for populating the GUI HitAnalysis module etc.

    All calculations and routines are applied to PeakMatches1D only. Functions are located in the HitAnalysisLib file.

"""

#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2022"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2022-01-14 19:42:25 +0000 (Fri, January 14, 2022) $"
__version__ = "$Revision: 3.0.4 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2020-05-15 09:30:25 +0000 (Fri, May 15, 2020) $"
#=========================================================================================
# Start of code
#=========================================================================================
import collections
import typing
import numpy as np
import pandas as pd
from collections import OrderedDict as od
from pandas.core.dtypes.inference import is_hashable
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching import MatchingVariables as mv
from ccpn.core._implementation.DataFrameABC import DataFrameABC
from ccpn.util.Logging import getLogger



class MatchesDataFrameBC(pd.DataFrame):
    """
    Base class for matches dataFrame object.
    Pandas dataFrame (df) object containing reserved namespaces for a specific analysis.
    This dataFrame can be be stored in a Data object as parameter. N.B. Data are StructureData's children.
    """

    parameterDataKey = 'dataKey' # Optional, used has key identifier in a Data object, when saved in a dataset

    # _reservedColumns: columns names
    # Key:   str, columnName in camelCase without spaces.
    # It will appear in the table and can be directly accessed from the df, e.g. df.columnName
    # Value: any of int, float, str, list or None
    _reservedColumns = od((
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
            super().__setitem__(key, value)

        else:
            # TODO add with undo features?
            super().__setitem__(key, value)
    #
    def __getitem__(self, key):
        """
        Subclass to avoid hard crashes if a requested a column header which is not present in the dataFrame.
        If a header is not present, then an empty (nans) dataframe is returned for that key.
        This will enable future back compatibilities. When changing reserved names,
        older dataframes can crash or not load correctly, example in GUI modules.
        """
        if is_hashable(key):
            if not key in self.columns:
                # TODO add checker for a missing key which was used in the past so try to map to the new version if possible
                emptyValues = np.full(self.shape[0], np.nan)
                result = pd.DataFrame(emptyValues, columns=[key], index=self.index)
                getLogger().warn('Requested header (%s) is not available in the current DataFrame.' %key)
            else:
                result = super().__getitem__(key)
            return result
        else:
            try:
                return super().__getitem__(key)
            except:
                getLogger().warn('Requested header (%s) is not available in the current DataFrame.' % key)


    def getRowTemplate(self) -> collections.OrderedDict:
        """
        :return: a copy of the reserved columns as orderedDict. Used for adding a new row to the dataFrame
        :rtype:
        """
        return self._reservedColumns.copy()

    def getRowByIndex(self, ix):
        """
        get a row by  index label using .loc method.
        dataFrame is assumed to be index by strings
        :param ix: str, a value to identify the index
        :return: a series row for the relative index label
        """
        ix = str(ix)
        if ix in self.index:
            row = self.loc[ix]
            return row
        else:
            getLogger().debug('Index %s not found in data' % ix)
            return

    def _setIndexFromPids(self, pids):
        """
        Overridden in subclasses. Set the dataframe index from the pid columns
        :param pids: list of strings
        :return: None
        """
        pass

    def addRowFromDict(self, theDict):
        pass

    def newRow(self):
        """
        :return: append an empty row to the end and return the amended dataFrame and the new row.
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.HitAnalysisLib import _getUniqueID
        row = pd.Series(self.getRowTemplate(), name=_getUniqueID())
        df = self.append(row, ignore_index=False)
        return df, row


    def addColumn(self, *args):
        pass

    def removeRow(self, *args):
        # use df.drop
        pass


#####################################################################################################################
#########################################  PeakMatches1D ############################################################
#####################################################################################################################

class PeakMatches1D(MatchesDataFrameBC):
    """
    The main dataFrame object containing reserved namespaces for 1D peak matches used in AnalysisScreen.
    This DataFrame is not used directly in any GUI/UI, it only functions as storage (see above module description).
    """
    _reservedColumns = od(())
    _peakProperties = od((i + mv.Peak + j, None) for j in mv.SuffixPeakProperties for i in mv.CommonPrefixes)
    _peakPids = od((i + mv.Peak + mv.Pid, None) for i in mv.CommonPrefixes)
    _peakListPids = od((i + mv.PeakList + mv.Pid, None) for i in mv.CommonPrefixes)
    _spectrumPids = od((i + mv.Pid, None) for i in mv.CommonPrefixes)
    _spectrumColours = od((i + mv.Colour, None) for i in mv.CommonPrefixes)

    _reservedColumns.update(_peakProperties)
    _reservedColumns.update(_peakPids)
    _reservedColumns.update(_peakListPids)
    _reservedColumns.update(_spectrumPids)
    _reservedColumns.update(_spectrumColours)
    _reservedColumns.update(od((
                                ## scores
                                (mv.Reference_PeakDeltaShift, None),
                                (mv.Reference_PeakAbsDeltaShift, None),
                                (mv.Reference_PeakIsConfirmed, False),
                                (mv.SpectrumHit_PeakDeltaShift, None),
                                (mv.SpectrumHit_PeakAbsDeltaShift, None),
                                (mv.SpectrumHit_PeakScore, None),
                                (mv.SpectrumHit_PeakDisplacementScore, None),
                                (mv.Reference_PeakMatchScore, None),
                                (mv.Reference_MatchScore, None),
                                (mv.Reference_Similarity, None),
                                (mv.Reference_Comment, None),
                                (mv.Reference_ShiftedOverTolerance, None),
                                (mv.Reference_Flag_Colour, None),
                                (mv.Reference_Flag_Label, None),
                                (mv.SpectrumHit_Score, None),
                                (mv.SpectrumHit_DisplacementScore, None),
                                ## Names
                                (mv.Sample_Name, None),
                                (mv.SpectrumHit_Name, None),
                                (mv.ExperimentType_Name, None),
                                (mv.Reference_SubstanceName, None),
                                (mv.Reference_SubstancePid, None),

                                ## Private tags
                                (mv._ID, None),
                                (mv._IsPlaceHolder, False)
                              ))
                            )

    parameterDataKey = 'PeakMatches1D' # it will be dynamically assigned from the pid

    def __init__(self, *args, **kwargs):
        columns = self._reservedColumns
        super().__init__(columns, *args, **kwargs)
        self._applyID()

    def _applyID(self):
        """
        :return: DF with an unique ID for each row.
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.HitAnalysisLib import _getUniqueID, _getID

        self[mv._ID] = self[mv._ID].apply(_getID, args=[self[mv._ID].values,])

    def _setIndexFromPids(self, referencePeaks):
        # Add all rows to the DF from the reference peaks Pids.
        for idx, referencePeak in enumerate(referencePeaks):
            newRowDF = self.getRowTemplate()
            newRowDF[mv.Reference_PeakPid] = referencePeak.pid
            self.loc[idx] = newRowDF
        self.set_index(mv.Reference_PeakPid, inplace=True, drop=False)

    def _getColumnsByPrefix(self, prefix:str):
        """
        :param prefix: str. One of column header prefix like Reference_
        :return: list of str. List of column headers containing the prefix in their name.
        """
        columns = [i for i in self._reservedColumns if prefix in i]
        return columns

    def newRow(self):
        """
        :return: append an empty row to the end and return the amended dataFrame and the new row.
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.HitAnalysisLib import _getUniqueID

        _id = _getUniqueID()
        row = pd.Series(self.getRowTemplate(), name=_id)
        row[mv._ID] = _id
        df = self.append(row, ignore_index=False)
        return df, row

#####################################################################################################################
######################################  ReferenceMatches1D  #########################################################
#####################################################################################################################

class ReferenceMatches1D(MatchesDataFrameBC):
    """

    Pandas dataFrame (df) object containing reserved namespaces for 1D peak matches used in
    AnalysisScreen.
    This dataFrame is also used for populating the Substances Score table in the HitAnalysis module
    """

    parameterDataKey = mv.Matches1Dname

    _reservedColumns = od((
                            # Basics info
                            (mv.Serial, ''),
                            (mv.Reference_Name, ''),
                            (mv.Reference_SubstanceName, ''),
                            (mv.Reference_Score, None),
                            (mv.Reference_DisplacementScore, None),
                            (mv.SpectrumHit_Name, ''),
                            (mv.SpectrumHit_Score, None),
                            (mv.SpectrumHit_DisplacementScore, None),
                            (mv.Sample_Name, ''),
                            (mv.ExperimentType_Name, ''),
                            # more scores
                            (mv.SNR, None),
                            (mv.Reference_isConfirmed, None),
                            (mv.Reference_MatchedStatus, None),
                            (mv.Reference_Level, None),
                            (mv.Reference_MatchScore, None),
                            (mv.Reference_Relative_SNR, None),
                            # pids
                            (mv.Reference_Pid, None),
                            (mv.Reference_SubstancePid, ''),
                            (mv.Reference_PeakListPid, None),
                            (mv.Control_Pid, None),
                            (mv.Target_Pid, None),
                            (mv.Displacer_Pid, None),
                            # others
                            (mv.Reference_Colour, None),
                            (mv.Reference_Flag_Colour, None),
                            (mv.Reference_Flag_Label, None),
                            (mv.Reference_Comment, None),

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

#####################################################################################################################
######################################   SamplesMatches1D   #########################################################
#####################################################################################################################

class SamplesMatches1D(MatchesDataFrameBC):
    """
    Pandas dataFrame (df) object containing reserved namespaces for 1D peak matches used in
    AnalysisScreen.
    This dataFrame is used also for populating the table in the HitAnalysis module
    """

    parameterDataKey = mv.Matches1Dname

    _reservedColumns = od((
                            # Basics info
                            (mv.Serial, ''),
                            (mv.SpectrumHit_Name, ''), # SpectrumHit -> as the target spectrum
                            (mv.SpectrumHit_Score, None),
                            (mv.SpectrumHit_DisplacementScore, None),
                            (mv.Sample_Name, ''),
                            (mv.ExperimentType_Name, ''),
                            (mv.SpectrumHit_MatchScore, ''),
                            (mv.SpectrumHit_MatchedStatus, ''),
                            # more scores
                            (mv.SNR, None),
                            # pids
                            (mv.Control_Pid, None),
                            (mv.Target_Pid, None),
                            (mv.Displacer_Pid, None),
                            # others
                            (mv.Comment, None),
                          ))

    def __init__(self, *args, **kwargs):
        columns = self._reservedColumns
        super().__init__(columns, *args, **kwargs)

    def _setIndexFromPids(self, targetSpectra):
        # Add all rows to the DF from the reference  Pids.
        for idx, sp in enumerate(targetSpectra):
            newRowDF = self.getRowTemplate()
            newRowDF[mv.Target_Pid] = sp.pid
            self.loc[idx] = newRowDF
        self.set_index(mv.Target_Pid, inplace=True, drop=False)


#####################################################################################################################
######################################      SGDataFrame     #########################################################
#####################################################################################################################


class SGDataFrame(MatchesDataFrameBC):
    """
    Pandas dataFrame (df) object containing reserved namespaces for SpectrumGroups pids used in the
    screening matching calculations.
    This dataFrame is used in the HitAnalysis module
    """
    parameterDataKey = mv.SGpids
    _reservedColumns = od((
                           # pids
                           (mv.Reference_SgPid, None),
                           (mv.Control_SgPid, None),
                           (mv.Target_SgPid, None),
                           (mv.Displacer_SgPid, None),
                          ))

    def __init__(self, *args, **kwargs):
        columns = self._reservedColumns
        super().__init__(columns, *args, **kwargs)
