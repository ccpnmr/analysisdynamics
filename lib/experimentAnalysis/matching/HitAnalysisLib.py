#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2021-04-19 18:35:04 +0100 (Mon, April 19, 2021) $"
__version__ = "$Revision: 3.0.3 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2020-05-15 09:30:25 +0000 (Fri, May 15, 2020) $"
#=========================================================================================
# Start of code
#=========================================================================================

import os
import uuid
import typing
import collections
import decorator
import pandas as pd
import random
import datetime
import numpy as np
from pandas.core.dtypes.common import is_hashable
from tqdm import tqdm
from os import path
from collections import OrderedDict as od
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingAlgorithms import match1Dpeaks, NearestMatch
from ccpn.util.Path import aPath
from functools import reduce
from ccpn.util.Logging import getLogger
from ccpn.util.Common import zipCycle
from ccpn.core.DataSet import DataSet
import ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis as pa
from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _normaliseArray, _weightedScore
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching import trainingSets, MatchingVariables as mv
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.Classifier import MatchingClassifier, \
    DefaultClassifiersInputs, DecisionTreeClassifier
from ccpn.core.Substance import _getSubstanceByName

def _setDataFrameType(cls):
    """
    used to change the type of a DataFrame to a custom Object when dealing
    with pandas operations that can result in a reversing of the type (to the original DataFrame type)
    """
    @decorator.decorator
    def theDecorator(*args, **kwargs):
        func = args[0]
        args = args[1:]
        if args and isinstance(args[0], pd.DataFrame):
            args[0].__class__ = cls
        result = func(*args, **kwargs)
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
        row = pd.Series(self.getRowTemplate(), name=_getUniqueID())
        df = self.append(row, ignore_index=False)
        return df, row


    def addColumn(self, *args):
        pass

    def removeRow(self, *args):
        # use df.drop
        pass




########################################################################################################################
################################################ Reference Matches 1D ##################################################
########################################################################################################################


class ReferenceMatches1D(MatchesDataFrame):
    """

    Pandas dataFrame (df) object containing reserved namespaces for 1D peak matches used in
    AnalysisScreen.
    This dataFrame is also used for populating the table in the HitAnalysis module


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

########################################################################################################################
################################################ Reference Matches 1D ##################################################
########################################################################################################################


class SamplesMatches1D(MatchesDataFrame):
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

########################################################################################################################
########################################## PeakMatches1D ###############################################################
########################################################################################################################

class PeakMatches1D(MatchesDataFrame):
    """
    Pandas dataFrame (df) object containing reserved namespaces for 1D peak matches used in
    AnalysisScreen.
    This dataFrame is stored in a Data object as a parameter. N.B. Data are DataSets children.
    This dataFrame is used for populating the HitAnalysis module.
    Use function 'getDataFrameFromMatchingDataset' for accessing this df from a dataset.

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
        _id = _getUniqueID()
        row = pd.Series(self.getRowTemplate(), name=_id)
        row[mv._ID] = _id
        df = self.append(row, ignore_index=False)
        return df, row


########################################################################################################################
################################################    SG Pids 1D        ##################################################
########################################################################################################################


class SGDataFrame(MatchesDataFrame):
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

########################################################################################################################
######################################## run-time calculations #########################################################
########################################################################################################################

def updatePeakOnChange(df, index, peakPid, project, columnPrefix):
    df = df.set_index(df[mv._ID], drop=False)
    peak = project.getByPid(peakPid)
    if peak:
        dd = {mv.Pid: peak.pid, mv.Position: peak.position[0], mv.Height: peak.height,
              mv.Volume: peak.volume, mv.LW: peak.lineWidths[0], mv.SNR: peak.signalToNoiseRatio}
        for suffix, value in dd.items():
            df.loc[index, columnPrefix + mv.Peak + suffix] = value
    return df

def _getSubstanceFromPeak(peak):
    if peak.annotation is not None:
        return  _getSubstanceByName(peak.project, name=peak.annotation)
    else:
        return _fetchSubstanceFromReferenceSpectrum(peak.peakList.spectrum)

@_setDataFrameType(PeakMatches1D)
def replacePeak(df, index, newPeakPid, project, columnPrefix):
    """
    :param df: the main dataFrame
    :param index: the _ID value. unique identifier for the row
    :param newPeakPid: pid if None, will just remove the information.
    :param project: project object
    :param columnPrefix: the column prefix for the relative peak to replace. E.g. given in
                        Reference_ will wipe all info relative to the reference peak...
    :return: amended dataFrame. NB: scores are not automatically recalculated. Use rebuild functions.
    """
    columns = df._getColumnsByPrefix(columnPrefix)
    df = df.set_index(df[mv._ID], drop=False)
    df.loc[index, columns] = [None]*len(columns) # clean all info for columns containing the prefix
    if project:
        peak = project.getByPid(newPeakPid)
        if peak:
            peakDD = {mv.Pid   : peak.pid, mv.Position: peak.position[0], mv.Height: peak.height,
                      mv.Volume: peak.volume, mv.LW: peak.lineWidths[0], mv.SNR: peak.signalToNoiseRatio}
            spDD = {mv.Pid : peak.peakList.spectrum.pid, mv.Colour: peak.peakList.spectrum.sliceColour}
            # update peak properties
            for suffix, value in peakDD.items():
                df.loc[index, columnPrefix + mv.Peak + suffix] = value
            # update peak.spectrum properties
            for suffix, value in spDD.items():
                df.loc[index, columnPrefix + suffix] = value
            df.loc[index, columnPrefix+mv.PeakList+mv.Pid] = peak.peakList.pid
            # update Substance properties
            if columnPrefix == mv.Reference_:
                substance = _getSubstanceFromPeak(peak)
                if substance:
                    df.loc[index, mv.Reference_SubstancePid] = substance.pid
                    df.loc[index, mv.Reference_SubstanceName] = substance.name
    return df

def setReferenceSubstanceConfirmed(df, referenceSuPid, state):
    """
    :param df: the main dataFrame
    :param referenceSuPid: pid
    :param state: Bool
    :return: amended dataFrame.
    """
    df.set_index(df[mv._ID], inplace=True, drop=False)
    dfRef = _getDFforReference(df, referenceSuPid, mv.Reference_SubstancePid)
    indexes = dfRef[mv._ID]
    df.loc[indexes, mv.Reference_PeakIsConfirmed] = [state]*len(indexes)
    return df

def setReferenceComment(df, pid, comment):
    """
    :param df: the main dataFrame
    :param pid: str
    :param comment: str
    :return: amended dataFrame.
    """
    df.set_index(df[mv._ID], inplace=True, drop=False)
    dfRef = _getDFforReference(df, pid, mv.Reference_SubstancePid)
    indexes = dfRef[mv._ID]
    df.loc[indexes, mv.Reference_Comment] = [comment]*len(indexes)
    return df

def setReferenceFlagLabel(df, pid, flagLabel):
    """
    :param df: the main dataFrame
    :param pid: pid
    :param flagLabel: str one of the key predefined in mv.HitFlags
    :return: amended dataFrame.
    """

    flagColour = mv.HitFlags.get(flagLabel)
    df.set_index(df[mv._ID], inplace=True, drop=False)
    dfRef = _getDFforReference(df, pid, mv.Reference_SubstancePid)
    indexes = dfRef[mv._ID]
    df.loc[indexes, mv.Reference_Flag_Label] = [flagLabel]*len(indexes)
    df.loc[indexes, mv.Reference_Flag_Colour] = [flagColour] * len(indexes)
    return df

def _setFlagLabelToReferences(df, referencesPids, flagLabel):
    for referencePid in referencesPids:
        df = setReferenceFlagLabel(df, referencePid, flagLabel)
    return df

def getIndexesFromPid(df, pid):
    """
    get indeces of the selected pid
    :return: masked df
    """
    indeces = df[df.isin([pid])].stack(0).reset_index()[mv._ID].values
    return indeces

@_setDataFrameType(PeakMatches1D)
def getRowsFromPids(df, refPeakPid=None, targetPeakPid=None, controlPeakPid=None):
    """
    get a masked df where just the selected pids are present
    :return: masked df
    """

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
    # indices = df.index[mask].tolist()
    maskedRows = df[mask]
    return maskedRows

def recalculateDeltaShiftScores(df):
    """
    :param df: the main df PeakMatches1D
    :return: amended df
    """
    # TODO replace with .loc[row,col] = value
    df.set_index(df[mv._ID], inplace=True, drop=False)
    df[mv.Reference_PeakDeltaShift] = (df[mv.Reference_PeakPosition].astype(float) - df[mv.Target_PeakPosition].astype(float)).round(3)
    df[mv.Reference_PeakAbsDeltaShift] = ((df[mv.Reference_PeakPosition].astype(float) - df[mv.Target_PeakPosition].astype(float)).round(3)).abs()
    df[mv.SpectrumHit_PeakDeltaShift] = (df[mv.Control_PeakPosition].astype(float) - df[mv.Target_PeakPosition].astype(float)).round(3)
    df[mv.SpectrumHit_PeakAbsDeltaShift] = ((df[mv.Control_PeakPosition].astype(float) - df[mv.Target_PeakPosition].astype(float)).round(3)).abs()
    return df


def buildReferencesDataFrame(df, referenceSubstancePids,
                             referenceDeltaScoreCalcMode='sum',
                             referenceMatchingScoreCalcMode='mean',
                             referenceRelativeSNRCalcMode='mean',
                             scaleDeltaScores=False):
    """

    :param df: PeakMaches1D. main df containing all the info from an automated calculation
    :param referenceSubstancePids: list of Substance Pid linked to reference spectrum used in the screening calculation
    :param referenceDeltaScoreCalcMode: method to use for calculating the total score for a reference based on single
                                        matched peaks to the control/target signalChange score
    :param scaleDeltaScores: rescale to have values 0-1
    :return:
    """
    import time
    df.__class__ = PeakMatches1D
    referenceMatches1D = ReferenceMatches1D()
    referenceMatches1D[mv.Reference_SubstancePid] = referenceSubstancePids
    referenceMatches1D[mv.Reference_Pid] = referenceSubstancePids
    referenceMatches1D.set_index(mv.Reference_SubstancePid, inplace=True, drop=False)

    _args = [df, referenceMatches1D, referenceDeltaScoreCalcMode, referenceMatchingScoreCalcMode, referenceRelativeSNRCalcMode]
    list(map(lambda suPid: _tempRefBuild(suPid, *_args), referenceSubstancePids))

    if scaleDeltaScores:
        referenceMatches1D[mv.Reference_Score] = _normaliseArray(referenceMatches1D[mv.Reference_Score].values)
    referenceMatches1D[mv.Serial] = np.arange(1, len(referenceSubstancePids) + 1)
    return referenceMatches1D

def buildSamplesDataFrame(df, targetSpectraPids, totScoreCalc, referenceMatchingScoreCalcMode, scaleDeltaScores=False, project=None):
    """
    create a dataframe filtered by the sample property from the main PeakMatches1D
    """
    df.__class__ = PeakMatches1D
    sampleMatches1D = SamplesMatches1D()
    # sampleMatches1D[mv.Target_Pid] = _getPidsFromObjects(targetSpectra)
    sampleMatches1D[mv.Target_Pid] = targetSpectraPids
    sampleMatches1D.set_index(mv.Target_Pid, inplace=True, drop=False)
    for spPid in targetSpectraPids:
        spDf = _getDFforSpectrumPid(df, spPid, mv.Target_Pid)
        sampleMatches1DRow = sampleMatches1D.getRowByIndex(spPid)
        _updateSampleDFfromMainDF(targetSpectrumPid=spPid,
                                spectrumDf=spDf,
                                sampleMatches1DRow=sampleMatches1DRow,
                                totScoreCalc=totScoreCalc,
                                referenceMatchingScoreCalcMode=referenceMatchingScoreCalcMode,
                                project=project)

    if scaleDeltaScores:
        sampleMatches1D[mv.SpectrumHit_Score] = _normaliseArray(sampleMatches1D[mv.SpectrumHit_Score].values)
        # sampleMatches1D[mv.SpectrumHit_DisplacementScore] = _normaliseArray(sampleMatches1D[mv.SpectrumHit_DisplacementScore].values)

    sampleMatches1D[mv.Serial] = np.arange(1, len(targetSpectraPids)+1)
    return sampleMatches1D

def reCalculateSignalChangeScores(df, func, resultHeader, variables):
    """
    Recalculates the single peak signalChange score based on the column values in header1 and header2.
    :param df:
    :param func: callable. Valid functions are defined in ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis
    :param v1: str. column header present in the PeakMatches df
    :param v2: str. same as header1
    :return: the amended df
    """
    df = _applyFuncToDf(df, func, resultHeader, variables)
    return df

def reCalculateSignalChangeScoresFromEval(df, text, resultHeader, headers):
    """
    Recalculates the single peak signalChange score based on the column values in v1 and v2 and an eval text.
    :param df:
    :param header1: str. column header present in the PeakMatches df. e.g Target_PeakHeight
    :param header2: str. same as v1
    :param text: a string containing an Equation in the Python syntax
    :return: the amended df
    """
    # TobeReimplemented as more generic and flexible.
    allowedVariables = ['V1', 'V2', 'V3'] # Target, control, displacer
    if text:
        try:
            if len(headers) == len(allowedVariables):
                r = (list(zip(allowedVariables, headers)))
                for i in r:
                    text = text.replace(*i)
                if all([i in df.columns for i in headers]):
                    result = df.eval(text)
                    df[resultHeader] = result
        except Exception as err:
            df[resultHeader] = [np.NaN]*len(df[resultHeader])
            getLogger().warn('Function not understood: %s. Use a Python syntax with variables as'
                             ' V1, V2, V3 for the Target, Control and Displacer peak property. Error: %s' %(text, err))
    else:
        df[resultHeader] = [np.NaN] * len(df[resultHeader])
        getLogger().warn('Function text cannot be empty. Use a Python syntax and the variables as'
                         ' V1, V2, V3 for the Target, Control and Displacer peak property.')
    return df

def reCalculateScoresByMode(df, mode=mv.Height, funcName=pa.RelativeChange.MethodName, calculation=mv.CalculationEngine):
    """
    Recalculates the single peak signalChange score based on the peak property.
    :param df:
    :param mode: str. One of: mv.Height/LW/Volume
    :param funcName: func name as Defined in PeakAnalysis
    :return: the amended df
    """
    modes = {
            mv.Height: (mv.Target_PeakHeight, mv.Control_PeakHeight, mv.Displacer_PeakHeight),
            mv.LW: (mv.Target_PeakLw, mv.Control_PeakLw, mv.Displacer_PeakLw),
            mv.Volume: (mv.Target_PeakVolume, mv.Control_PeakVolume, mv.Displacer_PeakVolume)
            }
    resultHeaders = {
            mv.CalculationEngine : mv.SpectrumHit_PeakScore,
            mv.DisplacementEngine: mv.SpectrumHit_PeakDisplacementScore
            }
    funcs = {
            mv.CalculationEngine : pa.EngineNamesDict,
            mv.DisplacementEngine: pa.DisplacementEngineNamesDict
            }
    if mode not in modes:
        getLogger().warn('Mode not available. use one of: "%s". Used Height instead.' % ', '.join(list(modes.keys())))
        mode = mv.Height
    dictF = funcs.get(calculation)
    e = dictF.get(funcName)
    if e is not None:
        df = reCalculateSignalChangeScores(df=df, func=e.calculate,
                                           resultHeader=resultHeaders.get(calculation), variables=modes.get(mode))
    else:
        df = reCalculateSignalChangeScoresFromEval(df=df, text=funcName, resultHeader=resultHeaders.get(calculation),
                                                   headers=modes.get(mode))
    return df

def recalculateMatchingScores(df, project, matchingClassifier, refOvT=1, tarOvT=1):
    """
    :param df: the main df PeakMatches1D
    :return: amended df
    """
    df.set_index(df[mv._ID], inplace=True, drop=False)
    # df[mv.Reference_PeakMatchScore] = ...
    matches = []
    for i, row in tqdm(df.iterrows()):
        peaks = [project.getByPid(str(row[h])) for h in [mv.Reference_PeakPid, mv.Target_PeakPid]]
        if all(peaks):
            match, conf = _getConfidenceScoreForPeaks(matchingClassifier, *peaks, refOvT=1, tarOvT=1)
        else:
            match = None
        matches.append(match)
    df[mv.Reference_PeakMatchScore] = matches
    return df

def getDefaultTrainingMatchingClassifierFilePath(experimentTypeName='19F'):
    """
    :param experimentType: str. one of: 1H, 19F
    :return: a filePath for the xlsx file
    """
    trainingFilesPath = aPath(trainingSets.__file__)
    directory = str(trainingFilesPath.parent)
    availableFileNames = [i for i in os.listdir(directory) if i.startswith(experimentTypeName)]
    if len(availableFileNames)>0:
        findFirst = availableFileNames[0]
        testTrainingFile = path.join(directory, findFirst)
        return testTrainingFile
    else:
        return ''

def calculateClosestTargetPeaks(df, limit):
    ndf = df.drop_duplicates(subset=mv.Target_PeakPid)
    df.set_index(df[mv._ID], inplace=True, drop=False)
    for i, v in ndf.iterrows():
        a = ndf[mv.Target_PeakPosition].values
        query  = v[mv.Target_PeakPosition]
        r = np.where((a >= abs(query) - limit) & (a <= abs(query) + limit))
        c = a[r]
        pid = v[mv.Target_PeakPid]
        if len(c) == 0 :
            count = None
        else:
            count = len(c)-1
        ixs = getIndexesFromPid(df, pid)
        pidOccur = df.isin([pid]).sum(axis=0)[mv.Target_PeakPid]
        if pidOccur is not None and count is not None:
            score = abs(pidOccur)#+abs(count)
        else:
            score = None
        df.loc[ixs, mv.Reference_PeakMatchScore] = score
    # refTargetShift = _normaliseArray(df[mv.Reference_PeakAbsDeltaShift])
    # contTargetShift = _normaliseArray(df[mv.SpectrumHit_PeakAbsDeltaShift])
    nScores = 1 - _normaliseArray(df[mv.Reference_PeakMatchScore])

    df.loc[:, mv.Reference_PeakMatchScore] = nScores
    return df

def _updateSampleDFfromMainDF(targetSpectrumPid, spectrumDf, sampleMatches1DRow, totScoreCalc='sum', referenceMatchingScoreCalcMode='mean', project=None):
    sampleMatches1DRow[mv.SpectrumHit_Score] = _applyTotScoreCalcMode(spectrumDf[mv.SpectrumHit_PeakScore],totScoreCalc)
    sampleMatches1DRow[mv.SpectrumHit_DisplacementScore] = _applyTotScoreCalcMode(spectrumDf[mv.SpectrumHit_PeakDisplacementScore],totScoreCalc)
    sampleMatches1DRow[mv.SpectrumHit_MatchScore] = _applyTotScoreCalcMode(spectrumDf[mv.Reference_PeakMatchScore],referenceMatchingScoreCalcMode)
    targetSpectrumName = targetSpectrumPid.split('SP:')[-1]
    sampleMatches1DRow[mv.SpectrumHit_Name] = targetSpectrumName
    controlPids = spectrumDf[mv.Control_Pid].dropna().unique()
    displacerPids = spectrumDf[mv.Displacer_Pid].dropna().unique()

    if len(controlPids)>0:
        sampleMatches1DRow[mv.Control_Pid] = controlPids[0]
    if len(displacerPids)>0:
        sampleMatches1DRow[mv.Displacer_Pid] = displacerPids[0]
    if project is not None:
        targetSpectrum = project.getByPid(targetSpectrumPid)
        if targetSpectrum.sample:
            sampleMatches1DRow[mv.Sample_Name] = targetSpectrum.sample.name

def _addPeakToPeakMatches1D(df, newPeakPid, project, columnPrefix):
    if isinstance(df, PeakMatches1D):
        if not _pidIsInDf(df, newPeakPid):
            emptyPeakMatches1D = PeakMatches1D()
            newRow = emptyPeakMatches1D[columnPrefix+mv.Peak+mv.Pid] = [newPeakPid]
            df = df.append(newRow, ignore_index=True)
            df.__class__ = PeakMatches1D
            df._applyID()
            df.set_index(df[mv._ID], inplace=True, drop=False)
            indexes = getIndexesFromPid(df, newPeakPid)
            if len(indexes)==1:
                index = indexes[0]
                df = replacePeak(df, index=index, newPeakPid=newPeakPid, project=project, columnPrefix=columnPrefix)
    return df

def _addUnmatchedPeaksToDFfromPeakListPid(df, peakListPid, project, columnPrefix):
    pl = project.getByPid(peakListPid)
    if pl is not None and not pl.isDeleted:
        for peak in pl.peaks:
            if peak is not None and not pl.isDeleted:
                df = _addPeakToPeakMatches1D(df, peak.pid, project, columnPrefix)
    return df

def _addNewPeaksToDF(df, peaks, spectrumGroups):
    """
    Creates new rows in the PeakMatches1D dataframe based on 1D position-sorted peaks.
    Peaks are added cyclically from the largest list an distributed based on their spectrumGroup.
    E.g. for 4 SpectrumGroups: Reference_; Control_; Target_; Displacer_ and the following 8 peaks:
    ==> 2-References(r1,r2); 2-Controls(c1,c2); 2-Targets(t1,t2); 2-Displacers(d1,d2), it will appear in DF as:
                ==============================================================
                # | ..Reference.. | ..Control.. | ..Target..  | ..Displacer..
                .....
                1 |  r1(7.0)      |  c1(7.1)    | t1(7.1)     | d1(7.1)
                2 |  r2(8.1)      |  c2(8.0)    | t2(8.0)     | d2(8.0)
                .....
                ==============================================================
    """
    peakMatches1D = df
    prefixes = mv.CommonPrefixes
    dd = {px: [] for px in prefixes}
    for peak in peaks:
        for sg, px in zip(spectrumGroups, prefixes):
            if sg in peak.peakList.spectrum.spectrumGroups:
                dd.get(px).append(peak)
    for pp in zipCycle(*[sorted(s, key=lambda x: x.position[0], reverse=True) for s in dd.values()]):
        pdRow = peakMatches1D.getRowTemplate()
        _id = _getUniqueID()
        targetSpectrum = None
        for thePeak, prefix in zip(pp, prefixes):
            if thePeak:
                _fillCommonPeakProperies(pdRow, prefix=prefix, peak=thePeak)
                if not targetSpectrum:
                    if prefix == mv.Target_:
                        targetSpectrum = thePeak.spectrum
        # add rest of sample informations
        if targetSpectrum.sample:
            pdRow[mv.Sample_Name] = targetSpectrum.sample.name
        pdRow[mv._ID] = _id
        peakMatches1D.loc[_id] = pdRow
    return df

def _pidIsInDf(df, pid):
    return len(getIndexesFromPid(df, pid)) > 0

def _getColumnPrefixesByPeakPid(df, peakPid):
    """
    :param df: the main df PeakMatches1D
    :param peakPid: str
    :return: str, prefix_ as mv.References_
    """

    columns = collections.OrderedDict([
                                      (mv.Reference_, mv.Reference_PeakPid),
                                      (mv.Target_, mv.Target_PeakPid),
                                      (mv.Control_, mv.Control_PeakPid),
                                      (mv.Displacer_, mv.Displacer_PeakPid)
                                      ])
    prefixes = []
    for prefix, columnName in columns.items():
        if peakPid in df[columnName].values:
            prefixes.append(prefix)
    return list(set(prefixes))

def _updatePeakOnDF(df, peakPid, project, deletePeak=False, recalculateDeltaShifts=True):
    indexes = getIndexesFromPid(df, peakPid)
    columnPrefixes = _getColumnPrefixesByPeakPid(df, peakPid)
    for columnPrefix in columnPrefixes:
        for index in indexes:
            if deletePeak:
                peakPid = None
            # df = replacePeak(df, index, peakPid, project, columnPrefix)
            df = updatePeakOnChange(df, index, peakPid, project, columnPrefix)
    if recalculateDeltaShifts:
        df = recalculateDeltaShiftScores(df)
    return df

# from ccpn.core.lib.Cache import cached
# @cached('DFforReference', maxItems=2000, debug=False)
def _getDFforReference(df, pid, pidHeader=mv.Reference_Pid ):
    """
    :param pid: str
    :return: a dataframe containing info relative to a reference from the main df (containing all screening data)
    """
    return df[df[pidHeader] == pid]

def _getDFforValues(df, values, headerName):
    return df[df[headerName].isin(values)]

def getDFforSubstancePids(df, pids):
    """
    :param pids: lists of str
    :return: a dataframe containing info relative to a reference from the main df (containing all screening data)
    """
    return _getDFforValues(df, pids, mv.Reference_SubstancePid)

def _removeRowsByValues(df, values, headerName):
    """
    Remove all rows where values appears for the given headerName column
    """
    filterDf = _getDFforValues(df, values, headerName)
    df = df.drop(index=filterDf[mv._ID].values, errors='ignore')
    return df

def getDFforSubstanceNames(df, names):
    """
    :param names: lists of str
    :return: a dataframe containing info relative to a reference from the main df (containing all screening data)
    Warning.
    Multiple Substances can have the same name but different labelling (which makes a different pid). Use
    getDFforSubstancePids instead.
    """
    return _getDFforValues(df, names, mv.Reference_SubstanceName)

def getDFforSampleNames(df, names):
    """
    :param names: lists of str
    :return: a dataframe containing info relative to a sample from the main df
    """
    return _getDFforValues(df, names, mv.Sample_Name)


def newDSFromSubstancesPids(df, pids, project, name=None, sgDataFrame=None):
    ii = getDFforSubstancePids(df, pids)
    if not name:
        date = datetime.datetime.now().strftime("%y-%m-%d-%H-%M")
        name = 'New_' + date
    if project is not None:
        ds = _newDSfromDF(ii, project, dsName=name, sgDataFrame=sgDataFrame)
        return ds

def _getDFforSpectrumPid(df, pid, columHeader):
    """
    :param pid: str
    :param columHeader: str
    :return: a dataframe where the pid is present in the selected columHeader
    """
    return df[df[columHeader] == pid]

def _applyTotScoreCalcMode(series, totScoreCalcMode='sum'):
    """

    :param series: series containing floats relative to a score.
    :param totScoreCalcMode: str. one of:  min, max, std, mean, sum
    :return: a float or None
    """
    if totScoreCalcMode in ['min', 'max', 'std', 'mean', 'sum', 'median']:
        func = getattr(series, totScoreCalcMode)
        if func is not None:
            return func()
    if totScoreCalcMode == 'weighted':
        return _weightedScore(series.values)

def _calculateRelativeSNR(series, columnsHeaders=None, calculationMode='min'):
    """
    Calculate the Signal To Noise ratio based on multiple spectra
    :param columnsHeaders: a list of input columnHeaders eg. [mv.Control_PeakSNR, mv.Displacer_PeakSNR]
                        default: use all ones available (reference, target, control, displacer)
    :param calculationMode: str. one of:  min, max, std, mean.
    :return: float
    """
    if columnsHeaders is None:
        columnsHeaders = [mv.Reference_PeakSNR, mv.Target_PeakSNR, mv.Control_PeakSNR, mv.Displacer_PeakSNR]
    col = series.loc[:, columnsHeaders]
    if calculationMode in ['min', 'max', 'std', 'mean', 'median']:
        func = getattr(col, calculationMode)
        return func(axis=1).values[0]

def _getNameFromPid(aPidStr):
    """
    get the  name from pid without to be coupled to Project.
    Project must be decoupled, hence this function.
    In this situation  e.g. a dataframe can be handled without having the object or the project but only a str.
    :param aPidStr: a string
    :return: the string between ":" and first "."  excluded.
    """
    import re
    temp = re.sub(r'^.*?:',"", aPidStr) #removes anything before ":" (e.g.:  "SP:")
    name = re.sub(r'\..*',"", temp)     #removes anything after "." (e.g.: ".labelling")
    return name

def _updateReferenceDFfromMainDF(referenceSubstancePid, referenceDf, referenceMatches1DRow,
                                 referenceDeltaScoreCalcMode='sum',
                                 referenceMatchingScoreCalcMode='mean',
                                 referenceRelativeSNRCalcMode='mean'):
    substanceName = _getNameFromPid(referenceSubstancePid)
    referenceName = substanceName
    referenceMatches1DRow[mv.Reference_Name] = referenceName
    referenceMatches1DRow[mv.Reference_SubstanceName] = substanceName
    # apply calculation Functions
    referenceMatches1DRow[mv.Reference_Score] = _applyTotScoreCalcMode(referenceDf[mv.SpectrumHit_PeakScore], referenceDeltaScoreCalcMode)
    referenceMatches1DRow[mv.Reference_DisplacementScore] = _applyTotScoreCalcMode(referenceDf[mv.SpectrumHit_PeakDisplacementScore], referenceDeltaScoreCalcMode)
    referenceMatches1DRow[mv.Reference_MatchScore] = _applyTotScoreCalcMode(referenceDf[mv.Reference_PeakMatchScore], referenceMatchingScoreCalcMode)
    referenceMatches1DRow[mv.Reference_Relative_SNR] = _calculateRelativeSNR(referenceDf, calculationMode=referenceRelativeSNRCalcMode)
    # add other properties
    headers = [mv.Reference_Comment, mv.Reference_Flag_Colour, mv.Reference_Flag_Label, mv.Control_Pid, mv.Target_Pid,
                mv.Displacer_Pid, mv.SpectrumHit_Name, mv.Sample_Name]
    for header in headers:
        if len(referenceDf[header].values) > 0:
            referenceMatches1DRow[header] = referenceDf[header].values[0]

def _tempRefBuild(referenceSubstancePid, df, referenceMatches1D, referenceDeltaScoreCalcMode,
                  referenceMatchingScoreCalcMode, referenceRelativeSNRCalcMode):
    referenceDf = _getDFforReference(df, referenceSubstancePid, mv.Reference_SubstancePid)
    referenceMatches1DRow = referenceMatches1D.getRowByIndex(referenceSubstancePid)
    _updateReferenceDFfromMainDF(referenceSubstancePid=referenceSubstancePid, referenceDf=referenceDf,
                                 referenceMatches1DRow=referenceMatches1DRow,
                                 referenceDeltaScoreCalcMode=referenceDeltaScoreCalcMode,
                                 referenceMatchingScoreCalcMode=referenceMatchingScoreCalcMode,
                                 referenceRelativeSNRCalcMode=referenceRelativeSNRCalcMode)

def _calculatePercPeakMatchSpectrumHit(df, project):
    """
    :param df:
    :param peaks:
    :return:  float. calculate how many peaks they have been matched out of the total available in the peaklist
    """
    peakListPids = df[mv.Target_PeakListPid].values
    if len(peakListPids)>0:
        peakList = project.getByPid(peakListPids[0])
        if peakList:
            peaks = peakList.peaks
            availPeaks = len(peaks)
            foundMatches = len(df[mv.Reference_PeakPid].unique())
            if foundMatches == 0: return 0.0
            return (foundMatches/availPeaks)*100
    return 0.0

def _calculatePercPeakMatch(df, project):
    """
    :param df:
    :param peaks:
    :return:  float. calculate how many peaks they have been matched out of the total available in the peaklist
    """
    peakListPids = df[mv.Reference_PeakListPid].values
    if len(peakListPids)>0:
        peakList = project.getByPid(peakListPids[0])
        if peakList:
            peaks = peakList.peaks
            availPeaks = len(peaks)
            foundMatches = len(df[mv.Reference_PeakPid].unique())
            if foundMatches == 0: return 0.0
            # return  availPeaks
            return (foundMatches/availPeaks)*100
    return 0.0

def _applyFuncToDf(df, func, resultHeader:str, headers) -> pd.DataFrame:
    """
    :param df: pd.DataFrame. the dataframe of interest, E.G. PeakMatches1D
    :param func: the function to apply to the arrays to get the desired result. E.G. percentageChange. The function must take two args.
    :param resultHeader: str. header name where to add the results. existing header or will create a new one.
    :param headers: list of headers to use as variable for the func.
    :return: df
    """
    if pd.Series(headers).isin(df.columns).all():
        with np.errstate(all='ignore'):
            arrays = [] # prepare data for avoiding unsupported operations
            for h in headers:
                a = df[h].values
                if not all(a):
                    a[a==None] = np.inf # this avoids Numpy Type errors
                arrays.append(np.array(list(a))) # this conversion to a new array avoids any Zero Div Errors not trapped by the context

            df[resultHeader] = func(*arrays)
    return df

def _getReferenceScoreThreshold(referenceDF, _sigma = 3):
    scores = referenceDF[mv.Reference_Score]
    return _sigma * scores.std()

def _getDefaultThreshold(referenceDF, header, _sigma = 3):
    v = referenceDF[header]
    return _sigma * v.std()

def _getUniqueID():
    _id = uuid.uuid4()
    shortID = str(_id).split('-')[-1]
    return str(shortID)

def _getID(value, currrentValues):
    if not pd.isna(value):  # there is already an ID, don't change it.
        return value
    _id = _getUniqueID()
    while _id in currrentValues:
        _id = _getID(value, currrentValues)
    return str(_id)

### used for calculating confidence of matching
def _findClosestShifts(a, value, limit):
    a = np.asarray(a)
    shifts = abs(a)-abs(value)
    i = abs(shifts) <= limit
    result = abs(shifts)[i]
    return result

def _getMatchingScoreClassifier(testTrainingFile=None, theClassifier=DecisionTreeClassifier, trainingClassifierType=mv.F):
    # Warning this is still a very experimental mechanism.
    """
    TODO remove this. Use only from the HitAnalysis or main object MatchingClassifier
    :param testTrainingFile:
    :return: The trained classifier based on the testTrainingFile
    """
    mc = None
    try:
        if testTrainingFile is None:
            testTrainingFile = getDefaultTrainingMatchingClassifierFilePath(experimentTypeName=trainingClassifierType)
        df = MatchingClassifier.readTrainingDataset(testTrainingFile)
        dd = DefaultClassifiersInputs.get(theClassifier)
        mc = MatchingClassifier(theClassifier, **dd)
        mc.setTrainingData(df, fit=True)
    except Exception as err:
        getLogger().warn('Error in setting the matching classifier %s' %err)
    return mc

def _guessOverlapsParameters(xs, factor=2):
    """
    Used for calculating the initial parameter for the matching classifier.
    """
    xs = np.array(xs)
    ss = abs(np.ediff1d(xs))
    ss = ss[ss > ss.min()]
    return ss.min()*factor

def _getConfidenceScoreForPeaks(matchingClassifier, referencePeak, targetPeak, refOvT=0.01, tarOvT=0.001):
    from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.ConfidenceScoreDataBuilder import ScreenMatchFeatures as sm
    testData = sm.getFeaturesData(referencePeak, targetPeak, refOvT, tarOvT)
    testData = testData[testData.columns[0:-1]] # TODO error-check for columns, although convention is [0:-1]
    predictions = matchingClassifier.predict(testData)
    score = matchingClassifier.score()
    if len(predictions)==1:
        return (predictions[0], score)
    return (predictions, score)

def _fillCommonPeakProperies(pdRow, prefix, peak, fetchSuPidFromPkAnnotation=True):

    pdRow[prefix + mv.Peak + mv.Pid] = peak.pid
    pdRow[prefix + mv.Peak + mv.Height] = peak.height
    pdRow[prefix + mv.Peak + mv.Position] = peak.position[0]
    pdRow[prefix + mv.Peak + mv.LW] = peak.lineWidths[0]
    pdRow[prefix + mv.Peak + mv.Volume] = peak.volume
    pdRow[prefix + mv.Peak + mv.SNR] = peak.signalToNoiseRatio
    pdRow[prefix + mv.Pid] = peak.peakList.spectrum.pid
    pdRow[prefix + mv.PeakList+mv.Pid] = peak.peakList.pid
    pdRow[prefix + mv.Colour] = peak.peakList.spectrum.sliceColour
    _updateSuPidFromPk(fetchSuPidFromPkAnnotation, pdRow, peak, prefix)

def _fetchSubstanceFromReferenceSpectrum(spectrum):
    substance = None
    if len(spectrum.referenceSubstances) == 1:
        substance = spectrum.referenceSubstances[-1]
    return substance

def _updateSuPidFromPk(fetchSuPidFromPkAnnotation, pdRow, peak, prefix):
    substance = None
    if prefix == mv.Reference_:  # add link to substance
        if fetchSuPidFromPkAnnotation:
            project = peak.project
            annotation = peak.annotation
            if annotation is not None:
                # check if A Substance Splitter is present. annotation  is in the format: SubstanceName_AnyTag.
                #  Need to check for multiple splitters....
                if mv.SubstanceSplitter in annotation:
                    substanceName, *tags = annotation.split(mv.SubstanceSplitter)
                    substance = _getSubstanceByName(project, name=substanceName)
                else:
                    substance = _getSubstanceByName(project, name=annotation)
            else:
                substance = _fetchSubstanceFromReferenceSpectrum(peak.peakList.spectrum)
        else:
            substance = _fetchSubstanceFromReferenceSpectrum(peak.peakList.spectrum)

    if substance:
        pdRow[mv.Reference_SubstancePid] = substance.pid
        pdRow[mv.Reference_SubstanceName] = substance.name

def _fillCommonPeakProperiesOnRowDict(pdRow, referencePeak, controlPeak, targetPeak, displacerPeak):
    for peak, prefix in zip([referencePeak, controlPeak, targetPeak, displacerPeak],
                            [mv.Reference_, mv.Control_, mv.Target_, mv.Displacer_]):
        if peak is not None:
            _fillCommonPeakProperies(pdRow, prefix, peak)

def _fillPeakMatches1D(peakMatches1D, referencePeak, controlPeak, targetPeak, displacerPeak,
                       matchingClassifier=None, refTarDeltaShiftTolerance=0.5):
    pdRow = peakMatches1D.getRowTemplate()
    _fillCommonPeakProperiesOnRowDict(pdRow, referencePeak, controlPeak, targetPeak, displacerPeak)
    targetSpectrum = targetPeak.peakList.spectrum
    pdRow[mv.SpectrumHit_Name] = targetSpectrum.name  # spectrumHit Info are derived from targetSpectrum
    pdRow[mv.ExperimentType_Name] = targetSpectrum.experimentType
    if targetSpectrum.sample: pdRow[mv.Sample_Name] = targetSpectrum.sample.name
    pdRow[mv.SpectrumHit_PeakScore] = pa.RelativeChange.calculate(controlPeak.height, targetPeak.height)
    reftarDeltaShift = referencePeak.position[0] - targetPeak.position[0]
    pdRow[mv.Reference_PeakDeltaShift] = reftarDeltaShift
    pdRow[mv.Reference_PeakAbsDeltaShift] = abs(reftarDeltaShift)
    if matchingClassifier:
        try:
            prediction, score = _getConfidenceScoreForPeaks(matchingClassifier, referencePeak, targetPeak, refOvT=0.005, tarOvT=0.005)
            pdRow[mv.Reference_PeakMatchScore] = prediction
        except Exception as e: getLogger().warn('Matching score not available. Error: %s' %e)
    pdRow[mv.Reference_PeakIsConfirmed] = False
    pdRow[mv.Reference_Similarity] = None
    pdRow[mv.Reference_ShiftedOverTolerance] = abs(reftarDeltaShift)>refTarDeltaShiftTolerance
    peakMatches1D.loc[_getUniqueID()] = pdRow  # add row to df


def _fillPartiallyPeakMatches1D(peakMatches1D, controlPeak, targetPeak):
    pdRow = peakMatches1D.getRowTemplate()
    for peak, prefix in zip([controlPeak, targetPeak], [mv.Control_, mv.Target_]):
        _fillCommonPeakProperies(pdRow, prefix, peak)
    targetSpectrum = targetPeak.peakList.spectrum
    pdRow[mv.SpectrumHit_Name] = targetSpectrum.name  # spectrumHit Info are derived from targetSpectrum
    pdRow[mv.ExperimentType_Name] = targetSpectrum.experimentType
    if targetSpectrum.sample: pdRow[mv.Sample_Name] = targetSpectrum.sample.name
    pdRow[mv.SpectrumHit_PeakScore] = pa.RelativeChange.calculate(controlPeak.height, targetPeak.height)
    pdRow[mv.Reference_PeakIsConfirmed] = False
    pdRow[mv.Reference_Flag_Label] = mv.UNMATCHED
    peakMatches1D.loc[_getUniqueID()] = pdRow  # add row to df

def _addUnmatchedSubstancesToDataFrame(peakMatches1D, controlSpectra, targetSpectra, displacerSpectra):

    from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _getReferencesFromSample
    from ccpn.core.Spectrum import Spectrum
    from ccpn.util.Common import  _getObjectsByPids

    if not len(controlSpectra) == len(targetSpectra) and len(controlSpectra)==len(displacerSpectra):
        getLogger().warning('Adding unmatched Substances to dataset failed. Spectra count mismatch.')
        return peakMatches1D
    if not len(targetSpectra)> 0:
        getLogger().warning('Adding unmatched Substances to dataset failed. Target Spectra not given.')
        return peakMatches1D

    project = targetSpectra[0].project
    currentReferencesDF = peakMatches1D[mv.Reference_Pid]
    currentReferencesDF = currentReferencesDF.dropna(inplace=False)
    currentReferences = _getObjectsByPids(project, currentReferencesDF.values)

    for controlSpectrum, targetSpectrum, displacerSpectrum in tqdm(zip(controlSpectra, targetSpectra, displacerSpectra),
                                                                   total=len(targetSpectra)):
        references = _getReferencesFromSample(targetSpectrum)
        for reference in references:
            if isinstance(reference, Spectrum):
                if reference not in currentReferences:
                    substance = _fetchSubstanceFromReferenceSpectrum(reference)
                    _ID = _getUniqueID()
                    peakMatches1D.loc[_ID, mv.Reference_Pid] = reference.pid
                    if substance:
                        peakMatches1D.loc[_ID, mv.Reference_SubstancePid] = substance.pid
                        peakMatches1D.loc[_ID, mv.Reference_SubstanceName] = substance.name
                    peakMatches1D.loc[_ID, mv.Control_Pid] = controlSpectrum.pid
                    peakMatches1D.loc[_ID, mv.Target_Pid] = targetSpectrum.pid
                    if displacerSpectrum is not None:
                        peakMatches1D.loc[_ID, mv.Displacer_Pid] = displacerSpectrum.pid
                    if targetSpectrum.sample is not None:
                        peakMatches1D.loc[_ID, mv.Sample_Name] = targetSpectrum.sample.name
                    peakMatches1D[_ID, mv.Reference_Flag_Label] = mv.UNMATCHED
                    peakMatches1D.loc[_ID, mv._ID] = _ID
        return peakMatches1D

def _getMatchedReferenceAndTargetPeaks(peakMatches1D, referencePeaks, controlPeaks, targetPeaks, displacerPeaks,
                                       matchingClassifier, matchingEngine=NearestMatch,
                                       excludeBelowFigureOfMerit=0.5):
    refTargMatches = match1Dpeaks(referencePeaks, targetPeaks, engine=matchingEngine)
    matchedReferencePeaks = []
    matchedTargetPeaks = []
    for refTargMatchedPair in refTargMatches:
        referencePeak, matchedTargetPeak = refTargMatchedPair
        for i, (controlPeak, targetPeak, displacerPeak) in enumerate(zip(controlPeaks, targetPeaks, displacerPeaks)):

            if (controlPeak.figureOfMerit >= excludeBelowFigureOfMerit and
                    targetPeak.figureOfMerit>= excludeBelowFigureOfMerit):
                if matchedTargetPeak == targetPeak:
                    _fillPeakMatches1D(peakMatches1D, referencePeak, controlPeak, targetPeak, displacerPeak,
                                       matchingClassifier)
                    matchedReferencePeaks.append(referencePeak)
                    matchedTargetPeaks.append(matchedTargetPeak)
    return matchedReferencePeaks, matchedTargetPeaks

def _getSGDataFrame(referencesSpectrumGroup=None, controlSpectrumGroup=None,
                     targetSpectrumGroup=None, displacerSpectrumGroup=None) -> SGDataFrame:

    sgDataFrame = SGDataFrame()
    if referencesSpectrumGroup:
        sgDataFrame[mv.Reference_SgPid] = [referencesSpectrumGroup.pid]
    if controlSpectrumGroup:
        sgDataFrame[mv.Control_SgPid] = [controlSpectrumGroup.pid]
    if targetSpectrumGroup:
        sgDataFrame[mv.Target_SgPid] = [targetSpectrumGroup.pid]
    if displacerSpectrumGroup:
        sgDataFrame[mv.Displacer_SgPid] = [displacerSpectrumGroup.pid]

    return sgDataFrame


def _addPlaceHolders(df, referenceSG=None, controlSG=None, targetSG=None, displacerSG=None,
                     getReferencesFromSample=True):
    """

    A placeholder is a row containing the minimum amount of information needed to organise the Substance/Sample
    related spectra on GUI Tables.
    Setup dataFrame so that each row has a Reference-Control-Target-Displacer pointer
    from the given SpectrumGroup spectra.
    This will allow the HitAnalyis module table to display all spectra in the correct order facilitating
    the manual/semi-automatic analysis and identification of matches.
    Minimal necessary columns are:

    :param df: the main dataframe of instance PeakMatches1D
    :param referenceSG: Mandatory. the spectrumGroup containing the reference Spectra.
    :param controlSG:   Mandatory. the spectrumGroup containing the Control Spectra.
    :param targetSG:    Mandatory. the spectrumGroup containing the Target Spectra.
    :param displacerSG: Optional.  the spectrumGroup containing the Displacer Spectra.
    :param getReferencesFromSample: Fetch the reference spectra from the Link
                                    targetSpectrum.Sample > SampleComponents > Substances > reference Spectra

    # MinimalColumns = [
                   'Reference_Pid','Control_Pid','Target_Pid','Displacer_Pid', # spectra Pids from SGs
                   'Reference_Substance_Name','Reference_Substance_Pid', '_IsPlaceHolder','_ID'
                   ]

    """
    from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _getReferencesFromSample

    ##### error checking #####
    if not all([controlSG, targetSG]):
        getLogger().warning('Cannot setup Data without Control/Target SpectrumGroup')
        return df

    controlSpectra = controlSG.spectra
    targetSpectra = targetSG.spectra
    displacerSpectra = []  # not mandatory
    referenceSpectra = []  # not mandatory

    if len(controlSpectra) == 0:
        getLogger().warning('Cannot setup Data without Control/Target Spectra')
        return df
    if not displacerSG:
        displacerSpectra = [None]*len(controlSpectra) # make the same length of other Groups
    else:
        displacerSpectra = displacerSG.spectra
    if not referenceSG:
        referenceSpectra = [None]*len(controlSpectra) # make the same length of other Groups
    else:
        referenceSpectra = referenceSG.spectra

    allSpectraGroups = [controlSpectra, targetSpectra, displacerSpectra]
    spectraLenghts = [len(ll) for ll in allSpectraGroups]
    if not len(set(spectraLenghts)) == 1:
        getLogger().warning('Cannot setup Data with a spectra count mismatched among SpectrumGroups')
        return df

    ####### ok to continue #######
    for i, (controlSP, targetSP, displacerSP) in enumerate(zip(*allSpectraGroups)):
        _ID = _getUniqueID()
        if getReferencesFromSample: #get the singleton from the target spectrum linked sample
            references = _getReferencesFromSample(targetSP)
            for j, singletonRef in enumerate(references):
                substance = _fetchSubstanceFromReferenceSpectrum(singletonRef)
                _ID = _getUniqueID()
                if singletonRef in referenceSpectra:
                    df.loc[_ID, mv.Reference_Pid] = singletonRef.pid
                if substance:
                    df.loc[_ID, mv.Reference_SubstancePid] = substance.pid
                    df.loc[_ID, mv.Reference_SubstanceName] = substance.name
                df.loc[_ID, mv.Control_Pid] = controlSP.pid
                df.loc[_ID, mv.Target_Pid] = targetSP.pid
                if displacerSP is not None:
                    df.loc[_ID, mv.Displacer_Pid] = displacerSP.pid
                if targetSP.sample is not None:
                    df.loc[_ID, mv.Sample_Name] = targetSP.sample.name
                df.loc[_ID, mv._ID] = _ID
                df.loc[_ID, mv._IsPlaceHolder] = True

        else:
            try:
                referenceSP = referenceSpectra.pop(i)
                if referenceSP:
                    df.loc[_ID, mv.Reference_Pid] = referenceSP.pid
            except:
                getLogger().warning('Cannot fully setup dataSet. Reference Spectrum not found')
            df.loc[_ID, mv.Control_Pid] = controlSP.pid
            df.loc[_ID, mv.Target_Pid] = targetSP.pid
            df.loc[_ID, mv._ID] = _ID
            df.loc[_ID, mv._IsPlaceHolder] = True

    return df


def _removePlaceHolders(df):
    """
    Filter out all placeholders from the DataFrame.
    """
    if mv._IsPlaceHolder in df.columns:
        df = df[~df[mv._IsPlaceHolder].astype(bool)]
    return df


def _removeRows4EmptyColumns(df, columns):
    """
    Remove rows where are missing the values for given columns. Return the filtered dataframe
    """
    df = df.dropna(subset=columns, how='all')
    return df

def _removeRows4DuplicatedColumns(df, columns):
    """
    Remove rows where are duplicated values for given columns. Return the filtered dataframe
    """
    df = df.drop_duplicates(subset=columns, keep='last')
    return df

########################################################################
################## Links to Datasets and data objects ##################
########################################################################

# TODO: convert this in a subclass of Dataset (e.g. Structure Ensemble)?

def newMatchingDataSet(project, name):
    dataFrame = PeakMatches1D()
    sgDataFrame = SGDataFrame()
    return _newDSfromDF(dataFrame, sgDataFrame=sgDataFrame, project=project, dsName=name)

def getDataFrameFromMatchingDataset(dataset):
    """
    Get a screening matching Dataframe from a ccpn Dataset.
    The dataFrame containing the Matching Pandas DataFrame is stored in the Data object of a dataset.
    Data is named with the uuid defined in the MatchingVariable file.
    The actual dataframe is stored in the Data dict and retrieved with the dataset uuid.
    """
    if dataset is not None and not dataset.isDeleted:
        data = dataset.getData(dataset.uuid)
        if data:
            df = data.parameters.get(dataset.uuid)
            if isinstance(df, pd.DataFrame):
                return df

def getSGroupsFromMatchingDataset(dataset):
    """
    Get a the stored spectrumGroups used in the matching calculations as input data.
    :return dict {mv.S:thePid ... }
    """
    vv = mv.SGsPrefixes
    sgDict = {v:None for v in vv}
    if dataset is not None and not dataset.isDeleted:
        data = dataset.getData(dataset.uuid)
        if data:
            df = data.parameters.get(mv.SGpids)
            if not isinstance(df, pd.DataFrame):
                getLogger().warning('SpectrumGroups Not Defined.')
                return sgDict
            df = df.where(pd.notnull(df), None)
            if isinstance(df, pd.DataFrame):
                sgDict.update({v:df[v].values[-1] for v in vv})
    return sgDict

def _getSpectrumGroupFromDict(project, sgDict,  keyName):
    """
    Get a spectrumGroup from a dict of pids.
    """
    try:
        sg = project.getByPid(sgDict.get(keyName))
        return sg
    except Exception as e:
        getLogger().debug2('No spectrumGroup found for %s. Error: %s' %(keyName,e))

def updateSGroupsInMatchingDataset(dataset, sgDict):
    """
    Get a the stored spectrumGroups used in the matching calculations as input data.
    :return dict {mv.S:thePid ... }
    """
    if dataset is not None and not dataset.isDeleted:
        data = dataset.getData(dataset.uuid)
        if data:
            df = data.parameters.get(mv.SGpids)
            if isinstance(df, pd.DataFrame):
                for v in mv.SGsPrefixes:
                    df[v] = [sgDict.get(v)]



def _newDSfromDF(dataFrame, project, dsName, sgDataFrame=None):
    from ccpn.util.Common import _incrementObjectName, _isValidInput
    from ccpn.core.lib.ContextManagers import undoBlockWithoutSideBar

    with undoBlockWithoutSideBar():
        dsName = _incrementObjectName(project, DataSet._pluralLinkName, dsName)
        if not _isValidInput(dsName, allowNonAlpha=True, extraAllowedCharacters=['_', '-']):
            getLogger().warn('Dataset name contains illegal characters. Replaced with a default name')
            dsName = None # use API default
        dataSet = project.newDataSet(name=dsName, uuid=mv.DSkey)
        ccpnData = dataSet.newData(name=dataSet.uuid, attachedObjectPid=dataSet.pid)
        ccpnData.setParameter(dataSet.uuid, dataFrame)
        ccpnData.setParameter(mv.SGpids, sgDataFrame)
        return dataSet

def _updateDataFrameinDataSet(dataset, dataframe, sgDataFrame=None):
    if dataset:
        data = dataset.getData(dataset.uuid)
        if data:
            data.setParameter(dataset.uuid, dataframe)
            if sgDataFrame is not None:
                data.setParameter(mv.SGpids, sgDataFrame)

def _getScreeningDataSets(project):
    """
    :return: a list of Datasets containing the specific uuid. These are used for storing screening dataFrames.
    """
    return [ds for ds in project.dataSets if ds.uuid == mv.DSkey if not ds.isDeleted]

def _mergeDataFrames(dfs, mergeOnHeaderNames, headerSuffixes=None, ):
    """
    implementation of merging multiple dataframes. Internal Pandas deals only with two DF at the time.
    :param dfs: a list of dataframes to be merged
    :param mergeOnHeaderNames: list of header names where to merge the dataframes
    :param headerSuffixes: extra suffix to add to the columns to added to the new merged dataframe.
                            if None, added "_incrementalCount"

    :return:
        DF1              DF2               DF3
    a | b | c    +    a | b | c    +    a | b | c

    merge on ['a', 'b'] and add suffixes ['_DF1', '_DF2', '_DF3',]

    result:

                  DF
    a | b | c_DF1 | c_DF2 | c_DF3 |


    """
    from functools import reduce

    if headerSuffixes is None:
        headerSuffixes = []
        for i, df in enumerate(dfs):
            suffix = df.columns.name or f'_{i}'
            headerSuffixes.append(suffix)

    ## first rename all identical headers among dataframes so that can be distinguished,
    ## except the one where we need to merge on.
    for df, headerSuffix in zip(dfs, headerSuffixes):
        columnsToRename = [cc for cc in df.columns if cc not in mergeOnHeaderNames]
        newColumnNames = {oldName: oldName + headerSuffix for oldName in columnsToRename}
        df.rename(columns=newColumnNames, inplace=True)
    mergedFrame = reduce(lambda left, right: pd.merge(left, right, how='outer', on=mergeOnHeaderNames), dfs)
    return mergedFrame

#####################################################################################################################
#########################################  Mock Data  ###############################################################
#####################################################################################################################

def _getMockPeakMatches1D(maxSubstances=10, maxPeaksPerSU=10, calculateScores=True):
    """
    :return: A mock PeakMatches1D dataframe for testing purposes
           # scores are calculated on the testing routines.
    """
    ppmSignalRange_19F = - np.arange(50, 90, 0.09)

    data = PeakMatches1D()
    seenPositions = []
    for i in range(maxSubstances):
        for j in np.linspace(0.1, 0.9, maxPeaksPerSU):
            pos = random.choice(ppmSignalRange_19F)
            while pos in seenPositions:
                pos = random.choice(ppmSignalRange_19F)
            seenPositions.append(pos)

            lw = random.choice(np.arange(0.01, 0.05, 0.001))
            ij =  str('%s'%(i+j)).replace('.','')
            data.loc[(i+j), mv.Reference_PeakHeight] = 100*random.random()
            data.loc[(i+j), mv.Reference_PeakVolume] = 1000*random.random()
            data.loc[(i+j), mv.Reference_PeakPosition] = pos
            data.loc[(i+j), mv.Reference_PeakLw] = random.choice(np.arange(0.01, 0.05, 0.001))
            data.loc[(i+j), mv.Reference_PeakSNR] = 30*random.random()
            data.loc[(i+j), mv.Reference_PeakIsConfirmed] = False
            data.loc[(i+j), mv.Target_PeakPosition] = pos
            data.loc[(i+j), mv.Target_PeakHeight] = 800*random.random()
            data.loc[(i+j), mv.Target_PeakVolume] = 750*random.random()
            data.loc[(i+j), mv.Target_PeakLw] =  lw
            data.loc[(i+j), mv.Target_PeakSNR] = 14*random.random()
            data.loc[(i+j), mv.Control_PeakPosition] = pos
            data.loc[(i+j), mv.Control_PeakHeight] = 1000*random.random()
            data.loc[(i+j), mv.Control_PeakVolume] = 950*random.random()
            data.loc[(i+j), mv.Control_PeakLw] =  lw
            data.loc[(i+j), mv.Control_PeakSNR] = 14*random.random()
            data.loc[(i+j), mv.Displacer_PeakPosition] = pos
            data.loc[(i+j), mv.Displacer_PeakHeight] = 950*random.random()
            data.loc[(i+j), mv.Displacer_PeakVolume] = 9500*random.random()
            data.loc[(i+j), mv.Displacer_PeakLw] =  lw
            data.loc[(i+j), mv.Displacer_PeakSNR] = 14*random.random()
            data.loc[(i+j), mv.Reference_PeakPid] = 'Reference_PeakPid_%s'%(ij)
            data.loc[(i+j), mv.Control_PeakPid] = 'Control_PeakPid_%s'%(ij)
            data.loc[(i+j), mv.Target_PeakPid] = 'Target_PeakPid_%s'%(ij)
            data.loc[(i+j), mv.Reference_PeakListPid] = 'Reference_PeakListPid_%s'%i
            data.loc[(i+j), mv.Reference_SubstancePid] = 'SU:Substance_%s'%i
            data.loc[(i+j), mv.Reference_SubstanceName] = 'Substance_%s'%i
            data.loc[(i+j), mv.Reference_Pid] = 'SP:Reference_Pid_%s'%i
            data.loc[(i+j), mv.Control_Pid] = 'SP:Control_Pid_%s'%i
            data.loc[(i+j), mv.Target_Pid] = 'SP:Target_Pid_%s'%i
            data.loc[(i+j), mv.Target_PeakListPid] = 'PL:Target_PeakListPid_%s'%i
            data.loc[(i+j), mv.Control_PeakListPid] = 'PL:Control_PeakListPid_%s'%i
            data.loc[(i+j), mv.Sample_Name] = 'Sample_Name_%s'%i
            data.loc[(i+j), mv.SpectrumHit_Name] = 'SpectrumHit_Name_%s'%i
            data.loc[(i+j), mv.ExperimentType_Name] = 'ExperimentType_Name_%s'%i
            data.loc[(i+j), mv.SpectrumHit_Score] = 'SpectrumHit_Score_%s'%i
            data.loc[(i+j), mv.Reference_Colour] = '#000000'
            data.loc[(i+j), mv.Control_Colour] = '#000000'
            data.loc[(i+j), mv.Target_Colour] = '#000000'
            data.loc[(i+j), mv.Reference_Flag_Colour] = mv.HitFlags.get(mv.HIT)
            data.loc[(i+j), mv._ID] = ij
    data.set_index(data[mv._ID], inplace=True, drop=False)
    if calculateScores:
        data = reCalculateScoresByMode(data,
                                  mode=mv.Height,
                                  funcName=pa.RelativeChange.MethodName,
                                  calculation=mv.CalculationEngine)
    return data

def _getSubstancesMockData(maxSubstances=10, maxPeaksPerSU=10):
    data = _getMockPeakMatches1D(maxSubstances=maxSubstances, maxPeaksPerSU=maxPeaksPerSU)
    pids = data[mv.Reference_SubstancePid].dropna().unique()

    data = reCalculateScoresByMode(data,
                                   mode=mv.Height,
                                   funcName=pa.RelativeChange.MethodName,
                                   calculation=mv.CalculationEngine)
    suData = buildReferencesDataFrame(df=data,
                                      referenceSubstancePids=pids, )
    return suData

# df = _getMockPeakMatches1D()
# df.to_excel('/Users/luca/Desktop/test.xlsx')
