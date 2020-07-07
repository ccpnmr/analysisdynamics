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
__modifiedBy__ = "$modifiedBy: CCPN $"
__dateModified__ = "$dateModified: 2017-07-07 16:32:24 +0100 (Fri, July 07, 2017) $"
__version__ = "$Revision: 3.0.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2017-04-07 10:28:42 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

from PyQt5 import QtCore, QtGui, QtWidgets
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.util.Logging import getLogger
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.CompoundView import CompoundView
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.LinearRegionsPlot import LinearRegionsPlot
from ccpn.ui.gui.widgets.Column import ColumnClass, Column
from ccpn.ui.gui.widgets.CompoundWidgets import ListCompoundWidget
from ccpn.ui.gui.widgets.ListWidget import ListWidget
from ccpn.ui.gui.modules.PeakTable import PeakListTableWidget
from ccpn.core.DataSet import DataSet
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Spacer import Spacer
from functools import partial
from ccpn.core.SpectrumHit import SpectrumHitPeakList
from ccpn.core.lib.Notifiers import Notifier
from ccpn.ui.gui.widgets.GuiTable import GuiTable, _getValueByHeader, _setValueByHeader
from ccpn.util.Common import makeIterableList
from ccpn.ui.gui.widgets.Splitter import Splitter
from ccpn.ui.gui.widgets.PulldownListsForObjects import DataSetPulldown,_PulldownABC
import pandas as pd
import ccpn.AnalysisScreen.lib.experimentAnalysis.MatchingVariables.MatchingVariables_301 as mv
from ccpn.core.lib.ContextManagers import undoStackBlocking, notificationBlanking, \
    BlankedPartial, undoBlock, notificationEchoBlocking
from collections import OrderedDict as od
from ccpn.ui.gui.widgets.Column import ColumnClass

from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchesObjects import _getScreeningDataSets,\
    getDataFrameFromMatchingDataset, buildReferencesDataFrame, _getDFforReference, PeakMatches1D

'''
moduleName = 'Hit Analysis:1' # The displayed  module name you want to get information from.
hitsModule = mainWindow.moduleArea.modules[moduleName]

'''

LASTDISPLAY = 'Last Opened'
NEW = 'New'


class ReferenceTable(GuiTable):
    """
    Table containing reference information. Scores and values are calculated on the fly from the main dataframe
    stored in datasets.
    """
    className = 'ReferenceTable'
    OBJECT = 'object'
    TABLE = 'table'

    def __init__(self, parent, mainWindow, moduleParent, dataFrame, **kwds):
        self.mainWindow = mainWindow
        self.dataFrameObject = None

        super().__init__(parent=parent, mainWindow=self.mainWindow, dataFrameObject=None,  # class collating table and objects and headings,
                            setLayout=True, autoResize=True, multiSelect=True,
                            enableMouseMoveEvent=False,
                            selectionCallback=self.selection,
                            actionCallback=self.action, checkBoxCallback=self.actionCheckBox,  grid=(0, 0))
        self.moduleParent = moduleParent
        self.columns = ColumnClass([
            ('#', lambda row: _getValueByHeader(row, mv.Serial),  '', None, None),
            ('Reference', lambda row: _getValueByHeader(row, mv.Reference_Name), '', None, None),
            ('Reference \nTot Score', lambda row: _getValueByHeader(row, mv.Reference_Score), '', None, None),
            ('SpectrumHit', lambda row: _getValueByHeader(row, mv.SpectrumHit_Name), '', None, None),
            ('SpectrumHit \nTot Score', lambda row: _getValueByHeader(row, mv.SpectrumHit_Score), '', None, None),
            ('Sample',lambda row: _getValueByHeader(row, mv.Sample_Name), '', None, None),
            ('% Matched \nPeaks', lambda row: _getValueByHeader(row, mv.Reference_MatchedStatus), '', None, None),
            ('Matching \nConfidence', lambda row: _getValueByHeader(row, mv.Reference_MatchScore), '', None, None),
            ('Confirmed', lambda row: _getValueByHeader(row, mv.Reference_isConfirmed), '',
                        lambda row, value: _setValueByHeader(row, mv.Reference_isConfirmed, value), None),
            (mv.Reference_Pid,lambda row: _getValueByHeader(row, mv.Reference_Pid), '', None, None),
            ])
        self._hiddenColumns = [mv.Reference_Pid]
        self._dataFrame = dataFrame
        # self.build(dataFrame)

    def selection(self, *args):
        selectedSeries = self.getSelectedObjects()
        _mainData = self.moduleParent.data
        referencePids = [sel[mv.Reference_Pid] for sel in selectedSeries]
        # print('referencePids', selectedSeries)
        dfs = []
        for pid in referencePids:
            matchingData = _getDFforReference(_mainData, pid)
            if matchingData is not None:
                dfs.append(matchingData)
        matchingDataFrame = pd.concat(dfs)
        targetTable = self.moduleParent.matchingTable
        targetTable.dataFrame = matchingDataFrame

    def action(self, *args):
        print('action')

    def actionCheckBox(self, *args):
        print('checkBox changed', args)

    @property
    def dataFrame(self):
        return self._dataFrame

    @dataFrame.setter
    def dataFrame(self, dataFrame):
        self._dataFrame = dataFrame
        self.build(dataFrame)

    def build(self, dataFrame):
        self.clear()
        self.moduleParent.matchingTable.clear()
        self.dfo = self.getDataFromFrame(table=self, df=dataFrame, colDefs=self.columns,
                                         hiddenColumns=self._hiddenColumns)
        self.setTableFromDataFrameObject(dataFrameObject=self.dfo, columnDefs=self.columns)

class SingleMatchPeakTable(GuiTable):
    """
    Table containing reference/control and target single peak information.
    Scores and values are calculated on the fly from the main dataframe stored in datasets.
    """
    className = 'SingleMatchPeakTable'
    OBJECT = 'object'
    TABLE = 'table'

    def __init__(self, parent, mainWindow, moduleParent, dataFrame, **kwds):
        self.mainWindow = mainWindow
        self.dataFrameObject = None

        super().__init__(parent=parent, mainWindow=self.mainWindow, dataFrameObject=None,  # class collating table and objects and headings,
                            setLayout=True, autoResize=True, multiSelect=True,  selectionCallback=self.selection,
                            enableMouseMoveEvent=False,
                            actionCallback=self.action, checkBoxCallback=self.actionCheckBox,  grid=(0, 0))
        self.moduleParent = moduleParent
        self.columns = ColumnClass([
            (mv._RefPeakPosition, lambda row: _getValueByHeader(row, mv.Reference_PeakPosition), '', None, None),
            (mv._ControlPeakPosition, lambda row: _getValueByHeader(row, mv.Control_PeakPosition), '', None, None),
            (mv._TargetPeakPosition, lambda row: _getValueByHeader(row, mv.Target_PeakPosition), '', None, None),

            (mv._ControlPeakHeight, lambda row: _getValueByHeader(row, mv.Control_PeakHeight), '', None, None),
            (mv._TargetPeakHeight, lambda row: _getValueByHeader(row, mv.Target_PeakHeight), '', None, None),

            (mv._ControlPeakLW, lambda row: _getValueByHeader(row, mv.Control_PeakLw), '', None, None),
            (mv._TargetPeakLW, lambda row: _getValueByHeader(row, mv.Target_PeakLw), '', None, None),

            (mv._ControlPeakVolume, lambda row: _getValueByHeader(row, mv.Control_PeakVolume), '', None, None),
            (mv._TargetPeakVolume, lambda row: _getValueByHeader(row, mv.Target_PeakVolume), '', None, None),

            (mv.Score, lambda row: _getValueByHeader(row, mv.SpectrumHit_PeakScore), '', None, None),
            (mv._RTDeltaShift, None, '', None, None),
            (mv._AbsRTDeltaShift, None, '', None, None),
            (mv._CTDeltaShift, None, '', None, None),
            (mv._AbsCTDeltaShift, None, '', None, None),
            ('Matching \nConfidence', lambda row: _getValueByHeader(row, mv.Reference_PeakMatchScore), '', None, None),
            # ('Reference shifted\nover tollerance', lambda row: _getValueByHeader(row, mv.Reference_ShiftedOverTolerance), '', None, None),
            ('PeakList \n colour', None, '', None, None),
            (mv._ID, lambda row: _getValueByHeader(row, mv._ID), '', None, None),
            ])

        self._hiddenColumns = [
            # mv._ControlPeakPosition, mv._TargetPeakPosition,
            mv._ControlPeakHeight, mv._TargetPeakHeight,
            mv._ControlPeakLW, mv._TargetPeakLW,
            mv._ControlPeakVolume, mv._TargetPeakVolume,
            mv._AbsRTDeltaShift, mv._AbsCTDeltaShift,mv._ID,
            ]
        self._dataFrame = dataFrame
        # self.build(dataFrame)

    def selection(self, *args):
        selectedSeries = self.getSelectedObjects()


        _mainData = self.moduleParent.data
        _ids = list(set([sel[mv._ID] for sel in selectedSeries]))
        _mainData.set_index(_mainData[mv._ID], inplace=True, drop=False)
        for index in _ids:
            row = _mainData.getRowByIndex(index)
            referencePeakPid = row[mv.Reference_PeakPid]
            controlPeakPid = row[mv.Control_PeakPid]
            targetPeakPid = row[mv.Target_PeakPid]
            self.moduleParent.current.peaks = [self.moduleParent.project.getByPid(x) for x in [referencePeakPid, controlPeakPid, targetPeakPid]]
            break # allow only one selection for the moment


    def action(self, *args):
        print('action')

    def actionCheckBox(self, *args):
        print('checkBox changed', args)

    @property
    def dataFrame(self):
        return self._dataFrame

    @dataFrame.setter
    def dataFrame(self, dataFrame):
        self._dataFrame = dataFrame
        self.build(dataFrame)

    def build(self, dataFrame):
        self.clear()
        self.dfo = self.getDataFromFrame(table=self, df=dataFrame, colDefs=self.columns, hiddenColumns=self._hiddenColumns)
        self.setTableFromDataFrameObject(dataFrameObject=self.dfo, columnDefs=self.columns)


class HitsAnalysis(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2
    settingsPosition = 'left'
    className = 'HitAnalysis'

    def __init__(self, mainWindow, name='Hit Analysis', **kwds):
        super(HitsAnalysis, self)
        CcpnModule.__init__(self, mainWindow=mainWindow, name=name)
        self.project = None
        self.mainWindow = None
        self.application = None

        if mainWindow:
            self.mainWindow = mainWindow
            self.project = self.mainWindow.project
            self.application = self.mainWindow.application
            self.moduleArea = self.mainWindow.moduleArea
            self.preferences = self.application.preferences
            self.current = self.application.current
            self._currentPeaksNotifier = Notifier(self.current, [Notifier.CURRENT], targetName='peaks',
                                                  callback=self._currentPeaksNotifierCallback, onceOnly=True)
            self.silentCurrentPeaksSelection = True
        self._addMainWidgets()
        self._createSettingsWidgets()

        self._data = None
        if self.project:
            datasets = _getScreeningDataSets(self.project)
            self._datasetsListPulldown.setData(texts=[x.title for x in datasets], headerText='Empty',headerEnabled=True,
                                               objects=datasets, )

    ###### main dataset

    @property
    def data(self):
        return self._data

    @data.setter
    def data(self, dataFrame):
        self._data = dataFrame
        self._buildReferenceTable()

    def _buildReferenceTable(self):
        referencePids = self.data[mv.Reference_Pid].unique()
        if self.project:
            references = [self.project.getByPid(x) for x in referencePids if x is not None]
            referenceDF = buildReferencesDataFrame(self.data, references, self.project,
                                                   referenceDeltaScoreCalcMode='sum',
                                                   scaleDeltaScores=False)
            self.hitTable.dataFrame = referenceDF

    def _setDataFromPulldown(self, *args):
        selectedObject = self._datasetsListPulldown.getObject()
        if selectedObject == 'Empty':
            self.data = PeakMatches1D()
            return
        if selectedObject is not None:
            df = getDataFrameFromMatchingDataset(selectedObject)
            self.data = df


    def _addMainWidgets(self):
        self._datasetsListPulldown = PulldownList(parent=self.mainWidget,
                                                  callback=self._setDataFromPulldown,
                                                  grid=(0, 0))

        displayHitbyLabel = Label(self.mainWidget, 'Display by:', grid=(0, 1),)
        displayHitby = RadioButtons(self.mainWidget, ['Samples', 'Substances'], selectedInd=1, exclusive=True,
                                    callback=None, grid=(0, 2))
        self._datasetsListPulldown.setMaximumHeight(50)

        # add a splitter
        self.tablesFrame = Frame(self.mainWidget, setLayout=True, showBorder=False, grid=(1, 0))
        self._tableSplitter = Splitter(self, setLayout=True, horizontal=False)
        # self._tableSplitter.setChildrenCollapsible(False)
        self.tablesFrame.getLayout().addWidget(self._tableSplitter, 0, 0)

        tableFrameRow = 0
        self.firstTableFrame = Frame(self.mainWidget, setLayout=True, showBorder=False, grid=(tableFrameRow, 0))
        self.hitTableLabel = Label(self.firstTableFrame, text='Total Scores', vAlign='t', grid=(0, 0))
        self.hitTable = ReferenceTable(self.firstTableFrame, mainWindow=self.mainWindow,
                                       dataFrame=pd.DataFrame(), moduleParent =self )


        self.hitTable._selectOverride = True
        # self.hitTable.setSizePolicy(QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Fixed)

        tableFrameRow +=1
        self.secondTableFrame = Frame(self.mainWidget, setLayout=True, showBorder=False, grid=(tableFrameRow, 0))
        self.matchingTableLabel = Label(self.secondTableFrame, text='Single Scores', vAlign='t', grid=(0, 0))
        self.matchingTable = SingleMatchPeakTable(self.secondTableFrame, mainWindow=self.mainWindow,
                                                  dataFrame=pd.DataFrame(), moduleParent=self,
                                                  grid=(1, 0),)
        self.matchingTable._selectOverride = True
        self._selectDefaultFirstRow = True  # select the first row on matching table as default
        self._tableSplitter.addWidget(self.firstTableFrame)
        self._tableSplitter.addWidget(self.secondTableFrame)

        self.hitTable.setMinimumHeight(100)
        self.matchingTable.setMinimumHeight(100)
        self._tableSplitter.setStretchFactor(1,1)
        self.mainWidget.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.tablesFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.firstTableFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.secondTableFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.mainWidget.setContentsMargins(20, 20, 20, 20)

    def _createMarksOnPeakHits(self):
        if self._markHitPositions:
            self.project.deleteObjects(*self.project.marks)
            for p in self.current.spectrumHit._getPeakHits():
                self.project.newMark(colour=p.peakList.spectrum.sliceColour, positions=p.position,
                                     axisCodes=p.peakList.spectrum.axisCodes)

    @staticmethod
    def _getSelectedObject(table, row, headerName):
        '''
        :param headerName: PID Str header name as in dataFrame
        :return: object
        '''
        obj = None
        for i in range(table.horizontalHeader().count()):
            if table.horizontalHeaderItem(i).text() == headerName:
                pid = table.item(row, i).text()
                obj = table.project.getByPid(pid)
        return obj

    @staticmethod

    def _getSelectedValueForHeader(table, row, headerName):
        '''
        :param headerName: PID Str header name as in dataFrame
        :return: value
        '''
        text = None
        for i in range(table.horizontalHeader().count()):
            if table.horizontalHeaderItem(i).text() == headerName:
                text = table.item(row, i).text()
        return text

    def _openSpectrumHitOnNewDiplay(self, data):
        from ccpn.ui.gui.lib.MenuActions import _openItemObject
        row = data.get('row')

        return
        # TODO
        # spectrumHit = self._getSelectedObject(self.hitTable, row, mv.SpectrumHit_Pid)
        # spectrum = self._getSelectedObject(self.hitTable, row, mv.Reference_Pid)
        # if spectrum and spectrumHit:
        #     _openItemObject(self.mainWindow, [spectrumHit, spectrum])

    def singleMatchTableSelectionCallback(self, data):
        '''
        set current peaks
        '''
        return
        # TODO
        self.matchingTable._selectOverride = True
        selectedRows = self.matchingTable.getSelectedRows()
        referencePeaks = []
        matchedPeaks = []
        for row in selectedRows:
            referencePeak = self._getSelectedObject(self.matchingTable, row, Reference_PeakPid)
            matchedPeak = self._getSelectedObject(self.matchingTable, row, MatchedPeakPid)
            matchedPeaks.append(matchedPeak)
            referencePeaks.append(referencePeak)
        self.silentCurrentPeaksSelection = True
        self.current.peaks = referencePeaks+matchedPeaks
        strips = self._getStrips()
        for strip in strips:
            if strip:
                if len(referencePeaks)>0:
                    self._navigateToPeakPosition(strip, referencePeaks[-1])



    def singleMatchTableActionCallback(self, data):
        return
        # TODO
        row = data.get('row')
        referencePeak = self._getSelectedObject(self.matchingTable, row, Reference_PeakPid)
        matchedPeak = self._getSelectedObject(self.matchingTable, row, MatchedPeakPid)
        print('not implemented yet')



    def _navigateToPeakPosition(self, strip, peak):
        from ccpn.ui.gui.lib.Strip import navigateToPositionInStrip, _getCurrentZoomRatio

        if strip is not None:
            if peak is not None:
                widths = _getCurrentZoomRatio(strip.viewRange())
                navigateToPositionInStrip(strip=strip, positions=peak.position, widths=widths)


    def _setSpectrumHitTable(self, df=None):
        "Sets the SpectrumHitTable."
        if df is None:
            self.hitTable.clear()

        if df is not None:
            strDf = df.astype(str)
            self.hitTable.setData(strDf)
            # if len(df)>0:
            #     self.hitTable.selectIndex(0)


    def _setReferenceMatchesTable(self, df=None):
        "Sets the SpectrumHitTable."

        self.matchingTable.clear()

        if df is not None:
                strDf = df.astype(str)
                self.matchingTable.setData(strDf)
                # if len(df)==1:
                #     self.matchingTable.selectIndex(0)

    def _getDataFramesDict(self, dataset=None):
        if dataset is None:
            dataset = self._datasetsListPulldown.getSelectedObject()
        if dataset:
            # get the first data
            if len(dataset.data)>0:
                datum = dataset.data[0]
                return datum



    def _setSpectrumHitTableFromDSPulldown(self, *args):
        # TODO
        return
        df = self._getDataFrameFromKey(key=mv.Matches1Dname)
        self.matchingTable.clear()
        self.hitTable.clear()
        self._setSpectrumHitTable(df)

    def _createSettingsWidgets(self):
        self.settingsWidget.setContentsMargins(20, 20, 20, 20)
        row = 0
        self.displayLabel = Label(self.settingsWidget, 'Show on display(s)', grid=(row, 0))
        # self.displaysWidget = ListCompoundWidget(self.settingsWidget,
        #                                          grid=(row, 1), vAlign='top', hAlign='left',
        #                                          vPolicy='minimum', orientation='top',
        #                                          labelText='', # don't use this label, offsets the layout
        #                                          tipText='SpectrumDisplay modules to respond to double-click',
        #                                          texts= [LASTDISPLAY] + [display.pid for display in
        #                                                         self.application.ui.mainWindow.spectrumDisplays],
        #                                          defaults=[LASTDISPLAY]
        #                                          )
        # self.displaysWidget.setMaximumHeight(100)
        # self.displaysWidget.setPreSelect(self._fillDisplayWidget)
        row +=1
        self.displayControlSpectraLabel = Label(self.settingsWidget, 'Show Control Spectra', grid=(row, 0))
        self._displayControlSpectraCheckBox = CheckBox(self.settingsWidget, checked=True,  grid=(row, 1))

    def _getDisplays(self):
        """
        Return the selected display in the setting listWidget
        """
        displays = []
        # check for valid displays
        gids = self.displaysWidget.getTexts()

        if len(gids) == 0:

            getLogger().warning('No Display(s). Open or select a Display')
            return []

        for gid in gids:
            if gid == LASTDISPLAY:
                availableDisplays =  self.mainWindow.spectrumDisplays
                if len(availableDisplays)>0:
                    displays.append(availableDisplays[-1])
            else:
                display = self.application.getByGid(gid)
                displays.append(display)
        return list(set(displays))


    def _getStrips(self):
        displays = self._getDisplays()
        strips = []
        for display in displays:
            if display is not None:
                if len(display.strips)>0:
                    strip = display.strips[-1]
                    if not strip.isDeleted:
                        strips.append(strip)

        return strips


    def _fillDisplayWidget(self):
        ll = ['> select-to-add <'] + [LASTDISPLAY] + [display.pid for display in self.mainWindow.spectrumDisplays]
        self.displaysWidget.pulldownList.setData(texts=ll)

    def _hitSelectionTableCallback(self, data):
        """
        selection callback
        """
        # self.project.blankNotification()
        # self.current.peaks = []
        # self.project.unblankNotification()
        # TODO
        return

        self.hitTable._selectOverride = True
        selectedRows = self.hitTable.getSelectedRows()

        references = []
        referencePids = []
        matchedSpectra= []
        for row in selectedRows:
            spectrumHit = self._getSelectedObject(self.hitTable, row, SpectrumHitPid)
            reference = self._getSelectedObject(self.hitTable, row, ReferencePid)
            referencePid = self._getSelectedValueForHeader(self.hitTable, row, ReferencePid)
            matchedSpectra.append(spectrumHit)
            references.append(reference)
            referencePids.append(referencePid)

        self._populateSingleMatchesTable(referencePids)
        # quick hack to get control spectra as well as target spectra
        controlSpectra = []
        if self._displayControlSpectraCheckBox.get():
            for reference in references:
                if len(reference.referenceSubstance.sampleComponents)>0:
                    controlSpectra.extend(reference.referenceSubstance.sampleComponents[0].sample.spectra)
        samplesSpectra = list(set(controlSpectra+matchedSpectra))
        self._displaySpectra(references+samplesSpectra)
        if all(references): #todo change and store the colour codes
            peakLists = [pl for sp in references for pl in sp.peakLists]
            self._colourTableFromPeaks(self.matchingTable, peakLists)


        if self._selectDefaultFirstRow:
            self._selectRowsOnTable(self.matchingTable, rows=[0], doCallback=True, scrollToSelection=True)


    def _populateSingleMatchesTable(self, spectraPids):
        '''
        get table from dataset.data parameters for the relative pid
        '''
        # TODO
        return
        dfs = []
        # todo change to pass in the pid list and not the object list
        for spectrumPid in spectraPids:
            if spectrumPid is not None:
                df = self._getDataFrameFromKey(key=spectrumPid)
                dfs.append(df)
        if len(dfs)>0:
            matchesDf = pd.concat(dfs)
            self._setReferenceMatchesTable(matchesDf)

    def _currentPeaksNotifierCallback(self, *args):
        # TODO
        return
        referencesDF = self._getDataFrameFromKey(Matches1Dname)
        currentPeaks = list(self.current.peaks)
        if len(currentPeaks) > 0:
            if not self.silentCurrentPeaksSelection:
                peaksPids = []
                dfs = [df for key, df in self._getDataFramesDict().parameters.items() if key != Matches1Dname]

                for df in dfs:
                    if df is not None:
                        for peak in currentPeaks:
                            matchedResult = df.loc[df[MatchedPeakPid] == peak.pid]
                            if matchedResult.shape[0] > 0:
                                r = list(matchedResult[Reference_PeakPid].values)
                                m = list(matchedResult[MatchedPeakPid].values)
                                peaksPids.extend(r+m)
                            referenceResult = df.loc[df[Reference_PeakPid] == peak.pid]
                            if referenceResult.shape[0] > 0:
                                r = list(referenceResult[Reference_PeakPid].values)
                                m = list(referenceResult[MatchedPeakPid].values)
                                peaksPids.extend(r + m)

                spectra = []
                selectPeaks = []
                addToCurrentPeaks = []
                for peakPid in list(set(peaksPids)):
                    peak = self.project.getByPid(peakPid)
                    if peak is not None:
                        if peak.peakList.spectrum.pid in referencesDF.index:
                            spectra.append(peak.peakList.spectrum)
                            selectPeaks.append(peak)
                    addToCurrentPeaks.append(peak)

                spectra = list(set(spectra))
                self.silentCurrentPeaksSelection = True

                spectraPids = [sp.pid for sp in spectra]
                peakPids = [p.pid for p in selectPeaks]
                # print(spectraPids, peaksPids)
                self._selectDefaultFirstRow=False
                self._selectRowsOnTable(self.hitTable, spectraPids, doCallback=True, scrollToSelection=True)
                self._selectRowsOnTable(self.matchingTable, peakPids, doCallback=False, scrollToSelection=True)
                self.current.peaks = addToCurrentPeaks + currentPeaks
            self.silentCurrentPeaksSelection = False
            self._selectDefaultFirstRow = True
        else:
            self.hitTable.clearSelection()
            self.matchingTable.clearSelection()



    @staticmethod
    def _selectRowsOnTable(table, values=[], rows=[], doCallback=False, scrollToSelection=True):
        model = table.model()
        selectionModel = table.selectionModel()
        selectionModel.clearSelection()
        rows = rows
        for value in values:
            for i in table.items:
                if i.text() == value:
                    row = i.row()
                    rows.append(row)
        rows = list(set(rows))
        if len(rows)>0:
            rows.sort(key=lambda c: int(c))
            rowIndex = model.index(rows[0], 0)
            table.setCurrentIndex(rowIndex)

            for row in rows[1:]:
                rowIndex = model.index(row, 0)
                selectionModel.select(rowIndex, selectionModel.Select | selectionModel.Rows)

            if scrollToSelection and not table._scrollOverride:
                table.scrollToSelectedIndex()

            if doCallback:
                table._selectionTableCallback(None)

    def _colourTableFromPeaks(self, table, peakLists):

        for peakList in peakLists:
            for i in table.items:
                if i.text() == peakList.pid:
                    i.setValue('')
                    colourCode = peakList.symbolColour
                    colour = QtGui.QColor(colourCode)
                    i.setBackground(colour)

    def _displaySpectra(self, spectra):
        '''
        display reference and match on display
        '''
        strips = self._getStrips()
        with notificationEchoBlocking():
            for strip in strips:
                if strip:
                    strip._clear()
                    for sp in spectra:
                        if sp is not None:
                            strip.spectrumDisplay.displaySpectrum(sp)

    def _closeModule(self):
        self._currentPeaksNotifier.unRegister()
        super()._closeModule()


if __name__ == '__main__':
    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea
    app = TestApplication()
    win = QtWidgets.QMainWindow()
    moduleArea = CcpnModuleArea(mainWindow=None, )
    m = HitsAnalysis(mainWindow=None)
    p = '/Users/luca/Desktop/rdf.xlsx'
    sdf = pd.read_excel(p)
    p = '/Users/luca/Desktop/refdf.xlsx'
    refdf = pd.read_excel(p)

    m.hitTable.dataFrame = sdf
    m.matchingTable.dataFrame = refdf

    moduleArea.addModule(m)
    win.setCentralWidget(moduleArea)
    win.resize(1000, 500)
    win.show()
    app.start()
