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
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.CompoundView import CompoundView
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.LinearRegionsPlot import LinearRegionsPlot
from ccpn.ui.gui.widgets.Column import ColumnClass, Column

from ccpn.ui.gui.widgets.ListWidget import ListWidget
from ccpn.ui.gui.modules.PeakTable import PeakListTableWidget
from ccpn.ui.gui.modules.PeakTable import PeakListTableWidget as pltw
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Spacer import Spacer
from functools import partial
from ccpn.core.SpectrumHit import SpectrumHitPeakList
from ccpn.core.lib.Notifiers import Notifier
from ccpn.ui.gui.widgets.GuiTable import GuiTable
from ccpn.AnalysisScreen.pipes.HitsOutput import hitsToDataFrame, DeltaPositions, ReferencePeakPositions,\
    ExperimentTypeName,SpectrumHitFigureOfMerit, ReferenceLevel, ReferencePid, SpectrumHitPid
# from ccpn.ui.gui.widgets.tableTest import DataFrameWidget
from ccpn.util.Common import makeIterableList
from ccpn.ui.gui.widgets.Splitter import Splitter
from ccpn.ui.gui.widgets.PulldownListsForObjects import DataSetPulldown
import pandas as pd
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchesObjects import Matches1Dname, PeakMatches1D, ReferenceMatches1D, ReferenceName, SpectrumHitName\
    , ReferencePeakListName, SpectrumHitPid, ReferencePid, ReferencePeakListPid, SampleName, ExperimentTypeName, ReferencePeakPid, MatchedPeakPid


'''
moduleName = 'Hit Analysis:1' # The displayed  module name you want to get information from.
hitsModule = mainWindow.moduleArea.modules[moduleName]
hitsTable = hitsModule.hitTable
hits = hitsToDataFrame(project, project.spectrumHits, roiLeft=[6,10], roiRight=[0,6], roundPositionDecimals=3)

hitsModule._setSpectrumHitTable(hits)
'''

Qt = QtCore.Qt
Qkeys = QtGui.QKeySequence

ListWidgetHeaderColor = QtGui.QColor('Red')


class HitsAnalysis(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2
    settingsPosition = 'left'
    className = 'ScreeningHits'

    def __init__(self, mainWindow, name='Hit Analysis', **kwds):
        super(HitsAnalysis, self)
        CcpnModule.__init__(self, mainWindow=mainWindow, name=name)

        self._spectrumHits = []
        self._reference = None  #selected ref spectrum on hit table
        self.application = None
        self.project = None
        self.current = None
        self.preferences = None

        if mainWindow is not None:
            self.mainWindow = mainWindow
            self.project = self.mainWindow.project
            self.application = self.mainWindow.application
            self.moduleArea = self.mainWindow.moduleArea
            self.preferences = self.application.preferences
            self.current = self.application.current
            self._spectrumHits = self.project.spectrumHits

        ######## ======== Icons ====== ########

        self.nextIcon = Icon('icons/sort-down')
        self.previousIcon = Icon('icons/sort-up')
        self.minusIcon = Icon('icons/minus')
        self.plusIcon = Icon('icons/plus')
        self.rejectIcon = Icon('icons/reject')
        self.acceptIcon = Icon('icons/dialog-apply')
        self._showHitRegion = True
        self._markHitPositions = False
        self._createWidgets()
        self._createSettingsWidgets()


    def _createWidgets(self):

        self._addMainWidgets()

        if self.project:
            if len(self.project.dataSets)>0:
                ds = self.project.dataSets
                self._datasetsListPulldown.selectFirstItem()


    def _addMainWidgets(self):
        self._datasetsListPulldown = DataSetPulldown(parent=self.mainWidget,
                                                  grid=(0, 0),
                                                  # gridSpan=(0, 1),
                                                mainWindow=self.mainWindow, default=None,
                                                minimumWidths=(0, 100),
                                                showSelectName=True,
                                                sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                                callback=self._setSpectrumHitTableFromDSPulldown,
                                                )

        self._datasetsListPulldown.setMaximumHeight(50)
        self.hitTableLabel = Label(self.mainWidget, text='Total Scores', vAlign='t', grid=(1, 0))
        self.hitTable = GuiTable(self.mainWidget, mainWindow=self.mainWindow,
                                 selectionCallback=self._hitTableCallback,
                                 actionCallback=self._openSpectrumHitOnNewDiplay,
                                 grid=(2, 0)) #, vAlign='t',hPolicy='expanding', vPolicy='expanding')

        self.hitTable.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)
        self.mainWidget.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.hitTable.setMinimumHeight(100)
        self.matchingTableLabel = Label(self.mainWidget, text='Single Scores', vAlign='t', grid=(3, 0))
        self.matchingTable = GuiTable(self.mainWidget, mainWindow=self.mainWindow,
                                 selectionCallback=self.singleMatchTableSelectionCallback,
                                 actionCallback=self.singleMatchTableActionCallback,
                                 grid=(4, 0),)# vAlign='t', vPolicy='expanding', hPolicy='expanding')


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

        spectrumHit = self._getSelectedObject(self.hitTable, row, SpectrumHitPid)
        spectrum = self._getSelectedObject(self.hitTable, row, ReferencePid)
        if spectrum and spectrumHit:
            _openItemObject(self.mainWindow, [spectrumHit.spectrum, spectrum])

    def singleMatchTableSelectionCallback(self, data):
        '''
        set current peaks
        '''
        row = data.get('row')
        referencePeak = self._getSelectedObject(self.matchingTable, row, ReferencePeakPid)
        matchedPeak = self._getSelectedObject(self.matchingTable, row, MatchedPeakPid)

        self.current.peaks = [referencePeak, matchedPeak]
        if self.current.strip and not self.current.strip.isDeleted:
            self._navigateToPeakPosition(self.current.strip, referencePeak)


    def singleMatchTableActionCallback(self, data):
        row = data.get('row')
        referencePeak = self._getSelectedObject(self.matchingTable, row, ReferencePeakPid)
        matchedPeak = self._getSelectedObject(self.matchingTable, row, MatchedPeakPid)
        print('not implemented yet')


    def _actionTargetPeakCallback(self, *data):
        peaks = self.targetPeakTable.getSelectedObjects()
        if len(peaks)>0:
            if self.current.strip:
                self._navigateToPeakPosition(self.current.strip, peaks[0])

    def _actionReferencePeakCallback(self, *data):
        peaks = self.referencePeakTable.getSelectedObjects()
        if len(peaks)>0:
            if self.current.strip:
                self._navigateToPeakPosition(self.current.strip, peaks[0])

    def _navigateToPeakPosition(self, strip, peak):
        from ccpn.ui.gui.lib.Strip import navigateToPositionInStrip, _getCurrentZoomRatio

        if strip is not None:
            if peak is not None:
                widths = _getCurrentZoomRatio(strip.viewRange())
                navigateToPositionInStrip(strip=strip, positions=peak.position, widths=widths)


    def _setSubstanceDetailsWidgets(self):

        self.substanceDetailsLabel = Label(self.substanceDetailsFrame, text='Reference',
                                           grid=(0, 0))
        self.compoundView = CompoundView(self.substanceDetailsFrame, preferences=self.preferences, smiles=[],  #hAlign='t',vAlign='t',
                                         grid=(1, 0))
        self.compoundView.setMinimumHeight(100)
        self.listWidgetsHitDetails = ListWidget(self.substanceDetailsFrame, contextMenu=False,  #hAlign='t',vAlign='t',
                                                grid=(2, 0))



    def _setSpectrumHitTable(self, df=None):
        "Sets the SpectrumHitTable."
        if df is None:
            self.hitTable.clear()
        # try:
        if df is not None:
            strDf = df.astype(str)
            self.hitTable.setData(strDf)
            if len(df)>0:
                self.hitTable.selectIndex(0)
        # except Exception as err:
        #     print('Hit Dataframe Error: ', err)
        else:
            self.hitTable.clear()

    def _setReferenceMatchesTable(self, df=None):
        "Sets the SpectrumHitTable."
        if df is None:
            self.matchingTable.clear()
        try:
            if df is not None:
                strDf = df.astype(str)
                self.matchingTable.setData(strDf)
                if len(df)>0:
                    self.matchingTable.selectIndex(0)
        except Exception as err:
            print('Hit Matches Error: ', err)
            self.matchingTable.clear()

    def _getSummaryTableDataFrameFromDataSet(self, dataset=None):
        if dataset is None:
            dataset = self._datasetsListPulldown.getSelectedObject()
        if dataset:
            # get the first data
            if len(dataset.data)>0:
                datum = dataset.data[0]
                df = datum.parameters.get(Matches1Dname)

                # will need to make sure this will be a SpectrumHit data (do like Ensamble)
                if isinstance(df, pd.DataFrame):
                    return df

    def _getReferencePeakMatchesDF(self, referencePid, dataset=None):
        if dataset is None:
            dataset = self._datasetsListPulldown.getSelectedObject()
        if dataset:
            # get the first data
            if len(dataset.data)>0:
                datum = dataset.data[0]
                df = datum.parameters.get(referencePid)
                # will need to make sure this will be a SpectrumHit data (do like Ensamble)
                if isinstance(df, pd.DataFrame):
                    return df

    def _setSpectrumHitTableFromDSPulldown(self, *args):
        df = self._getSummaryTableDataFrameFromDataSet()
        self.matchingTable.clear()
        self.hitTable.clear()
        self._setSpectrumHitTable(df)

    def _createSettingsWidgets(self):
        self.settingsWidget.setContentsMargins(20, 20, 20, 20)

    def _toggleMarks(self):
        if self.sender() is not None:
            if self.sender().isChecked():
                self._markHitPositions = True
            else:
                self._markHitPositions = False


    def _hitTableCallback(self, data):
        """
        selection callback
        """

        row =  data.get('row')
        spectrumHit = self._getSelectedObject(self.hitTable, row, SpectrumHitPid)
        spectrum = self._getSelectedObject(self.hitTable, row, ReferencePid)
        df = self._getSummaryTableDataFrameFromDataSet()
        referencePid = self._getSelectedValueForHeader(self.hitTable, row, ReferencePid)

        self._populateSingleMatchesTable(referencePid)
        self._displaySpectra([spectrumHit, spectrum])


    def _populateSingleMatchesTable(self, referencePid):
        '''
        get table from dataset.data parameters for the relative pid
        '''
        matchesDf = self._getReferencePeakMatchesDF(referencePid)
        self._setReferenceMatchesTable(matchesDf)

    def _displaySpectra(self, spectra):
        '''
        display reference and match on display
        '''
        strip = self.current.strip
        if strip and not strip.isDeleted:
            strip._clear()
            for sp in spectra:
                if sp is not None:
                    strip.spectrumDisplay.displaySpectrum(sp)


# if __name__ == '__main__':
#     from ccpn.ui.gui.widgets.Application import TestApplication
#     from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea
#
#
#     app = TestApplication()
#
#     win = QtWidgets.QMainWindow()
#
#     moduleArea = CcpnModuleArea(mainWindow=None, )
#     module = HitsAnalysis(mainWindow=None)
#     moduleArea.addModule(module)
#
#     win.setCentralWidget(moduleArea)
#     win.resize(1000, 500)
#     win.setWindowTitle('Testing %s' % module.moduleName)
#     win.show()
#
#     app.start()
