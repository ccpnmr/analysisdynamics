#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2021-06-04 15:23:19 +0100 (Fri, June 04, 2021) $"
__version__ = "$Revision: 3.0.4 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2020-09-07 10:28:42 +0000 (Mon, September 07, 2020) $"
#=========================================================================================
# Start of code
#=========================================================================================


######## gui/ui imports
from PyQt5 import QtCore, QtGui, QtWidgets
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.GuiTable import GuiTable, _getValueByHeader
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.Splitter import Splitter
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.ui.gui.widgets.FileDialog import ExcelFileDialog
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.SettingsWidgets import SpectrumDisplaySelectionWidget, DatasetSelectionWidget
from ccpn.ui.gui.widgets.GuiTable import GuiTable, _getValueByHeader, _selectRowsOnTable, _colourTableByValue, _setValueByHeader
from ccpn.ui.gui.widgets.Column import ColumnClass

######## core imports
import random
import pandas as pd
from math import isnan
from functools import partial
from ccpn.util.Logging import getLogger
from ccpn.util.Common import makeIterableList
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingVariables as mv
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.ConfidenceScoreDataBuilder import ScreenMatchFeatures as smf
from ccpn.core.lib.Notifiers import Notifier
from collections import OrderedDict as od
from collections import defaultdict
import numpy as np
from ccpn.util.Path import aPath
import ccpn.AnalysisScreen.gui.widgets.HitAnalyisWidgets as _haWidgets
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.HitAnalysisLib as hLib


SampleMergeMode = _haWidgets.Samples
SubstanceMergeMode = _haWidgets.Substances
ALL = 'All'
MergeModes = [SubstanceMergeMode, SampleMergeMode, ALL]

class _ComparingTable(GuiTable):
    """
    Table containing Samples information. Scores and values are calculated on the fly from the main dataframe
    stored in datasets.
    """
    className = '_ComparingTable'
    OBJECT = 'object'
    TABLE = 'table'

    def __init__(self, parent, mainWindow, moduleParent, dataFrame, **kwds):
        self.mainWindow = mainWindow
        self.dataFrameObject = None

        super().__init__(parent=parent, mainWindow=self.mainWindow, dataFrameObject=None,  # class collating table and objects and headings,
                            setLayout=True, autoResize=True, multiSelect=True,
                            enableMouseMoveEvent=False,
                            selectionCallback=self.selection,
                            actionCallback=self.selection, checkBoxCallback=self.actionCheckBox,  grid=(0, 0))
        self.columns = ColumnClass([
            ('#', lambda row: _getValueByHeader(row, mv.Serial),  '', None, None),

            (mv._SuName, lambda row: _getValueByHeader(row, mv.Reference_SubstanceName), '', None, None),
            (mv._SaName, lambda row: _getValueByHeader(row, mv.Sample_Name), '', None, None),
            (mv._TaName, lambda row: _getValueByHeader(row, mv.SpectrumHit_Name), '', None, None),

            (mv._SaBS, lambda row: _getValueByHeader(row, mv.SpectrumHit_Score), '', None, '%0.4f'),
            (mv._SaDS, lambda row: _getValueByHeader(row, mv.SpectrumHit_DisplacementScore), '', None, '%0.4f'),

            (mv.Comment, lambda row: _getValueByHeader(row, mv.Comment), None, lambda row, value: _setValueByHeader(row, mv.Comment, value), None)
            ])
        self.moduleParent = moduleParent

        self._hiddenColumns = [mv.Control_Pid, mv.Target_Pid, mv.Displacer_Pid]
        self._dataFrame = dataFrame
        self.setSizePolicy(QtWidgets.QSizePolicy.MinimumExpanding, QtWidgets.QSizePolicy.Expanding)
        self.setSizeAdjustPolicy(QtWidgets.QAbstractScrollArea.AdjustIgnored)
        self.setMinimumHeight(100)
        self._selectOverride = True # otherwise very odd behaviour
        self.current = self.moduleParent.current


    @property
    def dataFrame(self):
        return self._dataFrame

    @dataFrame.setter
    def dataFrame(self, dataFrame):
        self.build(dataFrame)

    def build(self, dataFrame):
        self.clear()
        # self.dfo = self.getDataFromFrame(table=self, df=dataFrame, colDefs=self.columns,
        #                                  hiddenColumns=self._hiddenColumns)
        # self.setTableFromDataFrameObject(dataFrameObject=self.dfo, columnDefs=self.columns)

        self.setData(dataFrame)

    def action(self, *args):
        pass

    def selection(self, *args):
        pass

    def actionCheckBox(self):
        pass

class CompareScreeningDataset(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2
    settingsPosition = 'left'
    className = 'CompareScreeningDataset'

    def __init__(self, mainWindow, name='Compare Screening Dataset (beta)', **kwds):
        super(CompareScreeningDataset, self)
        CcpnModule.__init__(self, mainWindow=mainWindow, name=name)
        self.project = None
        self.mainWindow = None
        self.application = None
        self.current = None
        self.mergeOnHeaderNames = []

        if mainWindow:
            self.mainWindow = mainWindow
            self.project = self.mainWindow.project
            self.application = self.mainWindow.application
            self.moduleArea = self.mainWindow.moduleArea
            self.preferences = self.application.preferences
            self.current = self.application.current

        self._data = pd.DataFrame()
        self._dataFrames = []
        self._createMainWidgets()
        self._createSettingsWidgets()
        self._file = None

    @property
    def data(self):
        return self._data

    @data.setter
    def data(self, dataFrame):
        '''
        set data and refresh table
        '''
        self._data = dataFrame
        self.updateAll()

    def updateAll(self):
        """
        Update the table on the module
        :return:
        """

        table = self._table
        dfs = self._dataFrames
        headerSuffixes = []
        self.mergeOnHeaderNames = [mv.Reference_SubstanceName, mv.SpectrumHit_Name]
        mergedFrame = hLib._mergeDataFrames(dfs, mergeOnHeaderNames=self.mergeOnHeaderNames, headerSuffixes=headerSuffixes, )
        table.dataFrame = mergedFrame
        self.data = mergedFrame

    def testRatio(self, v1, v2, inverse=True):
        if inverse:
            return v2/v1
        return v1/v2


    def _applyFunction(self):
        #  func to apply: mean/min/max/sum/
        #   # if columns count == 2: ratios and other as hitanalysis
        df = self.data
        columnNames = [cc for cc in df.columns if cc not in self.mergeOnHeaderNames]
        columns = columnNames[:2]
        newDF = hLib._applyFuncToDf(df, self.testCalculate, 'Result_Score', headers=columns)
        self.data = newDF

    def _createMainWidgets(self):
        self.mainWidget.setContentsMargins(5, 5, 5, 5)

        row = 0

        #table
        row += 1
        self._table = _ComparingTable(self.mainWidget,
                                      mainWindow=self.mainWindow,
                                      moduleParent=self,
                                      dataFrame = self.data,
                                      actionCallback=None,
                                      selectionCallback=None,
                                      enableExport=True,
                                      enableDelete=False,
                                      enableSearch=True,
                                      grid=(row, 0))

        # self.updateButton = Button(parent=self.topLeftSubFrame,
        #                            text='',
        #                            icon=Icon('icons/update'),
        #                            callback=self.updateAll,
        #                            hAlign='r',
        #                            grid=(0, 4))
        # self.updateButton.setFixedHeight(25)
        # self.updateButton.setFixedWidth(25)


    def _createSettingsWidgets(self):
        self.settingsWidget.setContentsMargins(5, 5, 5, 5)
        # add Datasets to compare (list Widget)
        row = 0
        self.dsLabel = Label(self.settingsWidget, 'Select Screening DataSet:', grid=(row, 0))
        self.datasetsWidgets = DatasetSelectionWidget(self.settingsWidget,
                                      mainWindow=self.mainWindow,
                                      callback=self._setDataFrames,
                                      grid=(row, 1))
        self.datasetsWidgets.label.hide()
        # add features to compare (check Boxes)

        row += 1
        self.compareLabel = Label(self.settingsWidget, 'Compare Scores:', grid=(row, 0))
        self.tableModeRadioButtons = RadioButtons(parent=self.settingsWidget,
                                                  texts=['BindingScore',
                                                         'DisplacementScore'
                                                         ],
                                                  selectedInd=0,
                                                  callback=None,
                                                  objectName='compareMode',
                                                  grid=(row, 1))
        self.tableModeRadioButtons.setEnabled(False)


        self.settingsWidget.getLayout().setAlignment(QtCore.Qt.AlignTop)

    def _getDataFramesFromDatasets(self, dataSets=None):
        """
        get the raw data from datasets
        :param dataSets:
        :return:
        """
        dfs = []
        datasets = dataSets or  self.datasetsWidgets._getObjects()
        datasets = [d for d in datasets if d is not None]
        for dataset in datasets:
            df = hLib.getDataFrameFromMatchingDataset(dataset)
            if df is not None:
                df.columns.name = dataset.name
                dfs.append(df)
        return dfs

    def _setDataFrames(self):
        _dataFrames = self._getDataFramesFromDatasets()
        dfs = [] # minimal set of columns for dataFrames
        for i, dataFrame in enumerate(_dataFrames):
            dataFrame = hLib._removePlaceHolders(dataFrame)
            dataFrame = dataFrame[[mv.Reference_SubstanceName,
                                   mv.SpectrumHit_Name,
                                   mv.SpectrumHit_PeakScore]]
            dfs.append(dataFrame)

        self._dataFrames = dfs
        # self._updateDataTable()

    @property
    def mergeMode(self):
        return self._mergeMode

    @mergeMode.setter
    def mergeMode(self, value):
        if value not in MergeModes:
            raise ValueError(f'Merge mode not allowed. Use one of {MergeModes}')
        self._mergeMode = value
        # update graphics
        self._displayTableByMode(value)
    
    def _mergeModeChanged(self, *args):
        mergeMode = self.tableModeRadioButtons.getSelectedText()
        self.mergeMode = mergeMode

    def _displayTableByMode(self, mergeMode):
        if mergeMode not in MergeModes:
            raise ValueError(f'Merge mode not allowed. Use one of {MergeModes}')
        MessageDialog.showNotImplementedMessage()



    def _closeModule(self):
        self._table._close()
        super()._closeModule()


if __name__ == '__main__':

    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea


    app = TestApplication()
    win = QtWidgets.QMainWindow()
    moduleArea = CcpnModuleArea(mainWindow=None, )
    m = CompareScreeningDataset(mainWindow=None)
    data = hLib._getMockPeakMatches1D(maxSubstances=20, maxPeaksPerSU=1)
    data2 = hLib._getMockPeakMatches1D(maxSubstances=20, maxPeaksPerSU=1)
    m._dataFrames = [data, data2]
    # suData1 = hLib._getSubstancesMockData(20, 1)
    # suData2 = hLib._getSubstancesMockData(23, 1)
    # suData3 = hLib._getSubstancesMockData(23, 1)
    # suData4 = hLib._getSubstancesMockData(23, 1)

    # m._dataFrames = [suData1, suData2,suData3,suData4,]
    # m.updateAll()

    moduleArea.addModule(m)
    win.setCentralWidget(moduleArea)
    win.resize(1300, 300)
    win.show()
    app.start()

    ## opening from console
    from ccpn.AnalysisScreen.gui.modules.CompareDatasets import CompareScreeningDataset
    m = CompareScreeningDataset(mainWindow)
    mainWindow.moduleArea.addModule(m)
    # cd = mainWindow.moduleArea.modules['Compare Screening Dataset (beta):1']


