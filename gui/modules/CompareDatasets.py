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
__dateModified__ = "$dateModified: 2021-12-09 11:29:02 +0000 (Thu, December 09, 2021) $"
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
from ccpn.ui.gui.widgets.Button import Button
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
from ccpn.util.Common import makeIterableList, _getObjectsByPids, _getPidsFromObjects


SampleMergeMode = _haWidgets.Samples
SubstanceMergeMode = _haWidgets.Substances
ALL = 'All'
SELECT = '< Select >'
MergeModes = [SubstanceMergeMode, SampleMergeMode, ALL]

RatioControlColumn = 'RatioControl'
RatioTargetColumn = 'RatioTarget'
QBindColumn = 'QBind'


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
                            setLayout=True, autoResize=True, multiSelect=False,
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

        self._hiddenColumns = []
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
        self._dataFrame = dataFrame
        # self.build(dataFrame)

    def build(self, dataFrame):
        self.clear()
        # self.dfo = self.getDataFromFrame(table=self, df=dataFrame, colDefs=self.columns,
        #                                  hiddenColumns=self._hiddenColumns)
        # self.setTableFromDataFrameObject(dataFrameObject=self.dfo, columnDefs=self.columns)

        # self.setData(dataFrame)

    def action(self, *args):
        pass

    def selection(self, *args):
        selectedDF = self.getSelectedRowAsDataFrame()
        substanceNames = selectedDF[mv._SuName]
        substances = []
        for substanceName in substanceNames:
            # quick hack for testing
            su = self.moduleParent.project.getByPid(f'SU:{substanceName}.')
            if su:
                substances.append(su)
        self.current.substances = substances


    def actionCheckBox(self):
        pass

class CompareScreeningDataset(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2
    settingsPosition = 'left'
    className = 'CompareScreeningDataset'

    def __init__(self, mainWindow, name='Compare Screening Dataset (Demo)', **kwds):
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
        self._controlDataFrame = pd.DataFrame()
        self._targetDataFrame = pd.DataFrame()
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
        self._table.dataFrame = dataFrame

    def updateAll(self):
        """
        Update the table on the module
        :return:
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis import SimpleRatio, QBind, RelativeChange

        table = self._table
        controlDataFrame = self._controlDataFrame
        targetDataFrame = self._targetDataFrame
        headerSuffixes = ['_'+mv.Control, '_'+mv.Target]
        self.mergeOnHeaderNames = [mv.Reference_SubstanceName]

        # filter dataFrame to keep only the columns of interest
        # Peak Position
        # Control and Target Heights (will have 4)
        # Binding score
        controlDataFrame = controlDataFrame[[mv.Reference_SubstanceName,

                                             mv.Reference_SubstancePid,
                                             mv.Control_PeakPosition,
                                             mv.Control_PeakHeight,
                                             mv.Target_PeakHeight,
                                             mv.SpectrumHit_PeakScore
                                             ]]
        targetDataFrame = targetDataFrame[[ mv.Reference_SubstanceName,

                                            mv.Reference_SubstancePid,
                                            mv.Target_PeakPosition,
                                            mv.Control_PeakHeight,
                                            mv.Target_PeakHeight,
                                            mv.SpectrumHit_PeakScore
                                            ]]
        dfs = [controlDataFrame, targetDataFrame]
        mergedFrame = hLib._mergeDataFrames(dfs, mergeOnHeaderNames=self.mergeOnHeaderNames, headerSuffixes=headerSuffixes, )
        mergedFrame[mv.Comment] = ['']*len(mergedFrame)
        # drop duplicated rows.
        mergedFrame = mergedFrame.drop(columns = [mv.Reference_SubstancePid+'_'+mv.Control])
        # mergedFrame = mergedFrame.drop(columns=[mv.Sample_Name + '_' + mv.Control])
        # Apply function

        if self.tableEngineRadioButtons.getSelectedText() == 'AbsRelativeDifference_Ratio':
            func =  self.calculateQBindAbsoluteRelativeDifference

        else:
            func = self.calculateQBindRatio
        mergedFrame = hLib._applyFuncToDf(mergedFrame, func, QBindColumn,
                                          headers=[mv.Control_PeakHeight+'_' + mv.Control,
                                                   mv.Target_PeakHeight + '_' + mv.Control,
                                                   mv.Control_PeakHeight + '_' + mv.Target,
                                                   mv.Target_PeakHeight + '_' + mv.Target])
        func2 = self.calculateRelativeChange
        mergedFrame = hLib._applyFuncToDf(mergedFrame, self.calculateRelativeChange, RatioControlColumn,
                                          headers=[
                                              mv.Control_PeakHeight + '_' + mv.Control,
                                              mv.Target_PeakHeight + '_' + mv.Control

                                              ])

        mergedFrame = hLib._applyFuncToDf(mergedFrame, self.calculateRelativeChange, RatioTargetColumn,
                                          headers=[
                                              mv.Control_PeakHeight + '_' + mv.Target,
                                              mv.Target_PeakHeight + '_' + mv.Target

                                                   ])
        # create the table
        table = self._table
        table.columns = ColumnClass([
            # ('#', lambda row: _getValueByHeader(row, mv.Serial),  '', None, None),

            (mv._SuName, lambda row:  _getValueByHeader(row, mv.Reference_SubstanceName), '', None, None),
            (mv._SaName, lambda row: self._getSampleName(row, mv.Reference_SubstanceName), '', None, None),
            ('Position', lambda row: _getValueByHeader(row, mv.Target_PeakPosition+'_'+mv.Target), '', None, '%0.3f'),

            (QBindColumn, lambda row: _getValueByHeader(row, QBindColumn), '', None, '%0.3f'),
            # (mv.Comment, lambda row: _getValueByHeader(row, mv.Comment), None, lambda row, value: _setValueByHeader(row, mv.Comment, value), None),
            (RatioControlColumn, lambda row: _getValueByHeader(row, RatioControlColumn), '', None, '%0.3f'),
            (RatioTargetColumn, lambda row: _getValueByHeader(row, RatioTargetColumn), '', None, '%0.3f'),
            ('Ct0_height', lambda row: _getValueByHeader(row, mv.Control_PeakHeight+'_'+ mv.Control), '', None, '%0.3f'),
            ('Ctx_height', lambda row: _getValueByHeader(row, mv.Target_PeakHeight + '_' + mv.Control), '', None,
             '%0.3f'),
            ('Tt0_height', lambda row: _getValueByHeader(row, mv.Control_PeakHeight + '_' + mv.Target), '', None, '%0.3f'),
            ('TtX_height', lambda row: _getValueByHeader(row, mv.Target_PeakHeight + '_' + mv.Target), '', None, '%0.3f'),
            ])

        table.dfo = table.getDataFromFrame(table=self, df=mergedFrame, colDefs=table.columns,
                                         hiddenColumns=table._hiddenColumns)
        table.setTableFromDataFrameObject(dataFrameObject=table.dfo, columnDefs=table.columns)
        table.dataFrame = mergedFrame
        self.data = mergedFrame
        # self._table.setData(mergedFrame)

    def _getSampleName(self, row, subName):
        """Quick way to ge
        """
        suName = row[subName]
        saName = ''
        su = self.project.getSubstance(f'{suName}.')
        if su:
            try:
                sa = su.sampleComponents[0].sample
                saName = sa.name
            except:
                print('Sample not found for substance: ',suName)
        return saName

    def calculateQBindRatio(self, controlValueT0,controlValueTx, targetValueT0, targetValueTx,):
        """
        Quick test for calculating the QBinds. Defined as in PeakAnalysis QRatio.
        :return:
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis import SimpleRatio, QBind
        qbind = QBind.calculate(controlValueT0, controlValueTx, targetValueT0, targetValueTx,)
        return qbind

    def calculateRelativeChange(self, t0, tx):
        """
        Quick test for calculating the QBinds as relative change
        :return:
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis import SimpleRatio, QBind, RelativeChange

        qbind = RelativeChange.calculate(tx, t0)
        return qbind

    def calculateQBindAbsoluteRelativeDifference(self, controlValueT0,controlValueTx, targetValueT0, targetValueTx,):
        """
        Quick test for calculating the QBinds as relative change
        :return:
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis import SimpleRatio, QBind, AbsoluteRelativeDifference
        control = AbsoluteRelativeDifference.calculate(controlValueTx,controlValueT0)
        target = AbsoluteRelativeDifference.calculate(targetValueTx,targetValueT0)
        qbind = AbsoluteRelativeDifference.calculate(target, control)
        return qbind

    def calculateQBindRelativeDifference(self, controlValueT0,controlValueTx, targetValueT0, targetValueTx,):
        """
        Quick test for calculating the QBinds as relative change
        :return:
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis import SimpleRatio, QBind, AbsoluteRelativeDifference
        control = AbsoluteRelativeDifference.calculate(controlValueTx,controlValueT0)
        target = AbsoluteRelativeDifference.calculate(targetValueTx,targetValueT0)
        qbind = SimpleRatio.calculate(target, control)
        return qbind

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




    def _createSettingsWidgets(self):
        self.settingsWidget.setContentsMargins(5, 5, 5, 5)
        # add Datasets to compare (list Widget)
        row = 0

        self.controlDataSetLabel = Label(self.settingsWidget, text='Control DataSet:', vAlign='l', grid=(row, 0))
        self.controlDataSetPulldown = PulldownList(parent=self.settingsWidget,
                                                  callback=partial(self._setDataFromPulldown, mv.Control),
                                                  grid=(row, 1))
        row+=1
        self.targetDataSetLabel = Label(self.settingsWidget, text='Target DataSet:', vAlign='l', grid=(row, 0))
        self.targetDataSetPulldown = PulldownList(parent=self.settingsWidget,
                                           callback=partial(self._setDataFromPulldown, mv.Target),
                                           grid=(row, 1))
        # self.dsLabel = Label(self.settingsWidget, 'Select Screening DataSet:', grid=(row, 0))
        # self.datasetsWidgets = DatasetSelectionWidget(self.settingsWidget,
        #                               mainWindow=self.mainWindow,
        #                               callback=self._setDataFrames,
        #                               grid=(row, 1))
        # self.datasetsWidgets.label.hide()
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

        row += 1
        self.engineLabel = Label(self.settingsWidget, 'Binding Score:', grid=(row, 0))
        self.tableEngineRadioButtons = RadioButtons(parent=self.settingsWidget,
                                                  texts=['QBind_Ratio',
                                                         'AbsRelativeDifference_Ratio',
                                                         ],
                                                    direction='v',
                                                  selectedInd=0,
                                                  callback=None,
                                                  objectName='compareMode',
                                                  grid=(row, 1))
        # self.tableModeRadioButtons.setEnabled(False)
        row += 1
        self.refreshLabel = Label(self.settingsWidget, 'Refresh Scores:', grid=(row, 0))
        self.updateButton = Button(parent=self.settingsWidget,
                                   text='',
                                   icon=Icon('icons/update'),
                                   callback=self.updateAll,
                                   hAlign='r',
                                   grid=(row, 1))

        self.updateButton.setFixedHeight(25)
        self.updateButton.setFixedWidth(25)
        self.settingsWidget.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self._updateDataSetPulldown(self.controlDataSetPulldown, groupType=mv.Control)
        self._updateDataSetPulldown(self.targetDataSetPulldown, groupType=mv.Target)

    def _updateDataSetPulldown(self, pulldown, groupType, datasets=None, selectObj=None, doCallback=True):


        if not datasets:
            datasets = hLib._getScreeningDatatables(self.project)
        if not selectObj:
            selectObj = pulldown.getSelected()

        texts =  [x.name for x in datasets]
        objects = datasets
        pulldown.setData(texts= texts,
                                      headerText=SELECT,
                                      headerEnabled=False,
                                      objects=objects )
        if not doCallback:
            with pulldown.blockWidgetSignals(recursive=False, additionalWidgets=[pulldown,]):
                pulldown.select(selectObj)
        else:
            pulldown.select(selectObj,)

    def _setDataFromPulldown(self, groupType, *args):

        if groupType == mv.Control:
            dataset = self.controlDataSetPulldown.getObject()

            if dataset:
                dataFrame = hLib.getDataFrameFromScreeningDataTable(dataset)
                dataFrame = hLib._removePlaceHolders(dataFrame)
                self._controlDataFrame = dataFrame

        if groupType == mv.Target:
            dataset = self.targetDataSetPulldown.getObject()
            if dataset:
                dataFrame = hLib.getDataFrameFromScreeningDataTable(dataset)
                dataFrame = hLib._removePlaceHolders(dataFrame)
                self._targetDataFrame = dataFrame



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


