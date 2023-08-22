#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2023"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2023-08-22 10:51:24 +0100 (Tue, August 22, 2023) $"
__version__ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2020-09-07 10:28:42 +0000 (Mon, September 07, 2020) $"
#=========================================================================================
# Start of code
#=========================================================================================


######## gui/ui imports
from PyQt5 import QtCore, QtWidgets
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.Column import Column
from ccpn.ui.gui.widgets.table.CustomPandasTable import CustomDataFrameTable
import numpy as np

######## core imports
import pandas as pd
from functools import partial
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingVariables as mv
import ccpn.AnalysisScreen.gui.widgets.HitAnalyisWidgets as _haWidgets
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.HitAnalysisLib as hLib


SampleMergeMode = _haWidgets.Samples
SubstanceMergeMode = _haWidgets.Substances
ALL = 'All'
SELECT = '< Select >'
MergeModes = [SubstanceMergeMode, SampleMergeMode, ALL]

RatioControlColumn = 'RatioControl'
RatioTargetColumn = 'RatioTarget'
QBindColumn = 'QBind'



class CompareScreens(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2
    settingsPosition = 'left'
    className = 'CompareScreens'
    _internalColumns=[] #Why this

    def __init__(self, mainWindow, name='Compare Screens (Alpha)', **kwds):
        super(CompareScreens, self)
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
        self.setDataFrame = dataFrame

    def updateAll(self):
        """
        Update the table on the module
        :return:
        """

        table = self._table
        controlDataFrame = self._controlDataFrame
        targetDataFrame = self._targetDataFrame
        # ## remove scores for Matches if flagged EXCLUDED
        # controlDataFrame[mv.SpectrumHit_PeakScore] = np.where(controlDataFrame[mv.Reference_Flag_Label] == mv.EXCLUDED,
        #                                                    np.nan,  ## set to nan if condition
        #                                                    controlDataFrame[mv.SpectrumHit_PeakScore])  ## else keep current
        # targetDataFrame[mv.SpectrumHit_PeakScore] = np.where(targetDataFrame[mv.Reference_Flag_Label] == mv.EXCLUDED,
        #                                                    np.nan,  ## set to nan if condition
        #                                                    targetDataFrame[mv.SpectrumHit_PeakScore])  ## else keep current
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
        columns = [
            Column(headerText=mv._SuName, getValue=mv.Reference_SubstanceName, rawDataHeading=mv.Reference_SubstanceName),
            Column(headerText='Position', getValue=mv.Target_PeakPosition + '_' + mv.Target, rawDataHeading=mv.Target_PeakPosition + '_' + mv.Target, format='%0.3f'),
            Column(headerText=QBindColumn, getValue=QBindColumn, rawDataHeading=QBindColumn, format='%0.3f'),
            Column(headerText=RatioControlColumn, getValue=RatioControlColumn, rawDataHeading=RatioControlColumn, format='%0.3f'),
            Column(headerText=RatioTargetColumn, getValue=RatioTargetColumn, rawDataHeading=RatioTargetColumn, format='%0.3f'),
            Column(headerText='Ct0_height', getValue=mv.Control_PeakHeight + '_' + mv.Control,
                        rawDataHeading=mv.Control_PeakHeight + '_' + mv.Control,
                        format='%0.3f'),
            Column(headerText='Ctx_height', getValue=mv.Target_PeakHeight + '_' + mv.Control,
                        rawDataHeading=mv.Target_PeakHeight + '_' + mv.Control,
                        format='%0.3f'),
            Column(headerText='Tt0_height', getValue=mv.Control_PeakHeight + '_' + mv.Target,
                        rawDataHeading=mv.Control_PeakHeight + '_' + mv.Target,
                        format='%0.3f'),
            Column(headerText='TtX_height', getValue=mv.Target_PeakHeight + '_' + mv.Target,
                        rawDataHeading=mv.Target_PeakHeight + '_' + mv.Target,
                        format='%0.3f'),
            ]

        table._columnDefs.setColumns(columns)
        table.setDataFrame(mergedFrame)
        self.data = mergedFrame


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
        from ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis import QBind
        qbind = QBind.calculate(controlValueT0, controlValueTx, targetValueT0, targetValueTx,)
        return qbind

    def calculateRelativeChange(self, t0, tx):
        """
        Quick test for calculating the QBinds as relative change
        :return:
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis import RelativeChange

        qbind = RelativeChange.calculate(tx, t0)
        return qbind

    def calculateQBindAbsoluteRelativeDifference(self, controlValueT0,controlValueTx, targetValueT0, targetValueTx,):
        """
        Quick test for calculating the QBinds as relative change
        :return:
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis import AbsoluteRelativeDifference
        control = AbsoluteRelativeDifference.calculate(controlValueTx,controlValueT0)
        target = AbsoluteRelativeDifference.calculate(targetValueTx,targetValueT0)
        qbind = AbsoluteRelativeDifference.calculate(target, control)
        return qbind

    def calculateQBindRelativeDifference(self, controlValueT0,controlValueTx, targetValueT0, targetValueTx,):
        """
        Quick test for calculating the QBinds as relative change
        :return:
        """
        from ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis import SimpleRatio, AbsoluteRelativeDifference
        control = AbsoluteRelativeDifference.calculate(controlValueTx,controlValueT0)
        target = AbsoluteRelativeDifference.calculate(targetValueTx,targetValueT0)
        qbind = SimpleRatio.calculate(target, control)
        return qbind

    def _createMainWidgets(self):
        self.mainWidget.setContentsMargins(5, 5, 5, 5)

        row = 0
        #table
        row += 1
        self._table = CustomDataFrameTable(self.mainWidget,
                                      dataFrame = self.data,
                                      enableExport=True,
                                      enableDelete=False,
                                      enableSearch=True,
                                      selectionCallback=self._selectionOnTable,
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

    def _selectionOnTable(self, *args):
        selectedRows = self._table.getSelectedObjects() or []
        if len(selectedRows) == 0:
            return
        selectedRow =  selectedRows[-1]
        substanceName = selectedRow[mv.Reference_SubstanceName]
        su = self.project.getByPid(f'SU:{substanceName}.')
        if su:
            self.current.substance = su

    def _actionOnTable(self, *args):
        pass

    def _closeModule(self):
        self._table._close()
        super()._closeModule()


if __name__ == '__main__':

    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea


    app = TestApplication()
    win = QtWidgets.QMainWindow()
    moduleArea = CcpnModuleArea(mainWindow=None, )
    m = CompareScreens(mainWindow=None)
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
    from ccpn.AnalysisScreen.gui.modules.CompareScreens import CompareScreens
    m = CompareScreens(mainWindow)
    mainWindow.moduleArea.addModule(m)
    # cd = mainWindow.moduleArea.modules['Compare Screening Dataset (beta):1']


