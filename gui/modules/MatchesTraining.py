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
__dateModified__ = "$dateModified: 2020-09-07 10:28:42 +0000 (Mon, September 07, 2020) $"
__version__ = "$Revision: 3.0.0 $"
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
from ccpn.ui.gui.widgets.LineEdit import LineEdit
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.GuiTable import GuiTable, _getValueByHeader
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.Splitter import Splitter
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.ui.gui.widgets.FileDialog import FileDialog, USERDATAPATH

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

IX = '#'
XLSX =  '.xlsx'

class MatchesTrainingModule(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2
    settingsPosition = 'left'
    className = 'MatchesTraining'

    def __init__(self, mainWindow, name='Matches Training (beta)', **kwds):
        super(MatchesTrainingModule, self)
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
            self._selectCurrentPeakNotifier = Notifier(self.current, [Notifier.CURRENT], targetName='peaks',
                                                     callback=self._selectCurrentPeakCallback,
                                                     onceOnly=True)
        self.screenMatchFeatures = smf()
        self._data = pd.DataFrame()
        self._createMainWidgets()
        self._createSettingsWidgets()
        self._file = None

    @property
    def data(self):
        return self._data

    @data.setter
    def data(self, dataFrame):
        '''
        '''
        if IX not in dataFrame.columns:
            dataFrame.insert(0, IX, list(dataFrame.index+1)) # needed just to extract the selected row from GUI. Not exported.
        dataFrame.drop_duplicates(subset=list(dataFrame.columns[1:-1]), keep='last')
        dataFrame[IX] = list(dataFrame.index+1)
        self._data = dataFrame
        self._updateDataTable()

    def _updateDataTable(self):
        table = self.trainingTable
        table.setData(self.data)
        self.trainingTable.selectLastRow()
        self.tableSelectionCallback(None)

    def _changeLabelCallback(self, *args):
        value = self.matchingLabel.get()
        df = self.trainingTable.getSelectedRowAsDataFrame()
        labelsDict = self.screenMatchFeatures.invertedLabDict()
        currentSelectedRowIX = self.trainingTable.currentRow()
        if df is not None and not df.empty:
            rowIx = df[IX].values[-1]
            data = self.data
            newLabelId = labelsDict.get(value)
            indexOnData = data[data[IX] == int(float(rowIx))].index
            data.loc[indexOnData, smf.Label_ID_Header] = int(newLabelId)
            self.data = data
        self.trainingTable.selectIndex(currentSelectedRowIX, doCallback=False)
        self.trainingTable.scrollToSelectedIndex()

    def tableSelectionCallback(self, data):
        rdf = self.trainingTable.getSelectedRowAsDataFrame()
        labelObj = rdf.get(smf.Label_ID_Header)
        if labelObj is not None:
            labelID = labelObj.values[-1]
            labDict = self.screenMatchFeatures.getLabelsDict()
            if labelID is not None:
                text = labDict.get(int(float(labelID)))
                self.matchingLabel.set(text, silent=True)
            else:
                self.matchingLabel.deselectAll()

    def _deleteCurrentRow(self):
        df = self.trainingTable.getSelectedRowAsDataFrame()
        if df is not None and not df.empty:
            rowIx = df[IX].values[-1]
            data = self.data
            data = data[data[IX] != int(float(rowIx))]
            self.data = data
            self.trainingTable.selectLastRow()

    def _selectCurrentPeakCallback(self, data):
        referencePeak, targetPeak = None, None
        if self.activeCheckBox.get():
            # needs to find out which peak is the reference and which one is the target. TODO set preferences to do better.
            if len(self.current.peaks) == 2:
                for peak in self.current.peaks:
                    if peak.peakList.spectrum.sample: # usually spectra linked to samples are the experimental spectra.
                        targetPeak = peak
                        self.targetPeakLabel2.set(targetPeak.pid)
                    else:
                        referencePeak = peak
                        self.referencePeakLabel2.set(referencePeak.pid)
            if len(self.current.peaks) >2:
                return # ignore for now
                # MessageDialog.showWarning('', 'Select only the reference and target Peaks')
        if referencePeak and targetPeak:
            newRow = self.screenMatchFeatures.getFeaturesData(referencePeak, targetPeak)
            newRow = self.screenMatchFeatures._guessLabelID(newRow)
            df = self.data
            df = df.append(newRow, ignore_index=True)
            self.data = df
        else:
            self.targetPeakLabel2.set('')
            self.referencePeakLabel2.set('')

    def _getDefaultFileDir(self):
        directory = None
        from ccpn.AnalysisScreen.lib.experimentAnalysis.matching import trainingSets
        targetPath = aPath(trainingSets.__file__)
        if targetPath is not None:
            directory = str(targetPath.parent)
        return directory

    def loadDataFrameFromExcel(self, filePath=None):
        if not filePath:
            dial = FileDialog(
                            directory=self._getDefaultFileDir(),
                            text='Select '+XLSX,)
            dial._show()
            filePath = dial.selectedFile()
        path = aPath(filePath)
        if path.asString().endswith(XLSX):
            try:
                df = pd.read_excel(path)
                self.data = df
                self._file = path
                name = ''.join([x for x in path.name.split(XLSX) if x != XLSX])
                self.trainingName.set(name)

            except Exception as E:
                MessageDialog.showWarning('Loading Error.', str(E))
                getLogger().warning('Loading excel error.')
        else:
            MessageDialog.showWarning('Loading Error.', 'No File found. Use only .xlsx files')

    def save(self):
        if self._file:
            df = self.data
            df.to_excel(self._file)
        else:
            MessageDialog.showWarning('Saving Error.', 'No File found. Export first to '+XLSX)

    def exportDataFrameToExcel(self, filePath=None):
        if not filePath:
            path = aPath(filePath)
            name = self.trainingName.get() + XLSX
            saveDialog = FileDialog(selectFile=name,
                                    directory=self._getDefaultFileDir(),
                                    fileMode=FileDialog.AnyFile,
                                    filter=XLSX,
                                    text='Save as ',
                                    acceptMode=FileDialog.AcceptSave,
                                    preferences=None,
                                    initialPath=path,
                                    pathID=USERDATAPATH)
            saveDialog._show()
            filePath = saveDialog.selectedFile()
        if not str(filePath).endswith(XLSX):
            filePath += XLSX
        df = self.data
        df.drop(columns=[IX], inplace=True)
        # df.drop_duplicates()
        df.to_excel(str(filePath))
        self._file = str(filePath)
        name = ''.join([x for x in aPath(filePath).name.split(XLSX) if x != XLSX])
        self.trainingName.set(name)

    def _createMainWidgets(self):
        self.mainWidget.setContentsMargins(5, 5, 5, 5)
        self.vBarTableSplitter = Splitter(horizontal=True)  # Vertical
        self.leftFrame = Frame(self.mainWidget, setLayout=True)
        self.rightFrame = Frame(self.mainWidget, setLayout=True)
        self.vBarTableSplitter.addWidget(self.leftFrame)
        self.vBarTableSplitter.addWidget(self.rightFrame)
        self.vBarTableSplitter.setStretchFactor(0, 1)
        self.mainWidget.getLayout().addWidget(self.vBarTableSplitter)
        self.mainWidget.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.leftFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.rightFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)

        row = 0
        self.activeLabel = Label(self.rightFrame, 'Active', grid=(row, 0))
        self.activeCheckBox = CheckBox(self.rightFrame, checked=True, grid=(row, 1))
        row += 1
        self.trainingNameLabel = Label(self.rightFrame, 'Training Name', grid=(row, 0))
        self.trainingName = Label(self.rightFrame, 'None', grid=(row, 1))
        row += 1
        self.referencePeakLabel1 = Label(self.rightFrame, 'Reference Peak', grid=(row, 0))
        self.referencePeakLabel2 = Label(self.rightFrame, '', grid=(row, 1))
        row += 1
        self.targetPeakLabel1 = Label(self.rightFrame, 'Target Peak', grid=(row, 0))
        self.targetPeakLabel2 = Label(self.rightFrame, '', grid=(row, 1))
        row += 1
        self.scoreLabel = Label(self.rightFrame, 'Matching Label', grid=(row, 0))
        self.matchingLabel = RadioButtons(self.rightFrame, self.screenMatchFeatures.labels,
                                          callback=self._changeLabelCallback, direction='v', grid=(row, 1))
        self.matchingLabel.deselectAll()

        row += 1
        self.confirmButtons = ButtonList(self.rightFrame,
                                         texts=['Delete', 'Save', 'Export', 'Load'],
                                         callbacks=[self._deleteCurrentRow,
                                                    self.save,
                                                    self.exportDataFrameToExcel,
                                                    self.loadDataFrameFromExcel],
                                         direction='h', grid=(row, 0))
        #table
        self.trainingTable = GuiTable(self.leftFrame,
                                      mainWindow=self.mainWindow,
                                      actionCallback=None,
                                      selectionCallback=self.tableSelectionCallback,
                                      enableExport=False, enableDelete=False, enableSearch=False,
                                      grid=(0, 0))

    def _createSettingsWidgets(self):
        self.settingsWidget.setContentsMargins(5, 5, 5, 5)
        row = 0
        self.dummyLabel = Label(self.settingsWidget, 'testing', grid=(row, 0))
        row += 1

    def _closeModule(self):
        self._selectCurrentPeakNotifier.unRegister()
        super()._closeModule()

if __name__ == '__main__':

    def testData():
        data = np.random.rand(1000, 7).tolist()
        df = pd.DataFrame(data, columns=smf._dataFrame.columns)
        return df

    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea
    app = TestApplication()
    win = QtWidgets.QMainWindow()
    moduleArea = CcpnModuleArea(mainWindow=None, )
    m = MatchesTrainingModule(mainWindow=None)
    m.data = testData()

    moduleArea.addModule(m)
    win.setCentralWidget(moduleArea)
    win.resize(1300, 300)
    win.show()
    app.start()

    ## opening from console
    # from ccpn.AnalysisScreen.gui.modules.MatchesTraining import MatchesTrainingModule
    # m = MatchesTrainingModule(mainWindow)
    # mainWindow.moduleArea.addModule(m)
