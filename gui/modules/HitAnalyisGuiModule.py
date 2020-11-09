#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2020"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2020-11-03 12:10:02 +0000 (Tue, November 03, 2020) $"
__version__ = "$Revision: 3.0.1 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2017-04-07 10:28:42 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

######## core imports ########

import pandas as pd
from math import isnan
from functools import partial
from collections import OrderedDict as od
from collections import defaultdict
from ccpn.util.Logging import getLogger
from ccpn.core.Peak import Peak
from ccpn.core.DataSet import DataSet
from tqdm import tqdm
from ccpn.core.lib.Notifiers import Notifier
from ccpn.core.lib.ContextManagers import notificationEchoBlocking
from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _getReferencesFromSample
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.Classifier import ClassifiersNames
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingVariables as mv
import ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis as pa
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchesObjects as mo
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.HitAnalysisBase import HitsAnalysis
from ccpn.util.Common import makeIterableList

######## gui/ui imports ########
from PyQt5 import QtCore, QtGui, QtWidgets
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.LineEdit import LineEdit
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.CompoundWidgets import ListCompoundWidget
from ccpn.ui.gui.widgets.Frame import Frame, ScrollableFrame
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.HLine import HLine
from ccpn.ui.gui.widgets.GuiTable import GuiTable, _getValueByHeader, _selectRowsOnTable, _colourTableByValue
from ccpn.ui.gui.widgets.Splitter import Splitter
from ccpn.ui.gui.widgets.Column import ColumnClass
from ccpn.ui.gui.widgets.ListWidget import ListWidget
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.Tabs import Tabs
from ccpn.ui.gui.widgets.ScrollArea import ScrollArea
from ccpn.ui.gui.widgets.Widget import Widget
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.Menu import Menu
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.BarGraph import BarGraph
from ccpn.ui.gui.widgets.CompoundView import CompoundView
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.ui.gui.widgets.Font import Font
from ccpn.ui.gui.lib.mouseEvents import leftMouse, controlLeftMouse
from ccpn.util.Colour import hexToRgb, spectrumColours, rgbaRatioToHex
import ccpn.ui.gui.guiSettings as gs
import ccpn.ui.gui.widgets.BarGraphWidget as bg
import pyqtgraph as pg

LASTDISPLAY = 'Last Opened'
NEW = '<New Item...>'
EmptySpace = '< >'
DefaultMarkColour = '#EE82EE'
DefaultThreshould = 5.0
DefaultSigmaThreshould = 3
_SelectPeaksToAdd = 'Select any peaks to add to list.'
_SelectMatchesToAdd = 'Select any matching row to add to list.'
_DragAndDropOnto = 'Drag&Drop onto left to replace a peak.'
OtherPlots= 'Other Plots'
References = 'References'
Samples = 'Samples'
LastSelectedReferences = 'LastSelectedReferences'
LastSelectedTargets = 'LastSelectedTargets'
LastSelectedReferenceSingleMatchIDs = 'LastSelectedReferenceSingleMatchIDs'
LastSelectedTargetSingleMatchIDs = 'LastSelectedReferenceTargetMatchIDs'
BackgroundColour = gs.getColours()[gs.CCPNGLWIDGET_HEXBACKGROUND]
OriginAxes = pg.functions.mkPen(hexToRgb(gs.getColours()[gs.GUISTRIP_PIVOT]), width=1, style=QtCore.Qt.DashLine)
FittingLine = pg.functions.mkPen(hexToRgb(gs.getColours()[gs.DIVIDER]), width=0.5, style=QtCore.Qt.DashLine)
SelectedPoint = pg.functions.mkPen(rgbaRatioToHex(*gs.getColours()[gs.CCPNGLWIDGET_HIGHLIGHT]), width=4)
SelectedLabel = pg.functions.mkBrush(rgbaRatioToHex(*gs.getColours()[gs.CCPNGLWIDGET_HIGHLIGHT]), width=4)
c =rgbaRatioToHex(*gs.getColours()[gs.CCPNGLWIDGET_LABELLING])
GridPen = pg.functions.mkPen(c, width=1, style=QtCore.Qt.SolidLine)
GridFont = Font('Helvetica', 12, bold=False)
Colours =  {v: k for k, v in spectrumColours.items()}
DEFAULTSPACING = (5, 5)
TABMARGINS = (1, 10, 10, 1)  # l, t, r, b
ZEROMARGINS = (0, 0, 0, 0)  # l, t, r, b



#####################################################################
#######################  The main GUI Module ########################
#####################################################################

class HitsAnalysisGuiModule(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2
    settingsPosition = 'left'
    className = 'HitAnalysis'

    def __init__(self, mainWindow, name='Hit Analysis (beta)', **kwds):
        super(HitsAnalysisGuiModule, self)
        CcpnModule.__init__(self, mainWindow=mainWindow, name=name)
        self.project = None
        self.mainWindow = None
        self.application = None
        self.current = None
        if mainWindow:
            self.mainWindow = mainWindow
            self.project = self.mainWindow.project
            self.application = self.mainWindow.application
            self.preferences = self.application.preferences
            self.current = self.application.current
            self._notifierHandler = _NotifierHandler(guiModule=self)
        self._updateSilent = True
        self.updatesOnPeakChanged = True
        self._peaksChangedQueue = set() #temp store any peaks that have been changed but not refrashed on table
        self._createMainWidgets()
        self._createSettingsWidgets()
        self._data = None
        self._samplesData = None
        self._referencesData = None
        self._dataSet = None
        self.hitAnalysis = HitsAnalysis(project=self.project)
        self.hitAnalysis.settingsChanged.register(self.updateAll)
        self.hitAnalysis.settingsChanged.setSilentCallback(self._silentCallback)
        self._lastUpdateIcon = None
        # self._initHitAnalysisSettings()
        if self.project:
            self._updateDataSetPulldown()
        self._updateSilent = False

    @property
    def data(self):
        return self.hitAnalysis.data

    @data.setter
    def data(self, dataFrame):
        '''
        :param dataFrame: Main PeakMatchs1D dataframe containing all information about the screening
        sets data, and starts the (re)population of widgets.
        '''
        self.hitAnalysis.data = dataFrame
        mo._updateDataFrameinDataSet(self._dataSet, dataFrame) # update dataset object
        self.updateAll()

    @property
    def referencesData(self):
        return self.hitAnalysis.referencesData

    @property
    def samplesData(self):
        return self.hitAnalysis.samplesData

    def updateAll(self, updateDeltaShift=True, updateDeltaScores=True, *args, **kwargs):
        """ Update all widgets in the module. Also called by notifiers"""
        if self.data is not None:
            if not self._updateSilent:
                if updateDeltaShift:
                    self.hitAnalysis.updateDeltaShifts()
                if updateDeltaScores:
                    self.hitAnalysis.updateDeltaScores()
                if len(self._peaksChangedQueue)>0:
                    _NotifierHandler._applyChangesToQueue(self)
                self._buildReferenceTable()
                self._buildSampleTable()
                self._displayTableByMode()
                self._setIconUpdatesDone()
                self.listWidgetPair.clear()
                self._peaksChangedQueue = set()
                self.hitAnalysis._clearSettingsChangedQueue()

    def _addNewMatches(self, peaks=None):
        if not peaks:
            peaks = self.current.peaks
        data = self.hitAnalysis._addNewMatches(peaks)
        self.data = data


    #################################################################
    #####################      Widgets    ###########################
    #################################################################

    def _createMainWidgets(self):
        self._lastTablesSelections = {LastSelectedReferences: [],
                                      LastSelectedTargets: [],
                                      LastSelectedReferenceSingleMatchIDs: [],
                                      LastSelectedTargetSingleMatchIDs: []}
        self.hPlotsTableSplitter = Splitter()  # Horizontal
        self.vBarTableSplitter = Splitter(horizontal=False)  # Vertical
        self.hPlotsTableSplitterBottom = Splitter()  # Horizontal

        self._mainFrame = ScrollableFrame(self.mainWidget, setLayout=True, grid=(0, 0))

        #### top left widgets
        self.topLeftFrame =  Frame(self._mainFrame, setLayout=True)
        #### top right widgets
        self.topRighTabtwidget = Tabs(self._mainFrame, setLayout=True)
        self.tabOneFrame = Frame(self._mainFrame, setLayout=True)
        self.topRighTabtwidget.addTab(self.tabOneFrame, 'References Scores')
        self.tabTwoFrame = Frame(self._mainFrame, setLayout=True)
        self.topRighTabtwidget.addTab(self.tabTwoFrame, 'Samples Scores')
        self.topRighTabtwidget.setTabEnabled(1, False)
        self.tabThreeFrame = Frame(self._mainFrame, setLayout=True)
        self.topRighTabtwidget.addTab(self.tabThreeFrame, OtherPlots)
        ##### bottom left widgets
        self.bottomLeftFrame = Frame(self._mainFrame, setLayout=True)
        # bottom right
        self.bottomRightFrame = Frame(self._mainFrame, setLayout=True)
        self.hPlotsTableSplitter.addWidget(self.topLeftFrame)
        self.hPlotsTableSplitter.addWidget(self.topRighTabtwidget)
        self.hPlotsTableSplitter.setStretchFactor(0, 1)
        self.hPlotsTableSplitterBottom.addWidget(self.bottomLeftFrame)
        self.hPlotsTableSplitterBottom.addWidget(self.bottomRightFrame)
        self.hPlotsTableSplitterBottom.setStretchFactor(1, 0)
        self.vBarTableSplitter.addWidget(self.hPlotsTableSplitter) # Fundamental! keep this order
        self.vBarTableSplitter.addWidget(self.hPlotsTableSplitterBottom)
        self.vBarTableSplitter.setStretchFactor(0, 1)
        self._mainFrame.getLayout().addWidget(self.vBarTableSplitter)
        self._mainFrame.setContentsMargins(5, 5, 5, 5)  # l,t,r,b
        self._addMainWidgets()
        self._mainFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.topLeftFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.bottomLeftFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.bottomRightFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)

        # NOTE:ED - quick fix
        self._mainFrame.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Ignored)
        self._mainFrame.setMinimumSize(700, 250)

    def _createSettingsWidgets(self):
        self.settingsWidget.setContentsMargins(5, 5, 5, 5)
        self.settingsTabWidget = Tabs(self.settingsWidget, setLayout=True, grid=(0, 0))
        ## 1 Tab
        self.calculationFrame = Frame(self.settingsWidget, setLayout=True )
        self.calculationFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.settingsTabWidget.addTab(self.calculationFrame, 'Calculation')
        self._setCalculationWidgets(self.calculationFrame)

        ## 2 Tab
        self.matchingFrame = Frame(self.settingsWidget, setLayout=True)
        self.matchingFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self.settingsTabWidget.addTab(self.matchingFrame, 'Matching')
        self._setMatchingScoreWidgets(self.matchingFrame)

        ## 3 Tab
        self.settingsGuiFrame = Frame(self.settingsWidget, setLayout=True)
        self.settingsTabWidget.addTab(self.settingsGuiFrame, 'Interface')
        self.settingsGuiFrame.getLayout().setAlignment(QtCore.Qt.AlignTop)
        self._setSettingsGuiWidgets(self.settingsGuiFrame)

    def _addMainWidgets(self):
        self.topLeftSubFrame = Frame(self.topLeftFrame, setLayout=True, grid=(0,0))
        self.topLeftSubFrameTable = Frame(self.topLeftFrame, setLayout=True, grid=(1, 0))
        self.runLabel = Label(self.topLeftSubFrame, text='Run Name:', vAlign='l', grid=(0, 0))
        self._datasetsListPulldown = PulldownList(parent=self.topLeftSubFrame,
                                                  callback=self._setDataFromPulldown,
                                                  grid=(0, 1))
        self.viewModeLabel = Label(self.topLeftSubFrame, text='View Mode:', vAlign='l', grid=(0, 2))
        self.tableModeRadioButtons = RadioButtons(parent=self.topLeftSubFrame,
                                                  texts=[References, Samples],
                                                  selectedInd=0,
                                                  callback=self._displayTableByMode,
                                                  grid=(0, 3))
        self.updateButton = Button(parent=self.topLeftSubFrame,
                                                  text='',
                                                  icon= Icon('icons/update'),
                                                  callback=self.updateAll,
                                                  hAlign='r',
                                                  grid=(0, 4))
        self.updateButton.setFixedHeight(25)
        self.updateButton.setFixedWidth(25)
        self.topLeftSubFrame.getLayout().setAlignment(QtCore.Qt.AlignLeft)
        self.hitTable = _ReferenceTable(self.topLeftSubFrameTable, mainWindow=self.mainWindow,
                                        dataFrame=pd.DataFrame(), moduleParent =self, grid=(0, 0))
        self.sampleTable = _SampleTable(self.topLeftSubFrameTable, mainWindow=self.mainWindow,
                                        dataFrame=pd.DataFrame(), moduleParent=self, grid=(0, 0))
        self._setupPlotWidgets()
        self.bottomLeftSubFrame = Frame(self.bottomLeftFrame, setLayout=True, grid=(0, 0))
        self.bottomLeftSubFrameTable = Frame(self.bottomLeftFrame, setLayout=True, grid=(1, 0))
        self.matchingTableLabel = Label(self.bottomLeftSubFrame, text='Single scores', vAlign='t', grid=(0, 0))
        self.matchingTable = _SingleMatchPeakTable(self.bottomLeftSubFrameTable, mainWindow=self.mainWindow,
                                                   dataFrame=pd.DataFrame(), moduleParent=self, grid=(0, 0))
        self._selectDefaultFirstRow = True  # select the first row on matching table as default
        self.matchingTableButtons = ButtonList(self.bottomLeftSubFrameTable, texts=['Add new matches','Remove row'],
                                         callbacks=[self._addNewMatches, self.matchingTable.removeSelectedRows],
                                         grid=(1,0))
        self.listWidgetPair = _ListWidgetPair(self.bottomRightFrame, moduleParent=self, grid=(0, 0))
        self._displayTableByMode()

    def _setupPlotWidgets(self):
        self.barGraphWidget = _HitBarGraphWidget(self.tabOneFrame, application=self.application, moduleParent=self,
                                                 backgroundColour=BackgroundColour,
                                                 leftLabel='Reference Score', bottomLabel='Reference #', grid=(0,0))
        self.sampleGraphWidget = _HitBarGraphWidget(self.tabTwoFrame, application=self.application, moduleParent=self,
                                                    backgroundColour=BackgroundColour,
                                                    leftLabel='Sample Score', bottomLabel='Sample #', grid=(0, 0))
        self.otherPlotsWidget = _ExtraPlots(self.tabThreeFrame, moduleParent=self, grid=(0, 0))
        self.topRighTabtwidget.tabBarClicked.connect(self._tabClicked)

    def _setSettingsGuiWidgets(self, pw):
        row = 0
        self.displayLabel = Label(pw, 'Show on display(s)', grid=(row, 0))
        self.displaysWidget = ListCompoundWidget(pw,
                                                 grid=(row, 1), vAlign='top', hAlign='left',
                                                 vPolicy='minimum', orientation='top',
                                                 labelText='', # don't use this label, offsets the layout
                                                 tipText='SpectrumDisplay modules to respond to double-click',
                                                 texts= [LASTDISPLAY], # + [display.pid for display in
                                                                # self.application.ui.mainWindow.spectrumDisplays],
                                                 defaults=[LASTDISPLAY]
                                                 )
        self.displaysWidget.setMaximumHeight(100)
        self.displaysWidget.setPreSelect(self._fillDisplayWidget)
        row +=1
        self.displayControlSpectraLabel = Label(pw, 'Show Control Spectra on selection', grid=(row, 0))
        self._displayControlSpectraCheckBox = CheckBox(pw, checked=True,  grid=(row, 1))
        row += 1
        self._addUnmatchedPeaks = Label(pw, 'Show unmatched reference peaks', grid=(row, 0))
        self._addUnmatchedPeaksCheckBox = CheckBox(pw, checked=False, callback=self.hitTable._addunMatchedPeaks, grid=(row, 1))
        row += 1
        self.stackSpectraLabel = Label(pw, 'Stack Spectra', grid=(row, 0))
        self.stackSpectraCheckBox = CheckBox(pw, checked=False, callback=self._setStackModeCallback, grid=(row, 1))
        row += 1
        self.addMarkLabel = Label(pw, 'Add mark on selection', tipText='Add mark at the reference peak position',
                                  grid=(row, 0))
        self.addMarOnSelectionCheckBox = CheckBox(pw, checked=True, callback=self._addMarkSelectionCallback, grid=(row, 1))
        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15)  # colour=getColours()[DIVIDER],
        row += 1
        self.update1Label = Label(pw, 'Auto-Update on setting(s) changed', grid=(row, 0))
        self.updateOnSettingsChangeCheckBox = CheckBox(pw, checked=True, callback=self._setEnabledUpdatesOnSettingChanged, grid=(row, 1))
        row += 1
        self.update2Label = Label(pw, 'Auto-Update on peak(s) changed', grid=(row, 0))
        self.updateOnPeakChangeCheckBox = CheckBox(pw, checked=self.updatesOnPeakChanged,
                                                   callback=self._setEnabledUpdatesOnPeakChanged, grid=(row, 1))
        row += 1
        self.update3Label = Label(pw, 'Auto-Update matching score', grid=(row, 0))
        self.updateMatchingCheckBox = CheckBox(pw, checked=True, grid=(row, 1))
        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15)  # colour=getColours()[DIVIDER],
        row += 1
        # BarGraph
        self.aboveThresholdColourLabel = Label(pw, text='Scores above threshold',
                                               grid=(row, 0))
        self.aboveThresholdColourBox = PulldownList(pw, callback=self.barGraphWidget._updateBarGraph, grid=(row, 1))
        self.aboveThresholdColourBox.setPulldownColour(selectColour='blue')
        row += 1
        self.belowThresholdColourLabel = Label(pw, text='Scores below threshold', grid=(row, 0))
        self.belowThresholdColourBox = PulldownList(pw,callback=self.barGraphWidget._updateBarGraph, grid=(row, 1))
        self.belowThresholdColourBox.setPulldownColour(selectColour='chocolate') # !!
        row += 1
        self.notConfirmedThresholdColourLabel = Label(pw, text='Scores not confirmed', grid=(row, 0))
        self.notConfirmedThresholdColourBox = PulldownList(pw, callback=self.barGraphWidget._updateBarGraph, grid=(row, 1))
        self.notConfirmedThresholdColourBox.setPulldownColour(selectColour='olive')
        row += 1
        self.thresholdLineColourLabel = Label(pw, text='Threshold line', grid=(row, 0))
        self.thresholdLineColourBox = PulldownList(pw, callback=self.barGraphWidget._changeThresholdLineColour,
                                                           grid=(row, 1))
        self.thresholdLineColourBox.setPulldownColour(selectColour='black')
        row += 1
        self.thresholdLineValueLabel = Label(pw, text='Threshold value', grid=(row, 0))
        w = Widget(pw, setLayout=True, grid=(row,1))
        self.thresholdSpinBox = DoubleSpinbox(w, value=DefaultThreshould, step=0.01,
                                              decimals=3, callback=self.barGraphWidget._updateThresholdLineValue,
                                              tipText='Threshold value for barGraph',
                                              grid=(0, 0))
        self.thresholdButton = Button(w, text='Default', callback=self.barGraphWidget._setBarGraphDefaultThreshold,
                                      tipText='Default: STD of deltas',
                                      grid=(0, 1))
        self.thresholdButton.setMaximumWidth(50)
        v = self.thresholdSpinBox.get()
        self.barGraphWidget.xLine.setPos(v)

    def _setCalculationWidgets(self, pw):
        row = 0
        self.calculationModeLabel = Label(pw, 'Mode', grid=(row, 0))
        self.calculationModeOptions = RadioButtons(pw, selectedInd=0, texts=[mv.Height, mv.LW, mv.Volume],
                                                   direction='v',
                                                   grid=(row, 1))
        self.calculationModeOptions.setCallback(partial(self._radioButtonsCallback, self.calculationModeOptions,
                                                                    mv.CalculationMode))
        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15) #colour=getColours()[DIVIDER],
        row += 1
        self.calculationEngineLabel = Label(pw, 'Engine', grid=(row, 0))
        tipTexts = list(map(lambda e: e.Description + ' \n' + e.Info, list(pa.EngineNamesDict.values())))
        self.calculationEngineOptions = RadioButtons(pw, texts = list(pa.EngineNamesDict.keys()) + [mv.Other],
                                                     tipTexts = tipTexts + ['User Defined'],
                                                     selectedInd=1,
                                                     direction='v',
                                                     callback=self._setCalculationEngine, grid=(row, 1))
        row += 1
        self.invertValuesLabel = Label(pw, 'Invert Control (V1) <-> Target (V2)', grid=(row, 0))
        self.invertValues = CheckBox(pw, checked=False,
                                     callback=partial(self._haSettingsChanged, mv.UseControlAsFirstArg),
                                     tipText='Use V2 as Control Value', grid=(row, 1))
        row += 1
        self.otherCalculationEngineLabel = Label(pw, 'Other', grid=(row, 0))
        self.otherCalculationEngineOptions = LineEdit(pw, backgroundText='abs(V1)/abs(V2)', grid=(row, 1))
        self.otherCalculationEngineOptions.editingFinished.connect(self._setCalculationEngine)
        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15)  # colour=getColours()[DIVIDER],
        row += 1
        self.totalScoreLabel = Label(pw, 'Total Score', grid=(row, 0))
        self.totalScoreOptions = RadioButtons(pw, texts=mv.CalcOptions,
                                                         # tipTexts='Use one of these options to calculate the total reference score from individual control-target peak score.\ncontrol-target peak score calculated as above.'
                                                         selectedInd=-1,
                                                         direction='v', grid=(row, 1))
        self.totalScoreOptions.setCallback(partial(self._radioButtonsCallback, self.totalScoreOptions, mv.TotalScoreEngine))
        row += 1
        self.scaleLabel = Label(pw, 'Scale Score (0-1)', grid=(row, 0))
        self.scaleTotScore = CheckBox(pw, checked=False,
                                      callback=partial(self._haSettingsChanged, mv.ScaleDeltaScore), grid=(row, 1))
        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15)  # colour=getColours()[DIVIDER],
        row += 1
        self.defaultThresholdLineValueLabel = Label(pw, text='Default Threshold value', grid=(row, 0))
        w = Widget(pw, setLayout=True, grid=(row, 1))
        self.defaultThresholdSpinBox = DoubleSpinbox(w, value=DefaultSigmaThreshould, step=1,
                                              decimals=2, callback=None,
                                              tipText='Sigmas for calculating the threshold value in the BarGraph',
                                              grid=(0, 0))
        self.defaultThresholdSpinBoxLabel = Label(w, text='Sigma',grid=(0, 1))

    def _setMatchingScoreWidgets(self, pw):

        row = 0
        self.matchingEngineLabel = Label(pw, 'Engine', grid=(row, 0))
        self.matchingEngineOptions = RadioButtons(pw, texts=list(ClassifiersNames.keys()),
                                                     direction='v',
                                                     callback=None, grid=(row, 1))
        self.matchingEngineOptions.setEnabled(False) #tobe enabled
        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15)  # colour=getColours()[DIVIDER],
        row += 1
        self.totalMatchingScoreLabel = Label(pw, 'Total Score', grid=(row, 0))
        self.totalMatchingScoreOptions = RadioButtons(pw, texts=mv.CalcMatchingOptions, selectedInd=None,
                                              direction='v', grid=(row, 1))
        self.totalMatchingScoreOptions.setCallback(partial(self._radioButtonsCallback, self.totalMatchingScoreOptions, mv.TotalMatchingScoreEngine))
        row += 1
        self.selectTrainingSetLabel = Label(pw, 'TrainingSet', grid=(row, 0))
        self.selectTrainingSetButton = Button(pw, 'Select ...', grid=(row, 1))
        row += 1

    #####################################################################
    #####################  Widgets callbacks  ###########################
    #####################################################################

    def _buildReferenceTable(self):
        self.hitTable.dataFrame = self.referencesData

    def _buildSampleTable(self):
        self.sampleTable.dataFrame = self.samplesData

    def _initHitAnalysisSettings(self):
        """ Ensure the HitAnalyisBase clase is in sync with this gui at startup."""
        matchingEngine = self.matchingEngineOptions.get() #todo
        trainingSetFilePath = '' #todo
        with self.hitAnalysis.settingsChanged.blockChanges():
            self._setCalculationEngine()
            self.hitAnalysis.calculationMode = self.calculationModeOptions.get()
            self.hitAnalysis.invertControlTarget = self.invertValues.get()
            self.hitAnalysis.totalScoreEngine = self.totalScoreOptions.get()
            self.hitAnalysis.scaleDeltaScore = self.scaleTotScore.get()
            self.hitAnalysis.totalMatchingScoreEngine = self.totalMatchingScoreOptions.get()
        self.updateAll()


    def selectDataset(self, dataSet):
        self._dataSet = dataSet
        df = mo.getDataFrameFromMatchingDataset(dataSet)
        # df = mo._getMockPeakMatches1D()
        self.data = df

    def _setDataFromPulldown(self, *args):
        selectedObject = self._datasetsListPulldown.getObject()
        selectedText = self._datasetsListPulldown.getText()
        if selectedText == NEW:
            ds = self._createEmptyDataset()
            if ds is not None:
                selectedObject = ds
                self._datasetsListPulldown.select(ds)
        if selectedObject is not None:
            self.selectDataset(selectedObject)



    def _createEmptyDataset(self):
        return mo.newMatchingDataSet(self.project, name=mv.DSkey)


    def _radioButtonsCallback(self, widget, theProperty):
        """ Workaround for the broken radioButtons callback"""
        self._haSettingsChanged(theProperty, widget.get())

    def _setCalculationEngine(self):
        engineName = self.calculationEngineOptions.get()
        if engineName == mv.Other:
            func = self.otherCalculationEngineOptions.get()
        else:
            func = pa._getCalculationEngineFunc(engineName)
        self._haSettingsChanged(mv.CalculationEngine, func)

    def _haSettingsChanged(self, theProperty, value):
        """
        :param property: the hitAnalysis watchedProperty
        :param value: the newValue. This will fire a set of registered calls.
        """
        setattr(self.hitAnalysis, theProperty, value)

    def _silentCallback(self, *args, **kwargs):
        self._setIconUpdatesDetected()

    def _setEnabledUpdatesOnSettingChanged(self, value):
        self.hitAnalysis.autoUpdateEnabled = value
        if not value:
            if not self._lastUpdateIcon:
                self._setIconUpdatesSuspended()
            else:
                self._setLastUpdateIcon()
        else:
            if self.hitAnalysis.settingsChanged._blockingLevel > 0:
                v = MessageDialog.showYesNo('Detected changes in calculation settings',
                                            'Do you want to refresh the data?')
                if v:
                    self.updateAll()
                else:
                    getLogger().warn('Auto-update enabled. They might be suspended changes. Refresh module.')
                    self._setIconUpdatesDetected()
            self._setLastUpdateIcon()

    def _setEnabledUpdatesOnPeakChanged(self, value):
        self.updatesOnPeakChanged = value
        if not value:
            if not self._lastUpdateIcon:
                self._setIconUpdatesSuspended()
            else:
                self._setLastUpdateIcon()
        else:
            if len(self._peaksChangedQueue)>0:
                v =MessageDialog.showYesNo('Detected  peak changes', 'Do you want to refresh the data?')
                if v:
                    self.updateAll()
                else:
                    getLogger().warn('Auto-update enabled. They might be suspended changes. Refresh module.')
                    self._setIconUpdatesDetected()
            else:
                self._setLastUpdateIcon()

    def _setLastUpdateIcon(self):
        if isinstance(self._lastUpdateIcon, Icon):
            self.updateButton.setIcon(self._lastUpdateIcon)

    def _setIconUpdatesSuspended(self):
        icon = Icon('icons/update_suspended')
        self.updateButton.setIcon(icon)
        self._lastUpdateIcon = icon

    def _setIconUpdatesDone(self):
        icon = Icon('icons/update_done')
        self.updateButton.setIcon(icon)
        # self._lastUpdateIcon = icon

    def _setIconUpdatesDetected(self):
        icon = Icon('icons/update_detected')
        self.updateButton.setIcon(icon)
        self._lastUpdateIcon = icon


    def _updateDataSetPulldown(self, datasets=None, selectObj=None):
        if not datasets:
            datasets = mo._getScreeningDataSets(self.project)
        if not selectObj:
            selectObj = self._datasetsListPulldown.getSelected()
        texts = [NEW] + [x.name for x in datasets]
        objects = [None] + datasets
        self._datasetsListPulldown.setData(texts= texts,
                                      headerText=EmptySpace,
                                      headerEnabled=False,
                                      objects=objects )
        self._datasetsListPulldown.select(selectObj)

    def _displayTableByMode(self):
        viewMode = self.tableModeRadioButtons.getSelectedText()
        if viewMode == Samples:
            self.hitTable.hide()
            self.sampleTable.show()
            lastSelectedSpPids = self._lastTablesSelections.get(LastSelectedTargets)
            if len(lastSelectedSpPids)>0:
                _selectRowsOnTable(self.sampleTable, values=lastSelectedSpPids, doCallback=True)
                _selectRowsOnTable(self.matchingTable, values=self._lastTablesSelections.get(LastSelectedTargetSingleMatchIDs), doCallback=True)
            else:
                self.matchingTable.clean()
        else:
            self.hitTable.show()
            self.sampleTable.hide()
            lastSelectedReferencesPids = self._lastTablesSelections.get(LastSelectedReferences)
            if len(lastSelectedReferencesPids) > 0:
                _selectRowsOnTable(self.hitTable, values=lastSelectedReferencesPids, doCallback=True)
                _selectRowsOnTable(self.matchingTable,
                                   values=self._lastTablesSelections.get(LastSelectedReferenceSingleMatchIDs),doCallback=True)
            else:
                self.matchingTable.clean()

    def _navigateToPeakPosition(self, strip, peak):
        from ccpn.ui.gui.lib.Strip import navigateToPositionInStrip, _getCurrentZoomRatio
        if strip is not None:
            if peak is not None:
                widths = _getCurrentZoomRatio(strip.viewRange())
                navigateToPositionInStrip(strip=strip, positions=peak.position, widths=widths)

    def _tabClicked(self, _int):
        if self.topRighTabtwidget.tabText(_int) == OtherPlots:
            self.otherPlotsWidget._displayMolecules()

    def _getObjectsByPids(self, pids):
        objs = [self.project.getByPid(x) for x in pids if isinstance(x, str)]
        return objs

    def _cleanData(self):
        self.data = mo.PeakMatches1D()
        self.barGraphWidget._clear()

    def _addMarkSelectionCallback(self):
        isChecked = self.addMarOnSelectionCheckBox.get()
        if not isChecked:
            if self.matchingTable._lastMark:
                self.matchingTable._lastMark.delete()

    ###### Display callbacks ######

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
                            strip._displaySpectrum(sp, useUndoBlock=False)
                    self._setStackModeCallback()

    def _setStackModeCallback(self):
        '''
        '''
        strips = self._getStrips()
        for strip in strips:
            state = self.stackSpectraCheckBox.get()
            strip.setStackingMode(state)

    def restoreWidgetsState(self, **widgetsState):
        self._updateSilent = True
        super().restoreWidgetsState(**widgetsState)
        self._updateSilent = False
        self.updateAll()

    def _closeModule(self):
        _NotifierHandler._unRegisterNotifiers()
        super()._closeModule()

######################################################################
############  Custom Widgets used in the main GUI Module #############
######################################################################

class _ReferenceTable(GuiTable):
    """
    Table containing reference information. Scores and values are calculated on the fly from the main dataframe
    stored in datasets.
    """
    className = '_ReferenceTable'
    OBJECT = 'object'
    TABLE = 'table'

    def __init__(self, parent, mainWindow, moduleParent, dataFrame, **kwds):
        self.mainWindow = mainWindow
        self.dataFrameObject = None

        super().__init__(parent=parent, mainWindow=self.mainWindow, dataFrameObject=None,  # class collating table and objects and headings,
                            setLayout=True, autoResize=True, multiSelect=True,
                            enableMouseMoveEvent=False,
                            selectionCallback=self.selection,  _applyPostSort=False,
                            actionCallback=self.action, checkBoxCallback=self.actionCheckBox,  grid=(0, 0))
        self.moduleParent = moduleParent
        self.columns = ColumnClass([
            ('#', lambda row: _getValueByHeader(row, mv.Serial),  '', None, None),
            ('Reference', lambda row: _getValueByHeader(row, mv.Reference_Name), '', None, None),
            ('Reference \nTot Score', lambda row: _getValueByHeader(row, mv.Reference_Score), '', None, '%0.4f'),
            ('SpectrumHit', lambda row: _getValueByHeader(row, mv.SpectrumHit_Name), '', None, None),
            ('Sample',lambda row: _getValueByHeader(row, mv.Sample_Name), '', None, None),
            ('Matching \nConfidence', lambda row: _getValueByHeader(row, mv.Reference_MatchScore), '', None, None),
            ('Confirmed', lambda row: _getValueByHeader(row, mv.Reference_isConfirmed), '',
                        None, None),
            (mv.Reference_Pid,lambda row: _getValueByHeader(row, mv.Reference_Pid), '', None, None),
            (mv.Control_Pid, lambda row: _getValueByHeader(row, mv.Control_Pid), '', None, None),
            (mv.Target_Pid, lambda row: _getValueByHeader(row, mv.Target_Pid), '', None, None),
            ])

        self._hiddenColumns = [mv.Reference_Pid, mv.Control_Pid, mv.Target_Pid]
        self._dataFrame = dataFrame
        self.setSizePolicy(QtWidgets.QSizePolicy.MinimumExpanding, QtWidgets.QSizePolicy.Expanding)
        self.setSizeAdjustPolicy(QtWidgets.QAbstractScrollArea.AdjustIgnored)
        self.setMinimumHeight(100)
        self._selectOverride = True # otherwise very odd behaviour
        self.current = self.moduleParent.current
        # self.build(dataFrame)

    def mousePressEvent(self, event):
        if self.itemAt(event.pos()) is None:
            self.clearSelection()
            self.moduleParent._lastTablesSelections.update({LastSelectedReferences: []})
            return
        else:
            GuiTable.mousePressEvent(self, event)

    def clearSelection(self):
        self.moduleParent.matchingTable.clean()
        if self.current:
            self.current.peaks = []
        self.selectionModel().clearSelection()

    def selection(self, *args):
        if self.current:
            self.current.peaks = []
        self.moduleParent.listWidgetPair.clear()
        selectedSeries = self.getSelectedObjects()  or []
        _mainData = self.moduleParent.data
        referencePids = [sel[mv.Reference_Pid] for sel in selectedSeries]
        dfs = []
        for pid in referencePids:
            matchingData = mo._getDFforReference(_mainData, pid)
            if matchingData is not None:
                dfs.append(matchingData)
        matchingDataFrame = pd.concat(dfs)
        matchingTable = self.moduleParent.matchingTable
        matchingTable.dataFrame = matchingDataFrame
        self._displaySpectraOnSelection()
        self.moduleParent.barGraphWidget.selectLabelsByPids(referencePids)
        if self.moduleParent.topRighTabtwidget.tabText(self.moduleParent.topRighTabtwidget.currentIndex()) == OtherPlots:
            self.moduleParent.otherPlotsWidget._displayMolecules()
        self.moduleParent._lastTablesSelections.update({LastSelectedReferences: referencePids})


    def _displaySpectraOnSelection(self):
        if self.project:
            references, controls, targets = self._getSpectraFromSelection()
            spectra = []
            if self.moduleParent._displayControlSpectraCheckBox.get():
                spectra += controls
            spectra += targets
            spectra += references
            self.moduleParent._displaySpectra(spectra)

    def _getSpectraFromSelection(self):
        if self.project:
            selectedSeries = self.getSelectedObjects()  or []
            referencePids = [sel[mv.Reference_Pid] for sel in selectedSeries]
            controlPids = [sel[mv.Control_Pid] for sel in selectedSeries]
            targetPids = [sel[mv.Target_Pid] for sel in selectedSeries]
            references = mo._getObjectsByPids(self.project, referencePids)
            controls = mo._getObjectsByPids(self.project, controlPids)
            targets = mo._getObjectsByPids(self.project, targetPids)
            return references, controls, targets

    def _getSelectedReferencePids(self):
        selectedSeries = self.getSelectedObjects()
        if selectedSeries is not None:
            return [sel[mv.Reference_Pid] for sel in selectedSeries]
        return []

    def _getSelectedReferences(self):
        pids = self._getSelectedReferencePids()
        objs = mo._getObjectsByPids(self.project, pids)
        return objs

    def action(self, *args):
        MessageDialog.showNotImplementedMessage()

    def actionCheckBox(self, data):
        state = data.get('checked')
        row = data.get('object')
        referencePid = row[mv.Reference_Pid]
        df = mo.setReferenceConfirmed(self.moduleParent.data, referencePid, state)
        self.moduleParent.data = df
        self.moduleParent.updateAll(updateDeltaShift=False, updateDeltaScores=False,)

    def _addunMatchedPeaks(self):
        df = self.moduleParent.data
        columnPrefix = mv.Reference_
        referencesPeakListPids = df[mv.Reference_PeakListPid].dropna().unique()
        for pid in referencesPeakListPids:
            df = mo._addUnmatchedPeaksToDFfromPeakListPid(df, pid, self.moduleParent.project, columnPrefix)
        self.moduleParent.data = df

    def clean(self):
        self.dataFrame = pd.DataFrame()
        self.moduleParent.matchingTable.clean()

    @property
    def dataFrame(self):
        return self._dataFrame

    @dataFrame.setter
    def dataFrame(self, dataFrame):
        self._dataFrame = dataFrame
        self.build(dataFrame)
        self.moduleParent.barGraphWidget._updateBarGraph()

    def build(self, dataFrame):
        self.clear()
        self.moduleParent.matchingTable.clean()
        self.dfo = self.getDataFromFrame(table=self, df=dataFrame, colDefs=self.columns,
                                         hiddenColumns=self._hiddenColumns)
        self.setTableFromDataFrameObject(dataFrameObject=self.dfo, columnDefs=self.columns)


class _SampleTable(GuiTable):
    """
    Table containing Samples information. Scores and values are calculated on the fly from the main dataframe
    stored in datasets.
    """
    className = '_SampleTable'
    OBJECT = 'object'
    TABLE = 'table'

    def __init__(self, parent, mainWindow, moduleParent, dataFrame, **kwds):
        self.mainWindow = mainWindow
        self.dataFrameObject = None

        super().__init__(parent=parent, mainWindow=self.mainWindow, dataFrameObject=None,  # class collating table and objects and headings,
                            setLayout=True, autoResize=True, multiSelect=True,
                            enableMouseMoveEvent=False,
                            selectionCallback=self.selection,  _applyPostSort=False,
                            actionCallback=self.action, checkBoxCallback=self.actionCheckBox,  grid=(0, 0))
        self.columns = ColumnClass([
            ('#', lambda row: _getValueByHeader(row, mv.Serial),  '', None, None),
            ('Sample', lambda row: _getValueByHeader(row, mv.Sample_Name), '', None, None),
            ('SpectrumHit \n(Target spectrum)', lambda row: _getValueByHeader(row, mv.SpectrumHit_Name), '', None, None),
            ('SpectrumHit \nTot Score', lambda row: _getValueByHeader(row, mv.SpectrumHit_Score), '', None, '%0.4f'),
            ('Matching \nCondidence', lambda row: _getValueByHeader(row, mv.SpectrumHit_MatchScore), '', None, None),
            (mv.Control_Pid, lambda row: _getValueByHeader(row, mv.Control_Pid), '', None, None),
            (mv.Target_Pid, lambda row: _getValueByHeader(row, mv.Target_Pid), '', None, None),
            ])
        self.moduleParent = moduleParent

        self._hiddenColumns = [mv.Control_Pid, mv.Target_Pid]
        self._dataFrame = dataFrame
        self.setSizePolicy(QtWidgets.QSizePolicy.MinimumExpanding, QtWidgets.QSizePolicy.Expanding)
        self.setSizeAdjustPolicy(QtWidgets.QAbstractScrollArea.AdjustIgnored)
        self.setMinimumHeight(100)
        self._selectOverride = True # otherwise very odd behaviour
        self.current = self.moduleParent.current

    def mousePressEvent(self, event):
        if self.itemAt(event.pos()) is None:
            self.clearSelection()
            self.moduleParent._lastTablesSelections.update({LastSelectedTargets: []})
            return
        else:
            GuiTable.mousePressEvent(self, event)

    def clearSelection(self):
        self.moduleParent.matchingTable.clean()
        if self.current:
            self.current.peaks = []
        self.selectionModel().clearSelection()

    def _getSampleSpectraFromSelection(self):

        selectedSeries = self.getSelectedObjects()  or []
        controlPids = [sel[mv.Control_Pid] for sel in selectedSeries]
        targetPids = [sel[mv.Target_Pid] for sel in selectedSeries]
        controls = mo._getObjectsByPids(self.project, controlPids)
        targets = mo._getObjectsByPids(self.project, targetPids)
        references = [_getReferencesFromSample(spectrum) for spectrum in targets if spectrum is not None]
        references = makeIterableList(references)
        return references, controls, targets
    #
    # from ccpn.util.decorators import profile
    # @profile
    def selection(self, *args):
        if self.current:
            self.current.peaks = []
        self.moduleParent.listWidgetPair.clear()
        selectedSeries = self.getSelectedObjects() or []
        targetPids = [sel[mv.Target_Pid] for sel in selectedSeries]
        _mainData = self.moduleParent.data
        self._displaySpectraOnSelection()
        dfs = []
        for pid in targetPids:
            matchingData = mo._getDFforSpectrumPid(_mainData, pid, mv.Target_Pid)
            if matchingData is not None:
                dfs.append(matchingData)
        matchingDataFrame = pd.concat(dfs)
        matchingTable = self.moduleParent.matchingTable
        matchingTable.dataFrame = matchingDataFrame
        self.moduleParent._lastTablesSelections.update({LastSelectedTargets: targetPids})

    def _displaySpectraOnSelection(self):
        references, controls, targets = self._getSampleSpectraFromSelection()
        spectra = []
        if self.moduleParent._displayControlSpectraCheckBox.get():
            spectra += controls
        spectra += targets
        spectra += references
        self.moduleParent._displaySpectra(spectra)

    def _getSpectraFromSelection(self):
        pass

    def _getSelectedTargetPids(self):
        selectedSeries = self.getSelectedObjects()
        if selectedSeries is not None:
            return [sel[mv.Target_Pid] for sel in selectedSeries]
        return []

    def _getSelectedReferences(self):
        pass

    def action(self, *args):
        MessageDialog.showNotImplementedMessage()

    def actionCheckBox(self, data):
        state = data.get('checked')
        row = data.get('object')
        pass

    def clean(self):
        self.dataFrame = pd.DataFrame()
        self.moduleParent.matchingTable.clean()

    @property
    def dataFrame(self):
        return self._dataFrame

    @dataFrame.setter
    def dataFrame(self, dataFrame):
        self.build(dataFrame)
        self.moduleParent.barGraphWidget._updateBarGraph()

    def build(self, dataFrame):
        self.clear()
        self.moduleParent.matchingTable.clean()
        self.dfo = self.getDataFromFrame(table=self, df=dataFrame, colDefs=self.columns,
                                         hiddenColumns=self._hiddenColumns)
        self.setTableFromDataFrameObject(dataFrameObject=self.dfo, columnDefs=self.columns)

class _SingleMatchPeakTable(GuiTable):
    """
    Table containing reference/control and target single peak information.
    Scores and values are calculated on the fly from the main dataframe stored in datasets.
    """
    className = '_SingleMatchPeakTable'
    OBJECT = 'object'
    TABLE = 'table'

    def __init__(self, parent, mainWindow, moduleParent, dataFrame, **kwds):
        self.mainWindow = mainWindow
        self.dataFrameObject = None

        super().__init__(parent=parent, mainWindow=self.mainWindow, dataFrameObject=None,  # class collating table and objects and headings,
                            setLayout=True, autoResize=True, multiSelect=False,  selectionCallback=self.selection,
                            enableMouseMoveEvent=False, _applyPostSort=False,
                            actionCallback=self.action, checkBoxCallback=self.actionCheckBox,  grid=(0, 0))
        self.moduleParent = moduleParent
        self.columns = ColumnClass([
            (mv._RefPeakPosition, lambda row: _getValueByHeader(row, mv.Reference_PeakPosition), '', None, '%0.4f'),
            (mv._ControlPeakPosition, lambda row: _getValueByHeader(row, mv.Control_PeakPosition), '', None, '%0.4f'),
            (mv._TargetPeakPosition, lambda row: _getValueByHeader(row, mv.Target_PeakPosition), '', None, '%0.4f'),

            (mv._ControlPeakHeight, lambda row: _getValueByHeader(row, mv.Control_PeakHeight), '', None, '%0.4f'),
            (mv._TargetPeakHeight, lambda row: _getValueByHeader(row, mv.Target_PeakHeight), '', None, '%0.4f'),

            (mv._ControlPeakLW, lambda row: _getValueByHeader(row, mv.Control_PeakLw), '', None, '%0.4f'),
            (mv._TargetPeakLW, lambda row: _getValueByHeader(row, mv.Target_PeakLw), '', None, '%0.4f'),

            (mv._ControlPeakVolume, lambda row: _getValueByHeader(row, mv.Control_PeakVolume), '', None, '%0.4f'),
            (mv._TargetPeakVolume, lambda row: _getValueByHeader(row, mv.Target_PeakVolume), '', None, '%0.4f'),

            (mv.Score, lambda row: _getValueByHeader(row, mv.SpectrumHit_PeakScore), '', None, '%0.4f'),
            (mv._RTDeltaShift, lambda row: _getValueByHeader(row, mv.Reference_PeakDeltaShift), '', None, '%0.4f'),
            (mv._AbsRTDeltaShift, lambda row: _getValueByHeader(row, mv.Reference_PeakAbsDeltaShift), '', None, '%0.4f'),
            (mv._CTDeltaShift, lambda row: _getValueByHeader(row, mv.SpectrumHit_PeakDeltaShift), '', None, '%0.4f'),
            (mv._AbsCTDeltaShift, lambda row: _getValueByHeader(row, mv.SpectrumHit_PeakAbsDeltaShift), '', None, '%0.4f'),
            ('Matching \nConfidence', lambda row: _getValueByHeader(row, mv.Reference_PeakMatchScore), '', None, None),
            # ('Reference shifted\nover tollerance', lambda row: _getValueByHeader(row, mv.Reference_ShiftedOverTolerance), '', None, None),
            ('Reference \n colour', lambda row: _getValueByHeader(row, mv.Reference_Colour), '', None, None),
            (mv.Reference_Pid, lambda row: _getValueByHeader(row, mv.Reference_Pid), '', None, None),
            (mv.Control_Pid, lambda row: _getValueByHeader(row, mv.Control_Pid), '', None, None),
            (mv.Target_Pid, lambda row: _getValueByHeader(row, mv.Target_Pid), '', None, None),
            (mv._ID, lambda row: _getValueByHeader(row, mv._ID), '', None, None),
            ])

        self._hiddenColumns = [
            mv.Control_PeakPosition,
            mv._ControlPeakHeight, mv._TargetPeakHeight,
            mv._ControlPeakLW, mv._TargetPeakLW,
            mv._ControlPeakVolume, mv._TargetPeakVolume,
            mv._AbsRTDeltaShift, mv._AbsCTDeltaShift,mv._ID,
            mv.Control_Pid, mv.Target_Pid
            ]
        self._dataFrame = dataFrame
        # self.build(dataFrame)
        self.setSizePolicy(QtWidgets.QSizePolicy.MinimumExpanding, QtWidgets.QSizePolicy.Expanding)
        self.setSizeAdjustPolicy(QtWidgets.QAbstractScrollArea.AdjustIgnored)
        self.setMinimumHeight(100)
        self._selectOverride = True
        self._lastMark = None

    def selection(self, *args):
        if self.moduleParent.project:
            selectedSeries = self.getSelectedObjects() or []
            _mainData = self.moduleParent.data
            _mainData.set_index(_mainData[mv._ID], inplace=True, drop=False)
            _ids = list(set([sel[mv._ID] for sel in selectedSeries]))
            self.moduleParent.listWidgetPair.clear()
            for index in _ids:
                row = _mainData.getRowByIndex(index)
                referencePeakPid = row[mv.Reference_PeakPid]
                controlPeakPid = row[mv.Control_PeakPid]
                targetPeakPid = row[mv.Target_PeakPid]
                pids = [referencePeakPid, controlPeakPid, targetPeakPid]
                ll = [x for x in pids if type(x) != float or not isnan(x)] # need to remove first the np.NAN which is a float and not a None type and crashes if there are str!!
                pids = [x for x in ll if x is not None ]
                peaks = [self.moduleParent.project.getByPid(x) for x in pids]
                self.moduleParent.listWidgetPair._addPeaksToList(self.moduleParent.listWidgetPair.leftList, peaks)
                self.moduleParent.listWidgetPair.leftList.selectItems([x.pid for x in peaks if x is not None])
                mode = self.moduleParent.tableModeRadioButtons.getSelectedText()
                if mode == Samples:
                    usePeak = self.moduleParent.project.getByPid(targetPeakPid)
                else:
                    usePeak  = self.moduleParent.project.getByPid(referencePeakPid)
                self._navigateToPeakPositionInStrips(usePeak)
                if self.moduleParent.addMarOnSelectionCheckBox.get():
                    self._addMarkAtPeakPosition(usePeak)
                 # allow only one selection for the moment
                # is it selecting from sample or reference tables:
                mode = self.moduleParent.tableModeRadioButtons.getSelectedText()
                if mode == Samples:
                    self.moduleParent._lastTablesSelections.update({LastSelectedTargetSingleMatchIDs: [index]})
                else:
                    self.moduleParent._lastTablesSelections.update({LastSelectedReferenceSingleMatchIDs: [index]})
                break

    def _getSelectedIDs(self):
        selectedSeries = self.getSelectedObjects()
        if selectedSeries is not None:
            return [sel[mv._ID] for sel in selectedSeries]
        return []


    def _addMarkAtPeakPosition(self, peak):
        if self._lastMark and not self._lastMark.isDeleted:
            self._lastMark.delete()
        with notificationEchoBlocking():
            if isinstance(peak, Peak):
                c = peak.peakList.spectrum.sliceColour
                self._lastMark = self.moduleParent.project.newMark(colour=c,
                                                               positions=peak.position,
                                                               axisCodes=peak.axisCodes,
                                                               style='simple',
                                                               units=(),
                                                               labels=(peak.peakList.spectrum.name,))

    def _navigateToPeakPositionInStrips(self, peak):
        strips = self.moduleParent._getStrips()
        for strip in strips:
            if strip:
                self.moduleParent._navigateToPeakPosition(strip, peak)

    def clean(self):
        self.dataFrame = pd.DataFrame()
        self.moduleParent.listWidgetPair.clear()

    def action(self, *args):
        MessageDialog.showNotImplementedMessage()

    def actionCheckBox(self, *args):
        MessageDialog.showNotImplementedMessage()

    def _resetLastSelections(self):
        mode = self.moduleParent.tableModeRadioButtons.getSelectedText()
        if mode == Samples:
            self.moduleParent._lastTablesSelections.update({LastSelectedTargetSingleMatchIDs: []})
        else:
            self.moduleParent._lastTablesSelections.update({LastSelectedReferenceSingleMatchIDs: []})

    def mousePressEvent(self, event):
        if self.itemAt(event.pos()) is None:
            self.clearSelection()
            return
        else:
            GuiTable.mousePressEvent(self, event)

    def clearSelection(self):
        self.moduleParent.listWidgetPair.clear()
        self.selectionModel().clearSelection()
        if self.current:
            self.current.peaks = []
        self._resetLastSelections()

    def getSelectedIDs(self):
        selectedSeries = self.getSelectedObjects() or []
        _mainData = self.moduleParent.data
        _ids = [sel[mv._ID] for sel in selectedSeries]
        _mainData.set_index(_mainData[mv._ID], inplace=True, drop=False)
        return _ids

    def removeSelectedRows(self):
        '''
        remove all matches from the row(s)
        '''
        _ids = self.getSelectedIDs()
        _mainData = self.moduleParent.data
        _mainData.set_index(_mainData[mv._ID], inplace=True, drop=False)
        _mainData = _mainData.drop(index = _ids)
        self.moduleParent.data = _mainData
        self.moduleParent.updateAll(updateDeltaShift=False, updateDeltaScores=False)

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
        if not dataFrame.empty:
            _colourTableByValue(self, dataFrame[mv.Reference_Colour], removeValueFromTable=True)

class _ListWidgetPair(Widget):
    """
    Define a pair of listWidgets such that information can be cpoied from one side
    to the other and vise-versa
    """

    def __init__(self, parent, moduleParent, **kwds):
        """
        """
        Widget.__init__(self, parent, setLayout = True, **kwds)
        self.moduleParent = moduleParent
        self.leftLabel = Label(self, 'Matching peaks', grid= (0, 0))
        self.rightLabel = Label(self, 'Current peaks', grid=(0, 1))
        self.leftList = ListWidget(self, multiSelect=True, acceptDrops=True, sortOnDrop=False,
                                   allowDuplicates=False, callback=self._leftSelection, grid=(1, 0),)
        self.rightList = ListWidget(self, multiSelect=False, contextMenu=True, acceptDrops=False, sortOnDrop=False,
                                    grid=(1, 1),)

        # set the drop source
        self.leftList.dropSource = self.rightList
        self.leftList.dropped.connect(self._itemDroppedOnLeft)
        self.leftList.itemSelectionChanged.connect(self._leftSelection)
        self.leftList.setSelectContextMenu()
        self.rightList.setSelectContextMenu()
        self.leftList.setContextMenu(self._leftContextMenu)
        self.rightList.setContextMenu(self._rightContextMenu)
        self.current = moduleParent.current
    
    def _addPeaksToList(self, listWidget, peaks, headerMsg=None):
        listWidget.clear()
        if headerMsg:
            self._addHeader(listWidget,_DragAndDropOnto)

        d = defaultdict(list)
        groups = []
        for peak in peaks:
            if peak is not None:
                sgs = peak.peakList.spectrum.spectrumGroups
                if len(sgs)>0:
                    groups.append((sgs[0].name, peak.pid))
        for k, v in groups:
            d[k].append(v)
        for k, v in d.items():
            header = QtWidgets.QListWidgetItem(k)
            header.setFlags(QtCore.Qt.NoItemFlags)
            listWidget.addItem(header)
            for p in v:
                listWidget.addItem(p)

    def _addHeader(self, listWidget, msg):
        header = QtWidgets.QListWidgetItem(msg)
        header.setFlags(QtCore.Qt.NoItemFlags)
        listWidget.addItem(header)

    def _itemDroppedOnLeft(self, data):
        cancel = 'Cancel'
        onleftTexts = self.leftList.getTexts()
        droppedPeakPid = None
        if len(data)>0:
            source = data[0].get('source')
            if isinstance(source, ListWidget):
                rls = self.rightList.getSelectedTexts()
                if len(rls)>0:
                    droppedPeakPid = rls[-1]
                    # droppedPeak = self.moduleParent.project.getByPid(rtext)
        self.leftList._removeDuplicate()
        prefix_ = MessageDialog.showMulti(title='Dropping %s'%droppedPeakPid,
                                          message='Drop in the category: '
                                          , texts=[mv.Reference_, mv.Control_, mv.Target_, cancel])
        if prefix_ == cancel :
            return

        selectedMatchingSeries = self.moduleParent.matchingTable.getSelectedObjects()
        if selectedMatchingSeries:
            if len(selectedMatchingSeries)>0:
                selectedRow = selectedMatchingSeries[0]
                _ID = selectedRow[mv._ID]

                newData = mo.replacePeak(df=self.moduleParent.data, index=_ID, newPeakPid=droppedPeakPid,
                                    project=self.moduleParent.project, columnPrefix=prefix_)

                self.moduleParent.data = newData
                self.moduleParent.updateAll()

    def _leftContextMenu(self):
        contextMenu = Menu('', self, isFloatWidget=True)
        contextMenu.addItem("Remove selected", callback=self._removeSelected)
        contextMenu.addItem("Remove all", callback=self._removeAll)
        return contextMenu

    def _rightContextMenu(self):
        contextMenu = Menu('', self, isFloatWidget=True)
        contextMenu.addItem("Find Matches in tables", callback=self._selectMatching)
        return contextMenu

    def _selectMatching(self):
        MessageDialog.showNotImplementedMessage()

    def _removeSelected(self):
        '''
        remove selected item from matches
        '''
        pids = self.leftList.getSelectedTexts()

        for pid in pids:
            selectedSeries = self.moduleParent.matchingTable.getSelectedObjects()
            if selectedSeries is not None:
                _mainData = self.moduleParent.data
                _ids = [sel[mv._ID] for sel in selectedSeries]
                _mainData.set_index(_mainData[mv._ID], inplace=True, drop=False)
                for index in _ids:
                    row = _mainData.getRowByIndex(index)
                    columns = od([(mv.Reference_, mv.Reference_PeakPid),
                               (mv.Target_, mv.Target_PeakPid),
                               (mv.Control_, mv.Control_PeakPid)])
                    for prefix, columnName in columns.items():
                        if row[columnName] == pid:
                            newData = mo.replacePeak(df=self.moduleParent.data, index=index, newPeakPid=None,
                                                  project=self.moduleParent.project, columnPrefix=prefix)
                            self.moduleParent.data = newData
                            break
                    break
        self.moduleParent.updateAll()

    def _leftSelection(self):
        pids =  self.leftList.getSelectedTexts()
        peaks = [self.moduleParent.project.getByPid(x) for x in pids]
        if self.current:
            self.current.peaks = peaks

    def _removeAll(self):
        self.leftList.clear()
        self.moduleParent.matchingTable.removeSelectedRows()

    def clear(self):
        self.leftList.clear()
        self.rightList.clear()
        self._addHeader(self.rightList, _SelectPeaksToAdd)
        self._addHeader(self.leftList, _SelectMatchesToAdd)

class _HitBarGraphWidget(bg.BarGraphWidget):

    def __init__(self, parent, application, moduleParent, leftLabel='',bottomLabel='', **kwds):
        super().__init__(parent, application=application, **kwds)
        BarGraph.mouseClickEvent = self._barGraphClickEvent
        self.moduleParent = moduleParent
        self.project =  self.moduleParent.project
        self.setViewBoxLimits(0, None, 0, None)
        self.xLine.setPos(DefaultThreshould)
        self.xLine.sigPositionChangeFinished.connect(self._threshouldLineMoved)
        self.customViewBox.mouseClickEvent = self._mouseClickEventHBG
        self.customViewBox.selectAboveThreshold = self._selectAboveThreshold
        self.plotWidget.plotItem.getAxis('bottom').setPen(GridPen)
        self.plotWidget.plotItem.getAxis('left').setPen(GridPen)
        self.plotWidget.plotItem.getAxis('bottom').tickFont = GridFont
        self.plotWidget.plotItem.getAxis('left').tickFont = GridFont
        self.plotWidget.plotItem.setLabel('bottom', bottomLabel)
        self.plotWidget.plotItem.setLabel('left', leftLabel)
        self.customViewBox.itemsSelected.connect(self.onItemsSelected)

    def _updateDataValues(self, threshold=None):
        if not threshold:
            threshold = self.xLine.pos().y()
        df = self.moduleParent.hitTable.dataFrame
        dd = self._dataDict

        if not df.empty:
            if self.project:
                aboveCond = (df[mv.Reference_Score] > threshold) & (df[mv.Reference_isConfirmed] == True)
                belowCond = (df[mv.Reference_Score] < threshold) & (df[mv.Reference_isConfirmed] == True)
                notConfirmedCond = df[mv.Reference_isConfirmed] == False
                allAboveCond = df[mv.Reference_Score] > threshold
                pidsAllAboveThr = (df[mv.Reference_Pid][allAboveCond]).values
                pidsAboveThr = (df[mv.Reference_Pid][aboveCond]).values
                pidsBelowThr = (df[mv.Reference_Pid][belowCond]).values
                pidsNotConfirm = (df[mv.Reference_Pid][notConfirmedCond]).values
                dd.update({bg.AboveObjects : mo._getObjectsByPids(self.project, pidsAboveThr)})
                dd.update({bg.AllAboveObjects: mo._getObjectsByPids(self.project, pidsAllAboveThr)})
                dd.update({bg.BelowObjects : mo._getObjectsByPids(self.project, pidsBelowThr)})
                dd.update({bg.DisappearedObjects :  mo._getObjectsByPids(self.project, pidsNotConfirm)})
                dd.update({bg.AboveY : (df[mv.Reference_Score][aboveCond]).values})
                dd.update({bg.BelowY : (df[mv.Reference_Score][belowCond]).values})
                dd.update({bg.DisappearedY : (df[mv.Reference_Score][notConfirmedCond]).values})
                dd.update({bg.AboveX : (df[mv.Serial][aboveCond]).values})
                dd.update({bg.BelowX : (df[mv.Serial][belowCond]).values})
                dd.update({bg.DisappearedX : (df[mv.Serial][notConfirmedCond]).values})
                dd.update({bg.AboveBrush : Colours.get(self.moduleParent.aboveThresholdColourBox.getText())})
                dd.update({bg.BelowBrush :  Colours.get(self.moduleParent.belowThresholdColourBox.getText())})
                dd.update({bg.DisappearedBrush: Colours.get(self.moduleParent.notConfirmedThresholdColourBox.getText())})
                dd.update({bg.DrawLabels: False})
        return dd

    def _threshouldLineMoved(self):
        self._updateBarGraph()

    def _changeThresholdLineColour(self, value):
        colour = Colours.get(value)
        pen = pg.functions.mkPen(hexToRgb(colour), width=0.5, style=QtCore.Qt.SolidLine)
        self.xLine.setPen(pen)

    def _setBarGraphDefaultThreshold(self):
        sigma = self.moduleParent.defaultThresholdSpinBox.get()
        v = mo._getReferenceScoreThreshold(self.moduleParent.hitTable.dataFrame, sigma)
        if v is None:
            v = DefaultThreshould
        self.moduleParent.thresholdSpinBox.set(v)

    def _updateThresholdLineValue(self, value):
        self.xLine.setPos(value)
        self._updateBarGraph()

    def _updateBarGraph(self, *args):
        dd = self._updateDataValues()
        self._lineMoved(**dd)

    def _selectAboveThreshold(self):
        dd = self._updateDataValues()
        allAboveObjects = dd.get(bg.AllAboveObjects)
        self.onItemsSelected(data = allAboveObjects)

    def selectLabelsByPids(self, pids, clearSelection=True):
        if clearSelection:
            self.customViewBox.clearSelection()
        self.customViewBox._selectLabelsByTexts(pids)

    def onItemsSelected(self, data):
        pids = [o.pid for o in data]
        self.customViewBox._selectLabelsByTexts(pids)
        hitTable = self.moduleParent.hitTable
        tableSelected = hitTable.getSelectedObjects() or []
        selectedTablePids = [sel[mv.Reference_Pid] for sel in tableSelected]
        self.moduleParent.tableModeRadioButtons.set(References)
        _selectRowsOnTable(hitTable, values=selectedTablePids+pids, doCallback=True, scrollToSelection=True)

    def _addMenuItems(self):
        menu = self.customViewBox._getContextMenu()
        self.customViewBox.labelsAction.setChecked(False)
        self.customViewBox.labelsAction.setEnabled(False)
        self.customViewBox.showAboveThresholdAction.setEnabled(False)
        if menu:
            lastAction= menu.actions()[-1]
            ca = menu.addAction('Confirm All Above Threshold', self._confirmAllAboveThreshold)
            cs = menu.addAction('Confirm selected', self._confirmSelected)
            ua = menu.addAction('Un-Confirm All', self._unconfirmAllCallback)
            menu.insertActions(lastAction, [ca,cs,ua])
            menu.addSeparator()
        return menu

    def _raiseContextMenu(self, ev):
        menu = self._addMenuItems()
        menu.exec_(ev.screenPos().toPoint())

    def _confirmSelected(self):
        hitTable = self.moduleParent.hitTable
        df = self.moduleParent.data
        tableSelected = hitTable.getSelectedObjects() or []
        selectedTablePids = [sel[mv.Reference_Pid] for sel in tableSelected]
        for pid in selectedTablePids:
            df = mo.setReferenceConfirmed(df, pid, True)
        self.moduleParent.data = df
        self.moduleParent.updateAll(updateDeltaShift=False, updateDeltaScores=False)

    def _unconfirmAllCallback(self):
        df = self.moduleParent.data
        pids = self.moduleParent.hitTable.dataFrame[mv.Reference_Pid]
        for pid in pids:
            df = mo.setReferenceConfirmed(df, pid, False)
        self.moduleParent.data = df
        self.moduleParent.updateAll(updateDeltaShift=False, updateDeltaScores=False)

    def _confirmAllAboveThreshold(self):
        dd = self._updateDataValues()
        allAboveObjects = dd.get(bg.AllAboveObjects)
        pids = [o.pid for o in allAboveObjects]
        df = self.moduleParent.data
        for pid in pids:
            df = mo.setReferenceConfirmed(df, pid, True)
        self.moduleParent.data = df
        self.moduleParent.updateAll(updateDeltaShift=False, updateDeltaScores=False)

    def _mouseClickEventHBG(self, event):
        if event.button() == QtCore.Qt.RightButton:
            self._raiseContextMenu(event)
            self.customViewBox._resetBoxes()
            event.accept()

        elif event.button() == QtCore.Qt.LeftButton:
            self.customViewBox._resetBoxes()
            self.moduleParent.hitTable.clearSelection()
            event.accept()

    def _barGraphClickEvent(self, event):

        position = int(event.pos().x())
        hitTable = self.moduleParent.hitTable
        df = hitTable.dataFrame
        referencesPids = df[mv.Reference_Pid][df[mv.Serial] == position]
        tableSelected = hitTable.getSelectedObjects() or []
        selectedTablePids = [sel[mv.Reference_Pid] for sel in tableSelected]
        if len(referencesPids)>0:
            if leftMouse(event):
                self.moduleParent.tableModeRadioButtons.set(References)
                _selectRowsOnTable(self.moduleParent.hitTable, referencesPids,  doCallback=True, scrollToSelection=True)
                event.accept()
            elif controlLeftMouse(event):
                # Control-left-click;  add to selection
                values = list(referencesPids.values)+ list(selectedTablePids)
                self.moduleParent.tableModeRadioButtons.set(References)
                _selectRowsOnTable(hitTable, values=values,
                                   doCallback=True, scrollToSelection=True)
                event.accept()
            else:
                event.ignore()

    def _clear(self):
        self._dataDict.clear()
        self._updateBarGraph()

class _ExtraPlots(Widget):
    """
    """
    def __init__(self, parent, moduleParent, **kwds):
        """
        """
        Widget.__init__(self, parent, setLayout = True, **kwds)
        self.moduleParent = moduleParent
        self.leftFrame = Frame(self, setLayout=True, grid=(0,0))
        self.rightFrame = Frame(self, setLayout=True, grid=(0,1))
        self.otherPlotsLabel = Label(self.leftFrame, 'Density plots', grid=(0,0))
        self.otherPlotsButtonList = ButtonList(self.leftFrame,
                                               texts=['Total Scores',
                                                      'Reference/Target Delta shifts',
                                                      'Control/Target Delta shifts',
                                                      'Peaks S/N',
                                                      'Custom...'],
                                               callbacks=[None,
                                                      None,
                                                      None,
                                                      None,
                                                      None],
                                               direction = 'v',
                                               setMinimumWidth=False,
                                               grid=(1,0)
                                               )
        self.otherPlotsButtonList.setEnabled(False)
        self.leftFrame.getLayout().setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignTop)
        self.referenceText = 'Molecular Viewer'
        self.substanceDetailsLabel = Label(self.rightFrame, text=self.referenceText, grid=(0, 0))
        self.compoundFrame = Frame(self.rightFrame, setLayout=True, grid=(1, 0))
        self.scrollArea = ScrollArea(self, setLayout=True, grid=(0, 1))
        self.scrollArea.setWidgetResizable(True)
        self.scrollArea.setWidget(self.rightFrame)
        self.rightFrame.getLayout().setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignTop)

    def _displayMolecules(self, references=None):
        '''  displays the molecules on compoundViewers '''
        if self.moduleParent.project:
            if references is None:
                references = self.moduleParent.hitTable._getSelectedReferences()
            if len(references)>0:
                self._deleteMoleculeViewers()
                for i, spectrum in enumerate(references):
                    if spectrum.referenceSubstance is not None:
                        smiles = spectrum.referenceSubstance.smiles
                        if smiles is not None:
                            w = Widget(self.compoundFrame, grid=(i+1, 0) , setLayout=True)
                            l = Label(w, text=spectrum.name, grid=(0, 0))
                            c = CompoundView(w, smiles=smiles, preferences=self.moduleParent.preferences, grid=(1, 0))
                            # c.setMaximumWidth(180)
                            c.resetView()

    def _deleteMoleculeViewers(self):
        ''' '''
        layout = self.compoundFrame.getLayout()
        items = [layout.itemAt(i) for i in range(layout.count())]
        if len(items) > 0:
            for item in items:
                item.widget().deleteLater()

    def _showMoleculeOnViewer(self, substance):
        ''' Documentation '''

        if substance is not None:
            if substance.smiles is not None:
                smiles = substance.smiles
                self.compoundView.setSmiles(smiles)

class _NotifierHandler():

    _notifiers = {}

    def __init__(self, guiModule, *args, **kwargs):
        self.guiModule = guiModule
        self._setupNotifiers(guiModule)

    @staticmethod
    def _setupNotifiers(gm):

        _NotifierHandler._notifiers.update({
            'onCurrentPeak': Notifier(gm.current,
                                      [Notifier.CURRENT],
                                      targetName=Peak._currentAttributeName,
                                      callback=partial(_NotifierHandler._onCurrentPeak, gm),
                                      onceOnly=True),

            'onDeletePeak': Notifier(gm.project,
                                     [Notifier.DELETE],
                                     targetName=Peak.className,
                                     callback=partial(_NotifierHandler._peakDeleted, gm),
                                     onceOnly=True),

            'onCreatePeak': Notifier(gm.project,
                                     [Notifier.CREATE],
                                     targetName=Peak.className,
                                     callback=partial(_NotifierHandler._peakCreated, gm),
                                     onceOnly=True),

            'onChangePeak': Notifier(gm.project,
                                     [Notifier.CHANGE],
                                     targetName=Peak.className,
                                     callback=partial(_NotifierHandler._peakChanged, gm),
                                     onceOnly=True),

            'onCreateDataset': Notifier(gm.project,
                                     [Notifier.CREATE],
                                     targetName=DataSet.className,
                                     callback=partial(_NotifierHandler._datasetCreated, gm),
                                     onceOnly=True),

            'onDeleteDataset': Notifier(gm.project,
                                        [Notifier.DELETE],
                                        targetName=DataSet.className,
                                        callback=partial(_NotifierHandler._datasetDeleted, gm),
                                        )
        })

    @staticmethod
    def _unRegisterNotifiers():
        for k,v in _NotifierHandler._notifiers.items():
            if v is not None:
                v.unRegister()

    #### PEAKS ####
    @staticmethod
    def _onCurrentPeak(guiModule, data):
        peaks = guiModule.current.peaks
        peaks = [x for x in peaks if x is not None]
        if len(peaks)>0:
            guiModule.listWidgetPair._addPeaksToList(guiModule.listWidgetPair.rightList, peaks, _DragAndDropOnto)
            guiModule.listWidgetPair.leftList.selectItems([x.pid for x in peaks])
        else:
            guiModule.listWidgetPair.leftList.clearSelection()
            guiModule.listWidgetPair.rightList.clear()
            guiModule.listWidgetPair._addHeader(guiModule.listWidgetPair.rightList, _SelectPeaksToAdd)
    
    @staticmethod
    def _peakChanged(guiModule, data):
        peak = data[Notifier.OBJECT]
        if guiModule.updatesOnPeakChanged:
            if peak and not peak.isDeleted and mo._pidIsInDf(guiModule.data, peak.pid):
                df = mo._updatePeakOnDF(guiModule.data, peak.pid, guiModule.project, recalculateDeltaShifts=True)
                guiModule.data = df
                # guiModule.updateAll(updateDeltaShift=False, updateDeltaScores=True,)
        else:
            guiModule._peaksChangedQueue.add(peak)
            guiModule._setIconUpdatesDetected()

    @staticmethod
    def _applyChangesToQueue(guiModule):
        peaks = guiModule._peaksChangedQueue
        df = None
        for peak in peaks:
            if peak.isDeleted:
                pid = peak.pid.strip('-Deleted')
                if mo._pidIsInDf(guiModule.data, pid):
                    df = mo._updatePeakOnDF(guiModule.data, pid, guiModule.project, deletePeak=True, recalculateDeltaShifts=False)
            else:
                if peak and not peak.isDeleted and mo._pidIsInDf(guiModule.data, peak.pid):
                    df = mo._updatePeakOnDF(guiModule.data, peak.pid, guiModule.project, recalculateDeltaShifts=False)
        if df is not None:
            guiModule.hitAnalysis.data = df
            mo._updateDataFrameinDataSet(guiModule._dataSet, df)  # update dataset objec
            guiModule.hitAnalysis.updateDeltaShifts()
            guiModule.hitAnalysis.updateDeltaScores()

    @staticmethod
    def _peakDeleted(guiModule, data):
        '''
        TODO remove peak in any places from the main dataset
        check if the peak belongs to any of the peaklists in the dataframe
        '''
        peak = data[Notifier.OBJECT]
        if guiModule.updatesOnPeakChanged:
            if peak and not peak.isDeleted and mo._pidIsInDf(guiModule.data, peak.pid):
                df = mo._updatePeakOnDF(guiModule.data, peak.pid, guiModule.project, deletePeak=True,
                                        recalculateDeltaShifts=True)
                guiModule.data = df
                guiModule.updateAll(updateDeltaShift=False, updateDeltaScores=True)
        else:
            guiModule._peaksChangedQueue.add(peak)
            guiModule._setIconUpdatesDetected()

    @staticmethod
    def _peakCreated(guiModule, data):
        '''
        TODO add a row in the main dataset
        check if the peak belongs to any of the peaklists in the dataframe
        '''
        getLogger().warn('_peakCreated notifier not implemeted')

    #### DATASETS ####
    @staticmethod
    def _datasetCreated(guiModule, data):
        guiModule._updateDataSetPulldown()

    @staticmethod
    def _datasetDeleted(guiModule, data):
        '''
        
        '''
        deletedDataSet = data['object']
        selectedDataSet = guiModule._datasetsListPulldown.get()
        if deletedDataSet == selectedDataSet:
            guiModule._cleanData()
        datasets = [x for x in mo._getScreeningDataSets(guiModule.project) if x != deletedDataSet]
        guiModule._updateDataSetPulldown(datasets, selectedDataSet)

    #### SPECTRUM ####
    @staticmethod
    def _spectrumChanged(guiModule, data):
        '''
        TODO change spectrum property. This is dangerous one because we can't specify what has changed,
        therefore difficult to say what we need to replace in the gui/dataframe
        '''
        getLogger().warn('_spectrumChanged notifier not implemented')





if __name__ == '__main__':
    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea
    app = TestApplication()
    win = QtWidgets.QMainWindow()
    moduleArea = CcpnModuleArea(mainWindow=None, )
    m = HitsAnalysisGuiModule(mainWindow=None)

    def _rowValues(data, row):
        ix = row[mv._ID]
        data.loc[ix, mv.Reference_PeakPosition] = 1.5
        data.loc[ix, mv.Reference_PeakHeight] = 100
        data.loc[ix, mv.Reference_PeakVolume] = 1000
        data.loc[ix, mv.Reference_PeakLw] = 0.5
        data.loc[ix, mv.Reference_PeakIsConfirmed] = False
        data.loc[ix, mv.Target_PeakPosition] = 1.5
        data.loc[ix, mv.Target_PeakHeight] = 1800
        data.loc[ix, mv.Target_PeakVolume] = 750
        data.loc[ix, mv.Target_PeakLw] = 0.7
        data.loc[ix, mv.Control_PeakPosition] = 1.55
        data.loc[ix, mv.Control_PeakHeight] = 1200
        data.loc[ix, mv.Control_PeakVolume] = 950
        data.loc[ix, mv.Control_PeakLw] = 0.5
        data.loc[ix, mv.Reference_PeakPid] = 'Reference_PeakPid0'
        data.loc[ix, mv.Control_PeakPid] = 'Control_PeakPid'
        data.loc[ix, mv.Target_PeakPid] = 'Target_PeakPid'
        data.loc[ix, mv.Reference_PeakListPid] = 'Reference_PeakListPid'
        data.loc[ix, mv.Reference_Pid] = 'Reference_Pid'
        data.loc[ix, mv.Control_Pid] = 'Control_Pid'
        data.loc[ix, mv.Target_Pid] = 'Target_Pid'
        data.loc[ix, mv.Target_PeakListPid] = 'Target_PeakListPid'
        data.loc[ix, mv.Control_PeakListPid] = 'Control_PeakListPid'
        data.loc[ix, mv.Sample_Name] = 'Sample_Name'
        data.loc[ix, mv.SpectrumHit_Name] = 'SpectrumHit_Name'
        data.loc[ix, mv.ExperimentType_Name] = 'ExperimentType_Name'
        data.loc[ix, mv.SpectrumHit_Score] = 'SpectrumHit_Score'
        data.loc[ix, mv.Reference_Colour] = '#000000'
        data.loc[ix, mv.Control_Colour] = '#000000'
        data.loc[ix, mv.Target_Colour] = '#000000'

    data = mo._getMockPeakMatches1D()
    data, row = data.newRow()
    _rowValues(data, row)
    # m.hitAnalysis
    m.data = data
    v1, v2  = data[mv.Control_PeakHeight], data[mv.Target_PeakHeight]
    # print('SimpleRatio:',pa.SimpleRatio.calculate(v1, v2))
    # print('W',pa.WLOGSYFactor.calculate(v1, v2))
    # print('RelativeDifference', pa.RelativeDifference.calculate(v1, v2))


    m.hitAnalysis.updateDeltaShifts()
    m.hitAnalysis.updateDeltaScores()
    moduleArea.addModule(m)
    win.setCentralWidget(moduleArea)
    win.resize(1000, 500)
    win.show()
    app.start()
