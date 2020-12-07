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
from functools import partial
from ccpn.util.Logging import getLogger
from ccpn.core.Peak import Peak
from ccpn.core.DataSet import DataSet
from ccpn.core.lib.Notifiers import Notifier
from ccpn.core.lib.ContextManagers import notificationEchoBlocking
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.Classifier import ClassifiersNames
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingVariables as mv
import ccpn.AnalysisScreen.lib.experimentAnalysis.PeakAnalysis as pa
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchesObjects as mo
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.HitAnalysisBase import HitsAnalysis

######## gui/ui imports ########
from PyQt5 import QtCore, QtWidgets
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.LineEdit import LineEdit
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.CompoundWidgets import ListCompoundWidget, ScientificSpinBoxCompoundWidget
from ccpn.ui.gui.widgets.Frame import Frame, ScrollableFrame
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons, EditableRadioButtons
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.HLine import HLine
from ccpn.ui.gui.widgets.GuiTable import _selectRowsOnTable
from ccpn.ui.gui.widgets.Splitter import Splitter
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.Tabs import Tabs
from ccpn.ui.gui.widgets.Widget import Widget
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets import MessageDialog
import ccpn.ui.gui.guiSettings as gs
import ccpn.AnalysisScreen.gui.widgets.HitAnalyisWidgets as _haWidgets

LASTDISPLAY = 'Last Opened'
NEW = '<New Item...>'
EmptySpace = '< >'
DefaultSigmaThreshould = 3
BackgroundColour = gs.getColours()[gs.CCPNGLWIDGET_HEXBACKGROUND]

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
        self._dataSet = None
        self._data = None
        self._samplesData = None
        self._referencesData = None
        self._createMainWidgets()
        self._createSettingsWidgets()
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

    def updateAll(self, updateDeltaShift=True, updateDeltaScores=True, updateDisplacementScores=True, *args, **kwargs):
        """ Update all widgets in the module. Also called by notifiers"""
        if self.data is not None:
            if not self._updateSilent:
                if updateDeltaShift:
                    self.hitAnalysis.updateDeltaShifts()
                if updateDeltaScores:
                    self.hitAnalysis.updateSignalChangeScores()
                if updateDisplacementScores:
                    self.hitAnalysis.updateDisplacementScores()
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
            if self.current:
                peaks = self.current.peaks
        if not peaks:
            MessageDialog.showWarning(*_haWidgets.AddPeaksWarning)
        else:
            data = self.hitAnalysis.addNewMatches(peaks)
            self.data = data


    #################################################################
    #####################      Widgets    ###########################
    #################################################################

    def _createMainWidgets(self):
        self._lastTablesSelections = {_haWidgets.LastSelectedReferences: [],
                                      _haWidgets.LastSelectedTargets: [],
                                      _haWidgets.LastSelectedReferenceSingleMatchIDs: [],
                                      _haWidgets.LastSelectedTargetSingleMatchIDs: []}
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
        self.topRighTabtwidget.addTab(self.tabThreeFrame, _haWidgets.OtherPlots)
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
        self.vBarTableSplitter.addWidget(self.hPlotsTableSplitter) # must keep this order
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
        self.settingsTabWidget.addTab(self.settingsGuiFrame, 'Appearance')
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
                                                  texts=[_haWidgets.References, _haWidgets.Samples],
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
        self.hitTable = _haWidgets._ReferenceTable(self.topLeftSubFrameTable, mainWindow=self.mainWindow,
                                        dataFrame=pd.DataFrame(), moduleParent =self, grid=(0, 0))
        self.sampleTable = _haWidgets._SampleTable(self.topLeftSubFrameTable, mainWindow=self.mainWindow,
                                        dataFrame=pd.DataFrame(), moduleParent=self, grid=(0, 0))
        self._setupPlotWidgets()
        self.bottomLeftSubFrame = Frame(self.bottomLeftFrame, setLayout=True, grid=(0, 0))
        self.bottomLeftSubFrameTable = Frame(self.bottomLeftFrame, setLayout=True, grid=(1, 0))
        self.matchingTableLabel = Label(self.bottomLeftSubFrame, text='Single scores', vAlign='t', grid=(0, 0))
        self.matchingTable = _haWidgets._SingleMatchPeakTable(self.bottomLeftSubFrameTable, mainWindow=self.mainWindow,
                                                   dataFrame=pd.DataFrame(), moduleParent=self, grid=(0, 0))
        self._selectDefaultFirstRow = True  # select the first row on matching table as default
        self.matchingTableButtons = ButtonList(self.bottomRightFrame, texts=['Remove row', 'New from current'],
                                         tipTexts=['Remove matches from selected row',
                                                   'Add new matches from selected peaks'],
                                         callbacks=[self.matchingTable.removeSelectedRows, self._addNewMatches, ],
                                         grid=(1,0))
        self.listWidgetPair = _haWidgets._ListWidgetPair(self.bottomRightFrame, moduleParent=self, grid=(0, 0))
        self._displayTableByMode()

    def _setupPlotWidgets(self):

        self.hitScatterPlot = _haWidgets._HitScatterPlot(parent=self.tabOneFrame, moduleParent=self,
                                                         application=self.application,
                                                         dataFrame=pd.DataFrame(), grid=(0, 0))

        self.sampleGraphWidget = _haWidgets._HitBarGraphWidget(self.tabTwoFrame, application=self.application, moduleParent=self,
                                                    backgroundColour=BackgroundColour,
                                                    leftLabel='Sample Score', bottomLabel='Sample #', grid=(0, 0))
        self.otherPlotsWidget = _haWidgets._ExtraPlots(self.tabThreeFrame, moduleParent=self, grid=(0, 0))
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
        ## tables
        # toggle peaks table

        ## Plots
        self.plotLimitsXLabel = Label(pw, 'Apply Zoom limit to X axis', grid=(row, 0))
        self.plotLimitXsCheckBox = CheckBox(pw, checked=True, grid=(row, 1))
        row += 1
        self.plotLimitsYLabel = Label(pw, 'Apply Zoom limit to Y axis', grid=(row, 0))
        self.plotLimitYsCheckBox = CheckBox(pw, checked=True, grid=(row, 1))
        row += 1
        self.plotLimitsPercentLabel = Label(pw, 'Extra Zoom limits (%)', grid=(row, 0))
        self.plotLimitsPercentBox = DoubleSpinbox(pw, value=10, min=1, max=100, grid=(row, 1))
        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15)  # colour=getColours()[DIVIDER],
        row += 1
        self.RoiLabel = Label(pw, 'Roi Limits', grid=(row, 0))
        self.roiLimits = _haWidgets._ROILimits(pw, moduleParent=self, grid=(row, 1))
        self.hitScatterPlot.roiItem.sigRegionChangeFinished.connect(self.roiLimits._roiMovedCallback)
        row += 1

        # roi colour
        # flags?
        # points size
        # point shape
        # point colour

        # self.aboveThresholdColourLabel = Label(pw, text='Scores above threshold',
        #                                        grid=(row, 0))
        # self.aboveThresholdColourBox = PulldownList(pw, callback=self.barGraphWidget._updateBarGraph, grid=(row, 1))
        # self.aboveThresholdColourBox.setPulldownColour(selectColour='blue')
        # row += 1
        # self.belowThresholdColourLabel = Label(pw, text='Scores below threshold', grid=(row, 0))
        # self.belowThresholdColourBox = PulldownList(pw,callback=self.barGraphWidget._updateBarGraph, grid=(row, 1))
        # self.belowThresholdColourBox.setPulldownColour(selectColour='chocolate') # !!
        # row += 1
        # self.notConfirmedThresholdColourLabel = Label(pw, text='Scores not confirmed', grid=(row, 0))
        # self.notConfirmedThresholdColourBox = PulldownList(pw, callback=self.barGraphWidget._updateBarGraph, grid=(row, 1))
        # self.notConfirmedThresholdColourBox.setPulldownColour(selectColour='olive')
        # row += 1
        # self.thresholdLineColourLabel = Label(pw, text='Threshold line', grid=(row, 0))
        # self.thresholdLineColourBox = PulldownList(pw, callback=self.barGraphWidget._changeThresholdLineColour,
        #                                                    grid=(row, 1))
        # self.thresholdLineColourBox.setPulldownColour(selectColour='black')
        # row += 1
        # self.thresholdLineValueLabel = Label(pw, text='Threshold value', grid=(row, 0))
        # w = Widget(pw, setLayout=True, grid=(row,1))
        # self.thresholdSpinBox = DoubleSpinbox(w, value=_haWidgets.DefaultThreshould, step=0.01,
        #                                       decimals=3, callback=self.barGraphWidget._updateThresholdLineValue,
        #                                       tipText='Threshold value for barGraph',
        #                                       grid=(0, 0))
        # self.thresholdButton = Button(w, text='Default', callback=self.barGraphWidget._setBarGraphDefaultThreshold,
        #                               tipText='Default: STD of deltas',
        #                               grid=(0, 1))
        # self.thresholdButton.setMaximumWidth(50)
        # v = self.thresholdSpinBox.get()
        # self.barGraphWidget.xLine.setPos(v)

    def _setCalculationWidgets(self, pw):
        row = 0
        self.calculationModeLabel = Label(pw, 'Mode', grid=(row, 0))
        self.calculationModeOptions = EditableRadioButtons(pw, selectedInd=0, texts=[mv.Height, mv.LW, mv.Volume],
                                                   direction='v',
                                                   callback=partial(self._haSettingsChanged, mv.CalculationMode),
                                                   grid=(row, 1))

        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15) #colour=getColours()[DIVIDER],
        row += 1
        self.calculationEngineLabel = Label(pw, 'Engine', grid=(row, 0))
        tipTexts = list(map(lambda e: e.Description + ' \n' + e.Info, list(pa.EngineNamesDict.values())))
        self.calculationEngineOptions = EditableRadioButtons(pw,
                                                     texts = list(pa.EngineNamesDict.keys()) + [''],
                                                     tipTexts = tipTexts + ['User Defined'],
                                                     backgroundTexts=['']*len(pa.EngineNamesDict) + ['abs(V1)/abs(V2)'],
                                                     editables=[''] * len(pa.EngineNamesDict) + [True],
                                                     selectedInd=1,
                                                     direction='v',
                                                     callback=partial(self._haSettingsChanged, mv.CalculationEngine),
                                                     grid=(row, 1))
        row += 1

        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15)  # colour=getColours()[DIVIDER],
        row += 1
        self.displacementEngine = Label(pw, 'Displacement Engine', grid=(row, 0))
        tipTexts = list(map(lambda e: e.Description + ' \n' + e.Info, list(pa.DisplacementEngineNamesDict.values())))
        self.displacementEngineOptions = EditableRadioButtons(pw, texts=list(pa.DisplacementEngineNamesDict.keys()) + [''],
                                                     tipTexts=tipTexts + ['User Defined'],
                                                     backgroundTexts=['','v1/(V2+V3)'],
                                                     editables=[False,True],
                                                     selectedInd=0,
                                                     direction='v',
                                                     callback=partial(self._haSettingsChanged, mv.DisplacementEngine),
                                                     grid=(row, 1))

        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15)  # colour=getColours()[DIVIDER],
        row += 1
        self.totalScoreLabel = Label(pw, 'Total Score', grid=(row, 0))
        self.totalScoreOptions = EditableRadioButtons(pw, texts=mv.CalcOptions,
                                                         # tipTexts='Use one of these options to calculate the total reference score from individual control-target peak score.\ncontrol-target peak score calculated as above.'
                                                         selectedInd=-1,
                                                         callback=partial(self._haSettingsChanged, mv.TotalScoreEngine),
                                                         direction='v', grid=(row, 1))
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
        self.matchingEngineOptions = EditableRadioButtons(pw, texts=list(ClassifiersNames.keys()),
                                                     direction='v',
                                                     callback=None, grid=(row, 1))
        self.matchingEngineOptions.setEnabled(False) #tobe enabled
        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15)  # colour=getColours()[DIVIDER],
        row += 1
        self.totalMatchingScoreLabel = Label(pw, 'Total Score', grid=(row, 0))
        self.totalMatchingScoreOptions = EditableRadioButtons(pw, texts=mv.CalcMatchingOptions, selectedInd=None,
                                              direction='v',
                                              callback=partial(self._haSettingsChanged, mv.TotalMatchingScoreEngine),
                                              grid=(row, 1))
        row += 1
        self.selectTrainingSetLabel = Label(pw, 'TrainingSet', grid=(row, 0))
        self.selectTrainingSetButton = Button(pw, 'Select ...', grid=(row, 1))
        self.selectTrainingSetButton.setEnabled(False)
        row += 1
        HLine(pw, grid=(row, 0), gridSpan=(1, 3), height=15)  # colour=getColours()[DIVIDER],
        row += 1
        self.selectSpectrumGroupsLabel = Label(pw, 'SpectrumGroups for DataSet', grid=(row, 0))
        self.selectSpectrumGroupsButton = Button(pw, 'Edit...', callback=self._showEditSpGroups, grid=(row, 1))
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
            # self._setCalculationEngine()
            self.hitAnalysis.calculationMode = self.calculationModeOptions.get()
            self.hitAnalysis.invertControlTarget = self.invertValues.get()
            self.hitAnalysis.totalScoreEngine = self.totalScoreOptions.get()
            self.hitAnalysis.scaleDeltaScore = self.scaleTotScore.get()
            self.hitAnalysis.totalMatchingScoreEngine = self.totalMatchingScoreOptions.get()
        self.updateAll()

    def selectDataset(self, dataSet):
        self._dataSet = dataSet
        df = mo.getDataFrameFromMatchingDataset(dataSet)
        sgDict = mo.getSGroupsFromMatchingDataset(dataSet)
        self.hitAnalysis._setSpectrumGroups(sgDict)
        self.data = df

    def _setDataFromPulldown(self, *args):
        selectedObject = self._datasetsListPulldown.getObject()
        selectedText = self._datasetsListPulldown.getText()
        if selectedText == NEW:
            ds = self._createEmptyDataset()
            if ds is not None:
                selectedObject = ds
                self._datasetsListPulldown.select(ds)
            else: #creation was cancelled, reselect the previous
                self._datasetsListPulldown.select(self._dataSet)
        else:
            if selectedObject is not None:
                self.selectDataset(selectedObject)

    def _createEmptyDataset(self):
        popup = _haWidgets._SetupNewHAPopup(moduleParent=self)
        popup.show()
        popup.raise_()
        if popup.exec_():
            dd = popup._kwargs
            dsName = dd.get(_haWidgets.DSName)
            peakMatches1D = mo.PeakMatches1D()
            sgDataFrame = mo.SGDataFrame()
            for v in mv.SGsPrefixes:
                sgDataFrame[v] = [dd.get(v)]
            dataset = mo._newDSfromDF(peakMatches1D, project=self.project, dsName=dsName, sgDataFrame=sgDataFrame)
            return dataset

    def _showEditSpGroups(self):
        if self._dataSet:
            popup = _haWidgets._SetupNewHAPopup(moduleParent=self, dsName=self._dataSet.name,
                                                dsNameEditable=False, title='Set SpectrumGroups')
            popup.show()
            popup.raise_()
            if popup.exec_():
                sgDict = popup._kwargs
                mo.updateSGroupsInMatchingDataset(self._dataSet, sgDict)
                self.hitAnalysis._setSpectrumGroups(sgDict)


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
        if viewMode == _haWidgets.Samples:
            self.hitTable.hide()
            self.sampleTable.show()
            lastSelectedSpPids = self._lastTablesSelections.get(_haWidgets.LastSelectedTargets)
            if len(lastSelectedSpPids)>0:
                _selectRowsOnTable(self.sampleTable, values=lastSelectedSpPids, doCallback=True)
                _selectRowsOnTable(self.matchingTable, values=self._lastTablesSelections.get(
                    _haWidgets.LastSelectedTargetSingleMatchIDs), doCallback=True)
            else:
                self.matchingTable.clean()
        else:
            self.hitTable.show()
            self.sampleTable.hide()
            lastSelectedReferencesPids = self._lastTablesSelections.get(_haWidgets.LastSelectedReferences)
            if len(lastSelectedReferencesPids) > 0:
                _selectRowsOnTable(self.hitTable, values=lastSelectedReferencesPids, doCallback=True)
                _selectRowsOnTable(self.matchingTable,
                                   values=self._lastTablesSelections.get(
                                       _haWidgets.LastSelectedReferenceSingleMatchIDs),doCallback=True)
            else:
                self.matchingTable.clean()

    def _navigateToPeakPosition(self, strip, peak):
        from ccpn.ui.gui.lib.Strip import navigateToPositionInStrip, _getCurrentZoomRatio
        if strip is not None:
            if peak is not None:
                widths = _getCurrentZoomRatio(strip.viewRange())
                navigateToPositionInStrip(strip=strip, positions=peak.position, widths=widths)

    def _tabClicked(self, _int):
        if self.topRighTabtwidget.tabText(_int) == _haWidgets.OtherPlots:
            self.otherPlotsWidget._displayMolecules()

    def _getObjectsByPids(self, pids):
        objs = [self.project.getByPid(x) for x in pids if isinstance(x, str)]
        return objs

    def _cleanData(self):
        self.data = mo.PeakMatches1D()
        self.hitScatterPlot.clear()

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
            guiModule.listWidgetPair._addPeaksToList(guiModule.listWidgetPair.rightList, peaks, _haWidgets._DragAndDropOnto)
            guiModule.listWidgetPair.leftList.selectItems([x.pid for x in peaks])
        else:
            guiModule.listWidgetPair.leftList.clearSelection()
            guiModule.listWidgetPair.rightList.clear()
            guiModule.listWidgetPair._addHeader(guiModule.listWidgetPair.rightList, _haWidgets._SelectPeaksToAdd)
    
    @staticmethod
    def _peakChanged(guiModule, data):
        peak = data[Notifier.OBJECT]
        if guiModule.updatesOnPeakChanged:
            if peak and not peak.isDeleted and mo._pidIsInDf(guiModule.data, peak.pid):
                df = mo._updatePeakOnDF(guiModule.data, peak.pid, guiModule.project, recalculateDeltaShifts=True)
                guiModule.data = df
                # guiModule.updateAll(updateDeltaShift=False, updateSignalChangeScores=True,)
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
            guiModule.hitAnalysis.updateSignalChangeScores()
            guiModule.hitAnalysis.updateDisplacementScores()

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
        data.loc[ix, mv.Target_PeakHeight] = 800
        data.loc[ix, mv.Target_PeakVolume] = 8000
        data.loc[ix, mv.Target_PeakLw] = 0.8
        data.loc[ix, mv.Control_PeakPosition] = 1.55
        data.loc[ix, mv.Control_PeakHeight] = 1000
        data.loc[ix, mv.Control_PeakVolume] = 10000
        data.loc[ix, mv.Control_PeakLw] = 1
        data.loc[ix, mv.Displacer_PeakPosition] = 1.55
        data.loc[ix, mv.Displacer_PeakHeight] = 999
        data.loc[ix, mv.Displacer_PeakVolume] = 9999
        data.loc[ix, mv.Displacer_PeakLw] = 1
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
    # data, row = data.newRow()
    # _rowValues(data, row)
    # m.hitAnalysis
    m.data = data
    v1, v2, v3  = data[mv.Target_PeakHeight], data[mv.Control_PeakHeight], data[mv.Displacer_PeakHeight]
    print(data[[mv.Target_PeakHeight, mv.Control_PeakHeight, mv.Displacer_PeakHeight]])
    # print('SimpleRatio:',pa.SimpleRatio.calculate(v1, v2))
    # print('W',pa.WLOGSYFactor.calculate(v1, v2))
    # print(data[[mv.Target_PeakHeight, mv.Control_PeakHeight, mv.Displacer_PeakHeight]])
    # print('Fraction', pa.DisplacementFraction.calculate(5, 6, 1))


    m.hitAnalysis.updateDeltaShifts()
    m.hitAnalysis.updateSignalChangeScores()
    moduleArea.addModule(m)
    win.setCentralWidget(moduleArea)
    win.resize(1000, 500)
    win.show()
    app.start()
