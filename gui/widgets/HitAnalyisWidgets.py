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

# Warning:
# These Widgets are appositely created for the main HitAnalysis GUIModule.
# These are not meant to be used elsewhere.

######## core imports ########
import pandas as pd
from math import isnan
from functools import partial
from collections import OrderedDict as od, defaultdict
from collections import defaultdict
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching import MatchingVariables as mv, MatchesObjects as mo
from ccpn.util.Logging import getLogger
from ccpn.core.Peak import Peak
from ccpn.core.lib.ContextManagers import notificationEchoBlocking
from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _getReferencesFromSample
from ccpn.util.Common import makeIterableList, _getObjectsByPids, _getPidsFromObjects

######## gui/ui imports ########
from PyQt5 import QtCore, QtGui, QtWidgets
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.LineEdit import LineEdit
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.CompoundWidgets import ListCompoundWidget
from ccpn.ui.gui.widgets.Frame import Frame, ScrollableFrame
from ccpn.ui.gui.widgets.GuiTable import GuiTable, _getValueByHeader, _selectRowsOnTable, _colourTableByValue, _setValueByHeader
from ccpn.ui.gui.widgets.Column import ColumnClass
import ccpn.ui.gui.lib.GuiStripContextMenus as cm
from ccpn.ui.gui.widgets.ListWidget import ListWidget
from ccpn.ui.gui.widgets.DoubleSpinbox import ScientificDoubleSpinBox
from ccpn.ui.gui.widgets.CompoundWidgets import ScientificSpinBoxCompoundWidget
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.ScrollArea import ScrollArea
from ccpn.ui.gui.widgets.Widget import Widget
from ccpn.ui.gui.popups.Dialog import CcpnDialog
from ccpn.ui.gui.widgets.Menu import Menu
from ccpn.ui.gui.widgets.BarGraph import BarGraph
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.CompoundView import CompoundView
from ccpn.ui.gui.widgets import MessageDialog, BarGraphWidget as bg
from ccpn.util.Colour import hexToRgb, spectrumColours, rgbaRatioToHex
from ccpn.ui.gui.lib.mouseEvents import leftMouse, controlLeftMouse
from ccpn.ui.gui.widgets.Font import Font
import ccpn.ui.gui.guiSettings as gs
import pyqtgraph as pg
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.ui.gui.widgets.PulldownListsForObjects import SpectrumGroupPulldown
from ccpn.ui.gui.widgets.CompoundWidgets import EntryCompoundWidget
from ccpn.ui.gui.widgets.ScatterPlotWidget import ScatterPlot, _ItemBC, ScatterSymbolsDict

###################################################################################
############  Custom Widgets used in the main HitAnalysis GUIModule ###############
###################################################################################

DefaultThreshould = 5.0
_SelectPeaksToAdd = 'Select any peaks to add to list.'
_SelectMatchesToAdd = 'Select any matching row to add to list.'
_DragAndDropOnto = 'Drag&Drop onto left to replace a peak.'
OtherPlots= 'Other Plots'
References = 'References'
Samples = 'Samples'
DSName = 'Name'
LastSelectedReferences = 'LastSelectedReferences'
LastSelectedTargets = 'LastSelectedTargets'
LastSelectedReferenceSingleMatchIDs = 'LastSelectedReferenceSingleMatchIDs'
LastSelectedTargetSingleMatchIDs = 'LastSelectedReferenceTargetMatchIDs'
c = rgbaRatioToHex(*gs.getColours()[gs.CCPNGLWIDGET_LABELLING])
GridPen = pg.functions.mkPen(c, width=1, style=QtCore.Qt.SolidLine)
GridFont = Font('Helvetica', 12, bold=False)
Colours =  {v: k for k, v in spectrumColours.items()}

########## TEXTS ############

FlagMenuTitle = 'Flag Selected items'
AddPeaksWarning = "Add new Match", "Set current peaks first. " \
                                   "\nAdd peaks to current by selecting peaks from PeakTable(s) or SpectrumDisplay(s)"
FlagMenuToolTip='Set a flag to selected object(s)'



RelativeNoiseTipText = 'Use one of these options to calculate the relative Signal to Noise ratio for a reference.' \
                       '\n The value will be determined by all available spectra and peaks matched to a reference.',


def _addFlagsToContextMenu(obj, flagMenu):
    if flagMenu is not None:
        for label, colour in mv.HitFlags.items():
            flagMenu.addItem(label, icon=Icon(color=colour), callback=obj._flagMenuCallback)
        flagMenu.addItem('< Remove Flag >', callback=partial(obj._flagMenuCallback, True))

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

class _HitScatterPlot(ScatterPlot):
    def __init__(self, moduleParent, application, dataFrame, **kwds):
        super().__init__( application=application, dataFrame=dataFrame, **kwds)

        self.moduleParent = moduleParent
        self.axesDefinitions = od([
                                (mv.Hash, _ItemBC(
                                    selectorName=mv.Hash,
                                    headerValueName=mv.Serial,
                                    headerPidName=mv.Reference_Pid,
                                    headerHexColour = mv.Reference_Flag_Colour,
                                )),
                                (mv.Reference_Score, _ItemBC(
                                    selectorName=mv.Reference_Score,
                                    headerValueName=mv.Reference_Score,
                                    headerHexColour=mv.Reference_Flag_Colour,
                                )),
                                (mv.DisplacementScore, _ItemBC(
                                    selectorName=mv.DisplacementScore,
                                    headerValueName=mv.Reference_DisplacementScore,
                                    headerHexColour=mv.Reference_Flag_Colour,
                                )),
                                (mv.MatchScore, _ItemBC(
                                    selectorName=mv.Reference_MatchScore,
                                    headerValueName=mv.Reference_MatchScore,
                                    headerHexColour=mv.Reference_Flag_Colour,
                                )),
                                (mv.Reference_Relative_SNR, _ItemBC(
                                    selectorName=mv.Reference_Relative_SNR,
                                    headerValueName=mv.Reference_Relative_SNR,
                                    headerHexColour=mv.Reference_Flag_Colour,
                                )),
                                ])
        self.setAxesDefinitions(self.axesDefinitions, updateWidgets=True)
        self._pidHeader = mv.Reference_Pid
        self.dataSelectedSignal.connect(self._onDataSelected)
        self.flagMenu = None
        # if self.xAxisSelector.get() == self.yAxisSelector:
        self.yAxisSelector.select(mv.Reference_Score)

    def clear(self):
        self.dataFrame = pd.DataFrame()
        self.scatterPlot.clear()

    def _getPidsFromCallbackData(self, data):
        series = [x.get('object') for x in data]
        return self._getPidsFromSeries(series)

    def _getPidsFromSeries(self, series):
        pids = []
        df = pd.DataFrame(series)
        pidDf = df.get(self._pidHeader)
        if pidDf is not None:
            pids = pidDf.values
        return pids

    def _onDataSelected(self, series):
        pids = self._getPidsFromSeries(series)
        hitTable = self.moduleParent.hitTable
        _selectRowsOnTable(hitTable, values=pids, doCallback=True, scrollToSelection=True)

    def _changeROILineColour(self, value):
        """
        callback from pulldown colour
        """
        colour = Colours.get(value)
        pen = pg.functions.mkPen(hexToRgb(colour), width=0.5, style=QtCore.Qt.SolidLine)
        self.roiItem.setPen(pen)

    def _changePointColour(self, value):
        """
        callback from pulldown colour
        """
        colour = Colours.get(value)
        self.setPointColour(colour, overrideItemDef=False)

    def _changePointSymbol(self, value):
        """
        callback from pulldown symbol
        """
        symbolDict = ScatterSymbolsDict.get(value)
        if symbolDict is not None:
            symbol = symbolDict.get('symbol')
            self.setPointSymbol(symbol)

    def _changePointSize(self, size):
        """
        callback from spinbox
        """
        if size is not None:
            s = float(size)
            self.setPointSize(s)

    def setupContextMenu(self):
        """
        :return: extend the default menus
        """
        items = []
        items += self._getDefaultMenuItems()
        items += self._getFlagMenuItems()
        items += self._getExportMenuItems()
        return items

    def _getFlagMenuItems(self):
        """
        Creates default Export context menu items.
        """
        items = [
                cm._SCMitem(name=FlagMenuTitle,
                        typeItem=cm.ItemTypes.get(cm.MENU),
                        toolTip=FlagMenuToolTip,
                        stripMethodName='flagMenu',
                        callback=None),
                ]
        items = [itm for itm in items if itm is not None]
        return items




    def _addSubMenus(self, mainMenu):
        """
        add subMenus
        """
        _addFlagsToContextMenu(self, self.flagMenu)


    def _flagMenuCallback(self, cleanFlag=False, *args):

        if len(self.selectedData)>0:
            pids = self._getPidsFromSeries(self.selectedData)
            flag = self.sender().text()
            if cleanFlag:
                flag = None
            df = self.moduleParent.data
            newDf = mo._setFlagLabelToReferences(df, pids, flag)
            self.moduleParent.data = newDf
            self._updateBrushes()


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
        dd = {}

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
                dd.update({bg.AboveObjects :_getObjectsByPids(self.project, pidsAboveThr)})
                dd.update({bg.AllAboveObjects:_getObjectsByPids(self.project, pidsAllAboveThr)})
                dd.update({bg.BelowObjects :_getObjectsByPids(self.project, pidsBelowThr)})
                dd.update({bg.DisappearedObjects : _getObjectsByPids(self.project, pidsNotConfirm)})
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

XMIN = 'xMin'
XMAX = 'xMax'
YMIN = 'yMin'
YMAX = 'yMax'

class _ROILimits(Widget):
    """
    Widgets to set the ROI limits
    """
    xLs = [XMIN, XMAX]
    yLs = [YMIN, YMAX]

    def __init__(self, parent, moduleParent, roiValues=[0,0,0,0], **kwds):
        """
        """
        Widget.__init__(self, parent, setLayout = True, **kwds)
        self.moduleParent = moduleParent
        self.plot = self.moduleParent.hitScatterPlot
        self.roiItem = self.plot.roiItem
        self.roiDefault = roiValues
        self.limitWidgets = []
        grids = [(h,v) for h in range(2) for v in range(2)]
        for l, grid in zip(self.xLs+self.yLs, grids):
            w = ScientificSpinBoxCompoundWidget(self, labelText=l, decimals=4, grid=grid)
            w.scientificSpinBox.valueChanged.connect(self._callback)
            self.limitWidgets += [w.scientificSpinBox]
        grid = [grids[-1][0]+1, 1]
        self.defaultButton = ButtonList(self,texts=['Reset'], callbacks=[self._setDefaultCallback], grid=grid)

    def get(self):
        """
        :return: list of [xMin, xMax, yMin, yMax]
        """
        return [x.get() for x in self.limitWidgets]

    def setRoi(self, limits):
        """
        :param limits: list of 4 values [xMin, xMax, yMin, yMax]
        :return: set the values to the ROI on plot
        """
        if len(limits) != 4 : return
        self.roiItem.setLimits(*limits)

    def set(self, limits):
        """
        :param limits: list of 4 values [xMin, xMax, yMin, yMax]
        :return: set the limits on the boxWidgets
        """
        _ = [x.set(l) for x, l in zip(self.limitWidgets, limits)]

    def _callback(self, *args):
        self.setRoi(self.get())

    def _roiMovedCallback(self, *args):
        ll = self.roiItem.getLimits()
        self._blockSignals(True)
        self.set(ll)
        self._blockSignals(False)

    def _blockSignals(self, abool):
        for i in self.limitWidgets:
            i.blockSignals(abool)

    def _setDefaultCallback(self):
        self.setRoi(self.roiDefault)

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
                               (mv.Control_, mv.Control_PeakPid),
                               (mv.Displacer_, mv.Displacer_PeakPid)])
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
            ('Reference \nSubstance', lambda row: _getValueByHeader(row, mv.Reference_SubstanceName), '', None, None),
            ('Reference \nTot Score', lambda row: _getValueByHeader(row, mv.Reference_Score), '', None, '%0.4f'),
            ('Displacement \nTot Score', lambda row: _getValueByHeader(row, mv.Reference_DisplacementScore), '', None, '%0.4f'),
            ('SpectrumHit', lambda row: _getValueByHeader(row, mv.SpectrumHit_Name), '', None, None),
            ('Sample',lambda row: _getValueByHeader(row, mv.Sample_Name), '', None, None),
            ('Matching \nConfidence', lambda row: _getValueByHeader(row, mv.Reference_MatchScore), '', None, None),
            ('Relative SNR', lambda row: _getValueByHeader(row, mv.Reference_Relative_SNR), '', None, '%0.3f'),
            (mv.Flag, lambda row: _getValueByHeader(row, mv.Reference_Flag_Colour), '', None, None),
            (mv.FlagLabel, lambda row: _getValueByHeader(row, mv.Reference_Flag_Label), '', None, None),

            (mv.Reference_Pid,lambda row: _getValueByHeader(row, mv.Reference_Pid), '', None, None),
            (mv.Control_Pid, lambda row: _getValueByHeader(row, mv.Control_Pid), '', None, None),
            (mv.Target_Pid, lambda row: _getValueByHeader(row, mv.Target_Pid), '', None, None),
            (mv.Displacer_Pid, lambda row: _getValueByHeader(row, mv.Displacer_Pid), '', None, None),
            (mv.Comment, lambda row: _getValueByHeader(row, mv.Reference_Comment), None,
             lambda row, value: _ReferenceTable._setFreeText(self, row, mv.Comment, value), None)
        ])

        self._hiddenColumns = [mv.Reference_Pid, mv.Control_Pid, mv.Target_Pid, mv.Displacer_Pid]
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
        self.moduleParent.hitScatterPlot.selectByPids([])

    def selection(self, *args):
        if self.current:
            self.current.peaks = []
        self.moduleParent.listWidgetPair.clear()
        selectedSeries = self.getSelectedObjects()  or []
        _mainData = self.moduleParent.data
        referencePids = [sel[mv.Reference_Pid] for sel in selectedSeries]
        dfs = []
        for pid in referencePids:
            matchingData = mo._getDFforReference(_mainData, pid, mv.Reference_SubstancePid)
            if matchingData is not None:
                dfs.append(matchingData)
        matchingDataFrame = pd.concat(dfs)
        matchingTable = self.moduleParent.matchingTable
        matchingTable.dataFrame = matchingDataFrame
        self._displaySpectraOnSelection()
        self.moduleParent.hitScatterPlot.selectByPids(referencePids)
        # self.moduleParent.barGraphWidget.selectLabelsByPids(referenceSubstancePids)
        if self.moduleParent.topRighTabtwidget.tabText(self.moduleParent.topRighTabtwidget.currentIndex()) == OtherPlots:
            self.moduleParent.otherPlotsWidget._displayMolecules()
        self.moduleParent._lastTablesSelections.update({LastSelectedReferences: referencePids})


    def _displaySpectraOnSelection(self):
        if self.project:
            references, controls, targets, displacer = self._getSpectraFromSelection()
            spectra = []
            if self.moduleParent._displayControlSpectraCheckBox.get():
                spectra += controls
            spectra += targets
            spectra += displacer
            spectra += references
            self.moduleParent._displaySpectra(spectra)

    def _getSpectraFromSelection(self):
        if self.project:
            selectedSeries = self.getSelectedObjects()  or []
            referencePids = [sel[mv.Reference_Pid] for sel in selectedSeries]
            controlPids = [sel[mv.Control_Pid] for sel in selectedSeries]
            targetPids = [sel[mv.Target_Pid] for sel in selectedSeries]
            displacerPids = [sel[mv.Displacer_Pid] for sel in selectedSeries]
            references =_getObjectsByPids(self.project, referencePids)
            controls =_getObjectsByPids(self.project, controlPids)
            targets =_getObjectsByPids(self.project, targetPids)
            displacers =_getObjectsByPids(self.project, displacerPids)
            return references, controls, targets, displacers

    def _getSelectedReferencePids(self):
        selectedSeries = self.getSelectedObjects()
        if selectedSeries is not None:
            return [sel[mv.Reference_Pid] for sel in selectedSeries]
        return []

    def _getSelectedReferences(self):
        pids = self._getSelectedReferencePids()
        objs =_getObjectsByPids(self.project, pids)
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
        # self.moduleParent.barGraphWidget._updateBarGraph()
        self.moduleParent.hitScatterPlot.dataFrame = dataFrame


    def build(self, dataFrame):
        self.clear()
        self.moduleParent.matchingTable.clean()
        self.dfo = self.getDataFromFrame(table=self, df=dataFrame, colDefs=self.columns,
                                         hiddenColumns=self._hiddenColumns)
        self.setTableFromDataFrameObject(dataFrameObject=self.dfo, columnDefs=self.columns)
        if not dataFrame.empty:
            _colourTableByValue(self, dataFrame[mv.Reference_Flag_Colour], removeValueFromTable=True)

    @staticmethod
    def _setFreeText(table, row, header, value):
        referencePid = row[mv.Reference_Pid]
        mo.setReferenceComment(table.moduleParent.data, referencePid, value )
        row = _setValueByHeader(row, header, value)
        return row

    def _setContextMenu(self, enableExport=True, enableDelete=True):
        """Subclass guiTable to add new items to context menu
        """
        super()._setContextMenu(enableExport=enableExport, enableDelete=enableDelete)
        _actions = self.tableMenu.actions()
        if _actions:
            _topMenuItem = _actions[0]
            _topSeparator = self.tableMenu.insertSeparator(_topMenuItem)
            self.flagMenu = Menu(FlagMenuTitle, self.tableMenu)
            self.tableMenu.addMenu(self.flagMenu)
            _addFlagsToContextMenu(self, self.flagMenu)
            # move flags to the top of the list
            self.tableMenu.insertMenu(_topSeparator, self.flagMenu)
            for action in _actions:
                if action.text() == 'Delete':
                    action.setEnabled(False)

    def deleteObjFromTable(self):
        return
        selected = self.getSelectedObjects()
        #TODO ('Tobe deleted. Not implemeted yet')

    def _flagMenuCallback(self, cleanFlag=False, *args):
        selected = self.getSelectedObjects()
        if len(selected)>0:
            pids = self._getSelectedReferencePids()
            flag = self.sender().text()
            if cleanFlag:
                flag = None
            df = self.moduleParent.data
            newDf = mo._setFlagLabelToReferences(df, pids, flag)
            self.moduleParent.data = newDf
            self.moduleParent.hitScatterPlot._updateBrushes()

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
            ('Displacement \nTot Score', lambda row: _getValueByHeader(row, mv.SpectrumHit_DisplacementScore), '', None, '%0.4f'),
            ('Matching \nCondidence', lambda row: _getValueByHeader(row, mv.SpectrumHit_MatchScore), '', None, None),
            (mv.Control_Pid, lambda row: _getValueByHeader(row, mv.Control_Pid), '', None, None),
            (mv.Target_Pid, lambda row: _getValueByHeader(row, mv.Target_Pid), '', None, None),
            (mv.Displacer_Pid, lambda row: _getValueByHeader(row, mv.Displacer_Pid), '', None, None),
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
        displacersPids = [sel[mv.Displacer_Pid] for sel in selectedSeries]
        controls =_getObjectsByPids(self.project, controlPids)
        targets =_getObjectsByPids(self.project, targetPids)
        displacers =_getObjectsByPids(self.project, displacersPids)
        references = [_getReferencesFromSample(spectrum) for spectrum in targets if spectrum is not None]
        references = makeIterableList(references)
        return references, controls, targets, displacers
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
        if self.project:
            references, controls, targets, displacers = self._getSampleSpectraFromSelection()
            spectra = []
            if self.moduleParent._displayControlSpectraCheckBox.get():
                spectra += controls
            spectra += targets
            spectra += displacers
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
        # self.moduleParent.barGraphWidget._updateBarGraph()

    def build(self, dataFrame):
        self.clear()
        self.moduleParent.matchingTable.clean()
        self.dfo = self.getDataFromFrame(table=self, df=dataFrame, colDefs=self.columns,
                                         hiddenColumns=self._hiddenColumns)
        self.setTableFromDataFrameObject(dataFrameObject=self.dfo, columnDefs=self.columns)

    def _setContextMenu(self, enableExport=True, enableDelete=False):
        """Subclass guiTable to add new items to context menu
        """
        super()._setContextMenu(enableExport=enableExport, enableDelete=enableDelete)
        _actions = self.tableMenu.actions()
        for action in _actions:
            if action.text() == 'Delete':
                action.setEnabled(False)

    def deleteObjFromTable(self):
        return
        selected = self.getSelectedObjects()
        # TODO ('Tobe deleted. Not implemeted yet')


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
            ('Displacement\n%s' %mv.Score, lambda row: _getValueByHeader(row, mv.SpectrumHit_PeakDisplacementScore), '', None, '%0.4f'),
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

    def _setContextMenu(self, enableExport=True, enableDelete=True):
        """Subclass guiTable to add new items to context menu
        """
        super()._setContextMenu(enableExport=enableExport, enableDelete=enableDelete)


    def deleteObjFromTable(self):
        self.removeSelectedRows()

class _HASpectrumGroupsPopup(CcpnDialog):

    def __init__(self, parent, moduleParent, title='HA SpectrumGroups Setup', **kwds):
        CcpnDialog.__init__(self, parent, setLayout=False, windowTitle=title, **kwds)

        if moduleParent: #just for testing gui
            self.moduleParent = moduleParent
            self.mainWindow = moduleParent.mainWindow
            self.project = moduleParent.project
        self._spectrumGroups = {mv.Reference_:None, mv.Control_:None, mv.Target_:None}
        self._addWidgets()

    def _addWidgets(self):


        self.calculateButtons = ButtonList(self,
                                           texts=['Cancel', 'Ok'],
                                           callbacks=[self.reject, self._ok],
                                           tipTexts=[None, None],
                                           direction='h', hAlign='c',
                                           grid=(0,0))


    def _ok(self):
        self.accept()


class SGselectionPulldownWidget(Widget):
    """
    return a dictionary of selected spectrumGroups. Keys > spectrumGroupsLabels
    """
    def __init__(self, parent, spectrumGroupsLabels, selection=[],
                 mainWindow=None, setLayout=True, maxWidths=(250,170), **kwds):
        super().__init__(parent=parent, setLayout=setLayout, **kwds)
        self._parent = parent
        self._mainWindow = mainWindow
        self.spectrumGroupsLabels = spectrumGroupsLabels
        self._spectrumGroupsWidgets = {px: None for px in self.spectrumGroupsLabels}
        i = 0
        for l in self._spectrumGroupsWidgets.keys():
            text = l.strip('_Pid').replace('_', ' ')
            w = SpectrumGroupPulldown(self, mainWindow=self._mainWindow,
                                      labelText=text,
                                      showSelectName=True, grid=(i, 0))
            w.setFixedWidths(maxWidths)
            self._spectrumGroupsWidgets.update({l: w.pulldownList})
            self._guessSelection(w, l)
            i += 1

    def get(self):
        return {p:w.getText() for p, w in self._spectrumGroupsWidgets.items()}

    def _guessSelection(self, widget, prefix):
        toSelect = None
        sgTexts = widget.pulldownList.texts
        for text in sgTexts:
            prefix = prefix.split('_')[0]
            if prefix.lower() in text.lower():
                toSelect = text
                continue
        if toSelect:
            widget.pulldownList.select(toSelect)


class _SetupNewHAPopup(CcpnDialogMainWidget):

    def __init__(self, parent=None, moduleParent=None,
                 title='Setup New Dataset', dsName=DSName, dsNameEditable=True, **kwargs):
        CcpnDialogMainWidget.__init__(self, parent, setLayout=True, windowTitle=title, **kwargs)
        self._parent = parent
        self.mainWindow = None
        if moduleParent:
            self.mainWindow = moduleParent.mainWindow
        self._kwargs = {}
        i = 0
        self.dsName = EntryCompoundWidget(self.mainWidget, labelText=dsName,
                                          default=mv.DSkey, editable=dsNameEditable, compoundKwds={},grid=(i,0))
        self.dsName.setFixedWidths((200,170))
        i += 1
        self.sgPulldownW = SGselectionPulldownWidget(self.mainWidget, mv.SGsPrefixes, mainWindow=self.mainWindow,
                                                     maxWidths=(200,170), grid=(i,0))
        i += 1
        self.setOkButton(callback=self._ok)
        self.setCancelButton(callback=self.reject)
        self.setDefaultButton(CcpnDialogMainWidget.OKBUTTON)
        self.__postInit__()
        self.getButton(self.OKBUTTON).setEnabled(True)

    def _ok(self):
        self._kwargs = {DSName:self.dsName.getText()}
        sgs = self.sgPulldownW.get()
        self._kwargs.update(**sgs)
        self.accept()
        return self._kwargs




if __name__ == '__main__':
    from ccpn.ui.gui.widgets.Application import TestApplication


    app = TestApplication()
    popup = _SetupNewHAPopup()
    popup.show()
    popup.raise_()
    if popup.exec_():
        print(popup._kwrgs)
    app.start()
