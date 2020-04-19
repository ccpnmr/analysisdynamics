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
from ccpn.ui.gui.widgets.Table import ObjectTable, Column
from ccpn.ui.gui.widgets.Column import ColumnClass, Column

from ccpn.ui.gui.widgets.ListWidget import ListWidget
from ccpn.ui.gui.modules.PeakTable import PeakListTableWidget
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.FileDialog import FileDialog
from ccpn.ui.gui.widgets.Spacer import Spacer
from functools import partial
from ccpn.core.SpectrumHit import SpectrumHitPeakList
from ccpn.core.lib.Notifiers import Notifier
from ccpn.ui.gui.widgets.GuiTable import GuiTable
from ccpn.AnalysisScreen.pipes.HitsOutput import hitsToDataFrame, DeltaPositions, ReferencePeakPositions, ExperimentTypeName,SpectrumHitFigureOfMerit, ReferenceLevel
# from ccpn.ui.gui.widgets.tableTest import DataFrameWidget
from ccpn.util.Common import makeIterableList
import pandas as pd
Qt = QtCore.Qt
Qkeys = QtGui.QKeySequence

ListWidgetHeaderColor = QtGui.QColor('Red')

ReferenceLabel = 'Reference Details: '
ALL_ExperimentTypes = 'All'
ExperimentTypesDict = {
    'STD': 'STD.H',
    'Water-LOGSY': 'Water-LOGSY.H',
    'H': 'H',
    't1rho': 'H[t1rho(H)]',
    ALL_ExperimentTypes: None
    }


class HitsCreationModule(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2
    settingsPosition = 'top'
    className = 'ManualHitCreation'

    def __init__(self, mainWindow, name='Manual Hit Creation', **kwds):
        super(HitsCreationModule, self)
        CcpnModule.__init__(self, mainWindow=mainWindow, name=name)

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

        self._createWidgets()
        self._createSettingsWidgets()

        # set notifier
        if self.project is not None:
            self._spectrumHitNotifier = Notifier(self.project, [Notifier.DELETE, Notifier.CREATE, Notifier.CHANGE],
                                                 'SpectrumHit', self._spectrumHitNotifierCallback)

    def _createWidgets(self):
        ''' Documentation '''

        # self.mainWidget.setContentsMargins(10,10,10,10)

        ## Set ExperimentType Frame
        column = 0
        self.experimentTypeWidgetsFrame = Frame(self.settingsWidget, setLayout=True, margins=(10, 10, 10, 10),
                                                grid=(1, column))
        column += 1
        self.spectrumHitWidgetsFrame = Frame(self.mainWidget, setLayout=True, margins=(10, 10, 10, 10),
                                             grid=(0, column), gridSpan=(2, column))
        self.spectrumHitWidgetsFrame.setMinimumWidth(200)
        column += 1

        self._setExperimentTypeWidgets()
        self._setSpectrumHitWidgets()

    def _setExperimentTypeWidgets(self):
        # from ccpn.ui.gui.widgets.SettingsWidgets import SpectrumDisplaySelectionWidget
        # self.displaysWidget = SpectrumDisplaySelectionWidget(self.settingsWidget, mainWindow=self.mainWindow, grid=(0, 0),
        #                                                      gridSpan=(1, 1), texts=['ALL'], displayText=[])

        self.experimentTypeLabel = Label(self.settingsWidget, text='Experiment Type',
                                         grid=(0, 1), vAlign='t', )

        self.experimentTypeRadioButtons = RadioButtons(self.settingsWidget,
                                                       texts=sorted(list(ExperimentTypesDict.keys())),
                                                       callback=None,
                                                       direction='V',
                                                       grid=(1, 1))
        self.experimentTypeWidgetsFrame.getLayout().setAlignment(Qt.AlignTop)


    def _setSpectrumHitWidgets(self):

        self.spectraTable = GuiTable(self.spectrumHitWidgetsFrame, mainWindow=self.mainWindow,
                                 selectionCallback=self._setCurrentSpectrumHit,
                                 actionCallback=self._openSpectrumHitOnNewDiplay,
                                 grid=(0, 0))

        dataFrame = pd.DataFrame(self.project.spectra)

        self.spectraTable.setData(dataFrame)



    def _openSpectrumHitOnNewDiplay(self, data):
        from ccpn.ui.gui.lib.MenuActions import _openItemObject

        spectrum = data['object']
        if spectrum:
            spectrumDisplay = _openItemObject(self.mainWindow, [spectrum])
            if self.current.strip:
                self.current.strip.spectrumDisplay.displaySpectrum(self.current.spectrumHit.spectrum)




    def _createSettingsWidgets(self):
        self.settingsWidget.setContentsMargins(20, 20, 20, 20)
        row = 0




    def _getTargetPeakList(self):
        if self.current is not None:
            if self.current.spectrumHit is not None:
                for pl in self.current.spectrumHit.spectrum.peakLists:
                    if pl.isSimulated and pl.title == SpectrumHitPeakList:
                        return pl

    def _setHitIsConfirmed(self, value: bool):
        ''' Documentation '''
        if self.current is not None:
            hit = self.current.spectrumHit
            if hit is not None:
                hit.isConfirmed = value
                self._updateHitTable()

    def _setCurrentSpectrumHit(self, data):
        """
        set as current the selected spectrumHit on the table
        """
        refSpectra = data['object']
        if len(refSpectra) == 1:
            sp = refSpectra[0]
            self._reference = sp
            if sp._referenceSpectrumHit:
                spectrumHit = sp._referenceSpectrumHit
                if self.current is not None:
                    if spectrumHit is None:
                        self.current.spectrumHit = None
                    else:
                        self.current.spectrumHit = spectrumHit
        self._showHitOnStrip()
        # self._createMarksOnPeakHits()



    def _deleteReference(self):
        if self._reference is not None:
            if self.current.spectrumHit is not None:
                self.current.spectrumHit._removeReference(self._reference)
        self._setSpectrumHitTable()

    def _deleteHit(self):
        ''' Deletes hit from project and from the table. If is last cleans all graphics
        '''
        if self.current is not None:
            spectrumHit = self.current.spectrumHit
            if spectrumHit is not None:
                spectrumHit.delete()

    def _spectrumHitNotifierCallback(self, *kwds):
        pass

    def _closeModule(self):
        """Re-implementation of closeModule function from CcpnModule to unregister notification """
        if self._spectrumHitNotifier is not None:
            self._spectrumHitNotifier.unRegister()
        super()._closeModule()

    def close(self):
        """
        Close the table from the commandline
        """
        self._closeModule()



if __name__ == '__main__':
    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea


    app = TestApplication()

    win = QtWidgets.QMainWindow()

    moduleArea = CcpnModuleArea(mainWindow=None, )
    module = HitsCreationModule(mainWindow=None)
    moduleArea.addModule(module)

    win.setCentralWidget(moduleArea)
    win.resize(1000, 500)
    win.setWindowTitle('Testing %s' % module.moduleName)
    win.show()

    app.start()
