"""
This popup is used for  starting the alpha release of  Model analysis 
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2024"
__credits__ = ("Ed Brooksbank, Joanna Fox, Morgan Hayward, Victoria A Higman, Luca Mureddu",
               "Eliza Płoskoń, Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2024-06-21 10:00:10 +0100 (Fri, June 21, 2024) $"
__version__ = "$Revision: 3.2.2 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2024-06-21 10:00:10 +0100 (Fri, June 21, 2024) $"
#=========================================================================================
# Start of code
#=========================================================================================

# import ccpn.core #this is needed it to avoid circular imports
import os
from PyQt5 import QtCore, QtWidgets
from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.ui.gui.widgets.MoreLessFrame import MoreLessFrame
from ccpn.util.Path import aPath, fetchDir
import psutil
import subprocess
import sys
from ccpn.util.Common import percentage
from ccpn.util.Common import copyToClipboard
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.ui.gui.widgets.MessageDialog import showWarning
from ccpn.AnalysisDynamics.lib.modelAnalysis import SettingsHandler, MolecularStructureDataParser, InputsHandler, DiffusionModelHandler, MolecularVectorAnalyser, MolecularShapeAnalyser, ALLOWED_STRUCTURE_FILE_FORMATS
from ccpn.ui.gui.widgets.CompoundWidgets import (FrameCompoundWidget, EntryCompoundWidget, EntryPathCompoundWidget, PulldownListCompoundWidget, SpinBoxCompoundWidget,
                                                 ScientificSpinBoxCompoundWidget, CheckBoxCompoundWidget, CheckBoxesCompoundWidget, ButtonCompoundWidget, LabelCompoundWidget, RadioButtonsCompoundWidget)
from ccpn.util.Logging import getLogger as getCcpnLogger
from ccpn.framework.Preferences import getPreferences
from ccpn.framework.Application import getApplication
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
# get From Demo Data
from ccpn.framework.PathsAndUrls import testProjectsPath
# Pre-populate Examples while in alpha testing

EXAMPLES_DIR_PATH = testProjectsPath / aPath('CcpnModelAnalysisTutorial/ModelAnalysisData')
EXAMPLE_OUTPUT_DIR_PATH = EXAMPLES_DIR_PATH / aPath('outputExample')

EXAMPLE_DIR_PATH = EXAMPLES_DIR_PATH / aPath('gb1/inputs/')
_RATESPATH = aPath('GB1_rates.xlsx')
_PDBPATH = aPath('gb1.pdb')

class RunModelAnalysisPopup(CcpnDialogMainWidget):
    """

    """
    FIXEDWIDTH = True
    FIXEDHEIGHT = False

    title = 'Run Model Analysis (Alpha)'
    def __init__(self, parent=None, title=title,  **kwds):
        super().__init__(parent, setLayout=True, windowTitle=title,
                         size=(315, 300), minimumSize=None, **kwds)
        self.settingsHandler = SettingsHandler(None)
        self._runOutputDirPath = EXAMPLE_OUTPUT_DIR_PATH
        # get  the userWorkingPath if running in ccpn
        try: # just in case of error while running detached from the main Ccpn application
            self._application = getApplication()
            if self._application is not None:
                self._preferences = getPreferences()
                if (p := self._preferences) and (path := p.general.userWorkingPath):
                    self._runOutputDirPath = path
        except Exception as err:
            getCcpnLogger().warn(f'Cannot find CCPN preferences {err}')

        self._structureParser = None
        self._structureShapeAnalyser = None
        self._process = None
        self._pidProcess = None
        self._createWidgets()
        # enable the buttons
        self.setOkButton(callback=self._okCallback, text='Run', enabled=True)
        self.setCloseButton(callback=self._closeCallback, tipText='Close')
        self.setDefaultButton(CcpnDialogMainWidget.CLOSEBUTTON)


    def _postInit(self):
        super()._postInit()
        self._okButton = self.dialogButtons.button(self.OKBUTTON)

    def _createWidgets(self):

        row = 0
        self.runNameWidget = EntryCompoundWidget(self.mainWidget, labelText='New Run Name',
                                                 entryText='ModelAnalysis',
                                                 maximumWidths=(300, 200),
                                                 grid=(row, 0), gridSpan=(1, 1))
        row += 1
        fType = 'XLSX (*.xlsx)'
        initialDirectory = EXAMPLES_DIR_PATH # Just a starting point instead of the user home directory


        self.rateInputWidget = EntryPathCompoundWidget(parent=self.mainWidget,
                                                          compoundKwds={
                                                              'directory': str(initialDirectory),
                                                              'fileFilter': fType,
                                                              },
                                            grid=(row, 0), gridSpan=(1, 1),
                                            labelText='Rates Input File Path',
                                            entryText=str(EXAMPLE_DIR_PATH / _RATESPATH),
                                            maximumWidths=(300, 200),
                                            sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                        )
        row += 1
        self.molStructureFileInputWidget = EntryPathCompoundWidget(parent=self.mainWidget,
                                                                   labelText='Molecular Structure File Path',
                                                                   callback=self._parseMolStructureFile,
                                                                   entryText=str(EXAMPLE_DIR_PATH / _PDBPATH),
                                                                   compoundKwds={
                                                                    'directory': str(initialDirectory),
                                                                     'fileFilter': ".cif;; .pdb;;",
                                                                     },
                                                                   grid=(row, 0), gridSpan=(1, 1),
                                                                   maximumWidths=(300, 200),
                                                                   sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                                                   )
        row += 1
        self.ensembleModel_IDw = SpinBoxCompoundWidget(parent=self.mainWidget,
                                                       labelText='Ensemble Model ID',
                                                       grid=(row, 0), gridSpan=(1, 1),
                                                       value=0,
                                                       minimum=0,
                                                       maximumWidths=(300, 200),
                                                       enabled=True,
                                                       callback=self._checkMaxEnsembleModelCount,
                                                       sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                                       )
        row += 1
        self.checkMoleculePDBw = ButtonCompoundWidget(parent=self.mainWidget,
                                                      labelText='Inspect Molecular Shape',
                                                      callback=self._checkMoleculeShape,
                                                      buttonAlignment='left',
                                                      icon=Icon('icons/showStructure'),
                                                      grid=(row, 0), gridSpan=(1, 1),
                                                      minimumWidths=(300, 200),

                                                      )
        row += 1
        self.moleculeShapeW = LabelCompoundWidget(parent=self.mainWidget,
                                                      labelText='The Molecule Shape is',
                                                      grid=(row, 0), gridSpan=(1, 1),
                                                      maximumWidths=(300, 200),
                                                      sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                                      )
        self.moleculeShapeW.hide()
        row += 1
        _availableDiffusionModelNames = DiffusionModelHandler._availableDiffusionModelNames() + [sv.ALL_MODELS]
        self.diffusionModelWidget = PulldownListCompoundWidget(self.mainWidget, labelText='Diffusion Model',
                                                           texts=_availableDiffusionModelNames,
                                                            maximumWidths=(300, 200),
                                                            enable=False,
                                                            grid=(row, 0), gridSpan=(1, 1))
        row += 1
        self.dirOutputWidget = EntryPathCompoundWidget(parent=self.mainWidget,
                                                          labelText='Output Directory Path',
                                                          entryText= str(self._runOutputDirPath),
                                                          compoundKwds={
                                                              'directory': str(self._runOutputDirPath),
                                                              'fileMode': 'directory',
                                                          },
                                                          grid=(row, 0), gridSpan=(1, 1),
                                                          maximumWidths=(300, 200),
                                                          sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                        )
        row += 1
        ## input a comment here to be copied in the logger...
        self.commentWidget = EntryCompoundWidget(parent=self.mainWidget,
                                                          labelText='Comment',
                                                          grid=(row, 0), gridSpan=(1, 1),
                                                          maximumWidths=(300, 200),
                                                          sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                                          )
        row += 1

        self.makePlotsW = CheckBoxCompoundWidget(self.mainWidget, labelText='Make Plots',
                                                    checked=True,
                                                    enabled=True,
                                                    maximumWidths=(300, 200),
                                                    grid=(row, 0), gridSpan=(1, 1))

        row += 1
        _frame = MoreLessFrame(self.mainWidget, name='Advanced',  showMore=False, grid=(row, 0), gridSpan=(1, 2))
        advContentsFrame = _frame.contentsFrame
        advRow = 0

        self.sdModelsW = CheckBoxesCompoundWidget(advContentsFrame, labelText='Spectral Density Models',
                                                texts='1234',
                                                enabled=True,
                                                maximumWidths=(300, 200),
                                                 grid=(advRow, 0), gridSpan=(1, 1),
                                                 compoundKwds={
                                                     'selectAll': True,
                                                     'ensureOneAlwaysTicked':True
                                                     },
                                                 callback=self._sdmodelCallback,
                                                 )

        advRow += 1

        self.minimisationAccuracyW = PulldownListCompoundWidget(advContentsFrame, labelText='Minimisation Accuracy',
                                                                 texts=['Low', 'Medium', 'High'],
                                                                default=1,
                                                                 maximumWidths=(300, 200),
                                                                enabled=True,
                                                                 grid=(advRow, 0), gridSpan=(1, 1))

        advRow += 1

        self.errorCalculationMethod = PulldownListCompoundWidget(advContentsFrame, labelText='Error Calculation Method',
                                                            texts=['Monte Carlo'],
                                                            maximumWidths=(300, 200),
                                                            editable=False, enabled=False,
                                                            grid=(advRow, 0), gridSpan=(1, 1))

        advRow += 1
        self.errorCalculationIterationsWidget = ScientificSpinBoxCompoundWidget(advContentsFrame, labelText='Error Calculation Iterations',
                                                                        value=20, minimum=1,
                                                                        maximumWidths=(300, 200),
                                                                        grid=(advRow, 0), gridSpan=(1, 1))
        advRow += 1
        maxCpuCount = os.cpu_count()
        cpuCount = int(percentage(80, maxCpuCount)) #select 80% available CPU as default. Would need a small routine to calculate the optimal amount without creating unnecessary overheads
        cpuCount = cpuCount if cpuCount >0 else 1
        self.cpuCountW = SpinBoxCompoundWidget(advContentsFrame,
                                                       labelText='CPUs',
                                                       grid=(row, 0), gridSpan=(1, 1),
                                                       value=cpuCount,
                                                       minimum=1,
                                                       maximum=maxCpuCount,
                                                       maximumWidths=(300, 200),
                                                       enabled=True,
                                                       sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                                       )
        self.cpuCountW.spinBox.setSuffix(f' (out of {maxCpuCount})')
        advRow += 1
        self.saveMinimisationProgressW = CheckBoxCompoundWidget(advContentsFrame, labelText='Save Minimisation Progress',
                                                           tipText = 'Save the minimisation progress for each residue during the model selection phase to a dedicated file. Note that enabling this option will significantly slow down the process.',
                                                           checked=False,
                                                           # enabled=False,
                                                           maximumWidths=(300, 200),
                                                           grid=(advRow, 0), gridSpan=(1, 1))

        advRow += 1

        self.mainWidget.getLayout().setAlignment(QtCore.Qt.AlignTop)
        preSelFile = self.molStructureFileInputWidget.getText()
        if self._isStructurePathValid(preSelFile):
            self._parseMolStructureFile(preSelFile)

    def _isStructurePathValid(self, filePath):
        fp = aPath(filePath)
        if not fp.exists():
            return False
        if fp.suffix in ALLOWED_STRUCTURE_FILE_FORMATS:
            return True

    def _getMolFilePath(self):
        return self.molStructureFileInputWidget.getText()

    def _parseMolStructureFile(self, selectedFile, *args, **kwargs):
        isOk = self._isStructurePathValid(selectedFile)
        if isOk:
            self._structureParser = MolecularStructureDataParser(selectedFile)
            self._structureFilePath = selectedFile
        else:
            getCcpnLogger().debug(f'{self.__class__.__name__}. The given file is not valid.')

    def _createInputJson(self):
        """ create the inputsHandler given the user entries."""
        inputsHandler = InputsHandler()
        inputsHandler.rates_path = self.rateInputWidget.getText()
        inputsHandler.molecularStructure_path = self.molStructureFileInputWidget.getText()
        inputsHandler.comment = str(self.commentWidget.getText())
        inputsHandler.runName = str(self.runNameWidget.getText())
        return inputsHandler

    def _checkFileIsOK(self):
        selectedFile = self._getMolFilePath()
        isOk = self._isStructurePathValid(selectedFile)
        if not isOk:
            showWarning('File Not Found', 'Select a molecular structure file first.')
            return

    def _checkMoleculeShape(self, *args):

        self._checkFileIsOK()
        if self._structureParser is not None:
            moData = self._structureParser.dataFrame
            self._structureShapeAnalyser = MolecularShapeAnalyser(moData)
            shape = self._structureShapeAnalyser.getShape()
            self.diffusionModelWidget.select(shape)
            self.diffusionModelWidget.setEnabled(True)
            self.moleculeShapeW.setText(shape)
            self.moleculeShapeW.show()
            return shape

    def _checkMaxEnsembleModelCount(self, v):

        if self._structureParser is None:
            showWarning('File Not Found', 'Select a molecular structure file first.')
            return

        maxModID = self._structureParser.getMaxModelID()
        if v > maxModID:
            showWarning('Cannot select', f'The largest Model ID in the selected molecular structure is {maxModID}')
            self.ensembleModel_IDw.setValue(int(maxModID))

    def _sdmodelCallback(self, *args):
        """Ensure at least one model is selected """
        w = self.sdModelsW.checkBoxes
        checked = w.getSelectedIndexes()
        if len(checked) == 0:
            MessageDialog.showWarning('Select at least one Model', 'Select another Model to disable the current')

    def _getRunName(self):
        return self.runNameWidget.getText()

    def _runScript(self):
        # get the python  bash script path


        from ccpn.framework.PathsAndUrls import ccpnRunModelAnalysis

        args = [f'--input {self.inputsPath}',
                f'--settings {self.settingsPath}',]

        msg = f'Starting process: {ccpnRunModelAnalysis} {" ".join(args)}'
        getCcpnLogger().info(msg)

        if sys.platform == 'win32':
            process = subprocess.Popen([ccpnRunModelAnalysis] + args, creationflags=subprocess.CREATE_NEW_CONSOLE)
        else:
            process = subprocess.Popen([ccpnRunModelAnalysis] + args, start_new_session=True)
        return process

    def _closeCallback(self):
        if self._isProcessRunning():
            MessageDialog.showWarning(f'Multiple process starting with {self._pidProcess} are running', 'Terminating running processes is unsafe. Please inspect the terminal to ensure proper functioning.')
        self.reject()


    def _killProcess(self, pid):
        # The analysis is in multi processes, it is very risky to try killing it by PID. also because pids can change dynamically (at least on MacOS?) after any 'sleep
       return

    def _okCallback(self):
        self._okButton.setEnabled(False)
        outputDirPath = self.dirOutputWidget.getText()
        runName = self._getRunName()
        # create the output directory w.........................here to dump the settings and results
        runOutputDirPath = self._runOutputDirPath = aPath(fetchDir(outputDirPath, runName))
        # Create the input File
        inputsHandler = self._createInputJson()
        inputsHandler.outputDir_path = str(runOutputDirPath)
        self.inputsPath = inputsHandler.saveToFile()
        #  Create the settings file
        self.settingsHandler.diffusionModel = self.diffusionModelWidget.getText()
        self.settingsHandler.errorCalculationIterations = int(self.errorCalculationIterationsWidget.getValue())
        self.settingsHandler.maxCPUCount = int(self.cpuCountW.getValue())
        self.settingsHandler.generatePlots = bool(self.makePlotsW.isChecked())
        models = [int(v) for v in self.sdModelsW.get()]
        self.settingsHandler.spectralDensityFuncModels =models
        self.settingsHandler.minimisationAccuracy = self.minimisationAccuracyW.getText().lower()
        self.settingsHandler._updateMinimiserSettingsFromPreset()
        self.settingsHandler.ensembleModel_ID = int(self.ensembleModel_IDw.getValue())
        self.settingsHandler.storeModelSelectionMinimisationProgress = bool(self.saveMinimisationProgressW.get())

        self.settingsPath = runOutputDirPath / aPath('settings.json')
        self.settingsHandler.saveToFile(self.settingsPath)
        # Run the command-line script
        self._process = self._runScript()
        _pidProcess = str(self._process.pid)
        pidText = f'{"".join(_pidProcess[:3])}...' if len(_pidProcess)>2 else _pidProcess
        self._pidProcess = pidText
        startMessage = f'{runName} is running in the background with Bash PID suffix: {self._pidProcess}'
        getCcpnLogger().info(startMessage)

        self.setWindowTitle(startMessage)
        sys.stdout.write(f'{startMessage}.\n')
        self._checkProcess()

    def _isProcessRunning(self):
        if self._process is None:
            return False
        returnCode = self._process.poll()
        if returnCode is None:  # Process is still running
            return True
        else:
            return False

    def _checkProcess(self):
        # Check if the process is still running
        isRunning = self._isProcessRunning()
        if isRunning:  # Process is still running
            self.setWindowTitle(f'Running in the background with PID suffix: {self._pidProcess}')
            QtCore.QTimer.singleShot(5000, self._checkProcess)  # Check again after 5 second
        else:  # Process has finished
            self.setWindowTitle(f'Process completed')
            self._okButton.setEnabled(True) #allow to re-run with the same settings



if __name__ == '__main__':
    from ccpn.ui.gui.widgets.Application import TestApplication
    app = TestApplication()
    popup = RunModelAnalysisPopup()
    popup.show()
    popup.raise_()
    app.start()
