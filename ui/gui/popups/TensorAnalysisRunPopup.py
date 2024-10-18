"""
This popup is used for  starting the alpha release of  the Structure tensor analysis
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
import pandas as pd
from PyQt5 import QtCore, QtWidgets
from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.util.Path import aPath, fetchDir
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.AnalysisDynamics.lib.modelAnalysis import SettingsHandler, InputsHandler, structureLib, MALogger
from ccpn.ui.gui.widgets.CompoundWidgets import (EntryCompoundWidget, EntryPathCompoundWidget, PulldownListCompoundWidget, SpinBoxCompoundWidget,
                                                 ScientificSpinBoxCompoundWidget, CheckBoxCompoundWidget, CheckBoxesCompoundWidget, ButtonCompoundWidget, LabelCompoundWidget)
from ccpn.util.Logging import getLogger
from ccpn.framework.PathsAndUrls import testProjectsPath, analysisDynamicsPath
import datetime


TA_log_NAME = 'TA_log'

# Pre-populate Examples while in alpha testing
EXAMPLES_DIR_PATH = testProjectsPath / 'CcpnModelAnalysisTutorial'
EXAMPLE_OUTPUT_DIR_PATH = EXAMPLES_DIR_PATH
EXAMPLE_DIR_PATH = EXAMPLES_DIR_PATH / aPath('GyrationTensorAnalysisData/')
_PDBPATH = aPath('gb1.pdb')

PARALLEL_SYMBOL = '\u2225'
PERPENDICULAR_SYMBOL = '\u22A5'
CAPITAL_THETA_SYMBOL = '\u0398'
ANGSTROM_SYMBOL = '\u00C5'
SUPERSCRIPT  = '\u00B2'
DEGREE_SYMBOL = '\u00B0'
A_SQUARED = f'{ANGSTROM_SYMBOL}{SUPERSCRIPT}'

class RunTensorAnalysisPopup(CcpnDialogMainWidget):
    """

    """
    FIXEDWIDTH = True
    FIXEDHEIGHT = False

    title = 'Run Gyration Tensor Analysis (Alpha)'
    def __init__(self, parent=None, title=title,  **kwds):
        super().__init__(parent, setLayout=True, windowTitle=title,
                         size=(215, 100), minimumSize=None, **kwds)

        self.settingsHandler = SettingsHandler(None)
        self._initialDirectory = EXAMPLES_DIR_PATH # Just a starting point instead of the user home directory
        self._runOutputDirPath = ''

        self._createWidgets()
        # enable the buttons
        self.setOkButton(callback=self._okCallback, text='Run ', enabled=True)
        self.setCloseButton(callback=self.reject, tipText='Close')
        self.setDefaultButton(CcpnDialogMainWidget.CLOSEBUTTON)

    def _postInit(self):
        super()._postInit()
        self._okButton = self.dialogButtons.button(self.OKBUTTON)

    def _createWidgets(self):

        row = 0
        self.runNameWidget = EntryCompoundWidget(self.mainWidget, labelText='New Run Name',
                                                 entryText='GyrationTensorAnalysis',
                                                 maximumWidths=(200, 200),
                                                 grid=(row, 0), gridSpan=(1, 1))
        row += 1

        row += 1
        self.pdbInputWidget = EntryPathCompoundWidget(parent=self.mainWidget,
                                        labelText='PDB Input File Path',
                                        entryText=str(EXAMPLE_DIR_PATH / _PDBPATH),
                                        compoundKwds={
                                            'directory': str(self._initialDirectory),
                                         'fileFilter': '*.pdb',
                                         },
                                        grid=(row, 0), gridSpan=(1, 1),
                                        maximumWidths=(200, 200),
                                        sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                        )
        row += 1

        self.ensembleNumW = SpinBoxCompoundWidget(parent=self.mainWidget,
                                                      labelText='Ensemble Model',
                                                      grid=(row, 0), gridSpan=(1, 1),
                                                      value=1,
                                                      minimum=-1,
                                                      maximumWidths=(200, 200),
                                                       enabled=True,
                                                       callback=self._checkMaxEnsembleCount,
                                                      sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                                      )

        row += 1
        self.dirOutputWidget = EntryPathCompoundWidget(parent=self.mainWidget,
                                                          labelText='Output Directory Path',
                                                          entryText= str(EXAMPLE_DIR_PATH),
                                                          compoundKwds={
                                                              'directory': str(self._initialDirectory),
                                                              'fileMode': 'directory',
                                                          },
                                                          grid=(row, 0), gridSpan=(1, 1),
                                                          maximumWidths=(200, 200),
                                                          sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                        )

        row += 1
        self.openPymolW = CheckBoxCompoundWidget(parent=self.mainWidget,
                                                       labelText='Open PyMOL',
                                                        checked=True,
                                                       grid=(row, 0), gridSpan=(1, 1),
                                                       maximumWidths=(200, 200),
                                                       sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                                       )


        self.mainWidget.getLayout().setAlignment(QtCore.Qt.AlignTop)


    def _checkMaxEnsembleCount(self, v):
        from ccpn.ui.gui.widgets.MessageDialog import showWarning
        from ccpn.AnalysisDynamics.lib.modelAnalysis.src.diffusionTensors.structureLib import _getEnsembleCount
        path = self.pdbInputWidget.getText()
        if not path:
            showWarning('File Not Found', 'Select a molecular structure file first.')
            return
        ensembleCount = _getEnsembleCount(path)
        if v > ensembleCount:
            showWarning('Cannot select', f'The provided molecular structure contains only {ensembleCount} ensembles.')
            self.ensembleNumW.setValue(int(ensembleCount))
    
    def _runScript(self):

        _resultPath = aPath(self.runOutputDirPath)
        runTime = datetime.datetime.now().strftime("%d-%m-%y_%H-%M")
        pdbfile = self.pdbInputWidget.getText()
        aPathPdbFile = aPath(pdbfile)
        fileName = aPathPdbFile.stem
        logFileName = f'{self.runName}_{fileName}_{runTime}'
        self._vectorFileName = _resultPath /  f'Vectors_{fileName}_{runTime}.csv'
        self._thetaFileName = _resultPath /  f'Thetas_{fileName}_{runTime}.csv'
        self._cosFileName = _resultPath /  f'Directional_Cosines_{fileName}_{runTime}.csv'
        self._eigenDataFileName = _resultPath / f'EigenData_{fileName}_{runTime}.csv'
        baseResultPath = _resultPath / f'{logFileName}'
        self._resultPath = f'{baseResultPath}.txt'
        ensembleN = int(self.ensembleNumW.getValue())
        ensembleN = structureLib._convertEnsembleSelection(ensembleN)
        structure = structureLib.getStructure(pdbfile)
        pdbSummary = structureLib.getPdbSummary(structure)
        chainSequences = structureLib.getChainSequences(structure)
        chainNames = ({", ".join(pdbSummary["chainNames"])})

        coords = structureLib._getCoords(structure)
        com = structureLib._getCOM(coords)
        dist2 = structureLib._getSquaredDistances(coords, com)
        gyrationRadius = structureLib._getGyrationRadius(dist2)
        gyrationTensor = structureLib._calculateGyrationTensor(coords, com)
        eigenvalues = structureLib._getEigenvalues(gyrationTensor)
        eigenvectors = structureLib._getEigenvectors(gyrationTensor)
        structureIsotropic = structureLib._isStructureIsotropic(eigenvalues)
        if structureIsotropic:
            structureAxiallySymmetric = False
        else:
            structureAxiallySymmetric = structureLib._isStructureAxiallySymmetric(eigenvalues)
        structureFullyAnisotropic = structureLib._isStructureFullyAnisotropic(eigenvalues)
        vectorsDict = structureLib._calculate_NH_vectors(structure)

        # NHVectors
        df = structureLib.calculateNHVectorsToDataFrame(structure)
        if not df.empty:
            df = df[df[structureLib.MODEL_ID]==ensembleN] # export only the selected ensemble
            df.to_csv(self._vectorFileName)

            cosAnglesDf = structureLib._calculateDirectionCosinesFromVectorsDf(df, gyrationTensor)
            cosAnglesDf.to_csv(self._cosFileName)

            if structureAxiallySymmetric:
                pa = structureLib._getPrincipalAxisDiffusion(eigenvalues, eigenvectors)
                thetaDf = structureLib._calculateThetaAnglesFromVectorDf(df, pa)
                thetaDf.to_csv(self._thetaFileName)

        with open(self._resultPath, 'w') as resultFile:
            writeResult = resultFile.write
            returnLine = '\n'
            writeResult('Gyration Tensor Analysis Results')
            writeResult(returnLine)
            writeResult(f'\n~~~~ PDB Summary ~~~~\n')
            writeResult(returnLine)

            writeResult(f'File Path: {pdbfile}\n')
            writeResult(f'Molecule ID: {fileName}\n')
            writeResult(f'Structure ID: {pdbSummary["structureId"]}\n')
            writeResult(f'Number of Models (Ensemble): {pdbSummary["numModels"]}\n')
            writeResult(f'Number of Chains: {pdbSummary["numChains"]} \n')
            writeResult(f'Number of Residues: {pdbSummary["numResidues"]}\n')
            writeResult(f'Number of Atoms: {pdbSummary["numAtoms"]}\n')

            writeResult(returnLine)
            writeResult(f'\n~~~~ Chain Sequences ~~~~\n')
            writeResult(returnLine)

            for chainNum, (chainId, sequence) in enumerate(chainSequences.items()):
                writeResult(f'Chain {chainNum+1} sequence: {sequence}\n')

            writeResult(returnLine)
            writeResult(f'\n~~~~ Gyration Tensor Summary ~~~~\n')
            writeResult(returnLine)
            writeResult(f'Radius of Gyration ({ANGSTROM_SYMBOL}): {gyrationRadius}\n')
            writeResult(f'Centre of Mass (COM) ({ANGSTROM_SYMBOL}): {" ".join(f"{item:8.4f}" for item in com)} \n')
            writeResult(f'Eigenvalues ({A_SQUARED}): {" ".join(f"{item:8.4f}" for item in eigenvalues)} \n')
            writeResult(returnLine)

            writeResult('Eigenvectors (unitless):\n')
            for row in eigenvectors:
                writeResult(f'''{''.join(f'{item:8.4f}' for item in row)}\n''')
            writeResult(returnLine)

            writeResult(f'Gyration Tensor ({A_SQUARED}): \n')
            for row in gyrationTensor:
                writeResult(f'''{''.join(f'{item:8.4f}' for item in row)}\n''')
            
            writeResult(returnLine)
            writeResult('\n~~~~ General Molecular Shape ~~~~\n')
            writeResult(returnLine)
            writeResult(f'Molecule (approximately) Isotropic: {"Yes" if structureIsotropic else "No"}\n')
            writeResult(f'Molecule (approximately) Axially-Symmetric: {"Yes" if structureAxiallySymmetric else "No"}\n')
            writeResult(f'Molecule (approximately) Anisotropic: {"Yes" if structureFullyAnisotropic else "No"}\n')

            if structureIsotropic:
                writeResult(returnLine)
                writeResult('\n --- Isotropic Summary --- \n')
                writeResult(returnLine)
                principalAxis = structureLib.getPrincipalAxisDiffusionIsotropic(eigenvalues, eigenvectors).get_array()
                v = f'''{''.join(f'{item:8.4f}' for item in principalAxis)}\n'''
                writeResult(f'Diffusion Axes:\n')
                for i in range(3):
                    writeResult(f'{v}')
                writeResult(returnLine)

            if structureAxiallySymmetric:
                writeResult(returnLine)
                writeResult('\n --- Axially-Symmetric Summary --- \n')
                writeResult(returnLine)
                shape = structureLib._determineSpheroidShape(eigenvalues)
                Rperpendicular, Rparallel = structureLib._calculateRperpendicularRparallelEigenvalues(eigenvalues)
                principalAxis = structureLib._getPrincipalAxisDiffusion(eigenvalues, eigenvectors).get_array()
                writeResult(f'Overall Shape: {shape}\n')
                writeResult(f'R Perpendicular {PERPENDICULAR_SYMBOL} ({A_SQUARED}) : {Rperpendicular}\n')
                writeResult(f'R Parallel {PARALLEL_SYMBOL} ({A_SQUARED}): {Rparallel}\n')
                writeResult(f'Ratio {PARALLEL_SYMBOL}/{PERPENDICULAR_SYMBOL}: {Rparallel / Rperpendicular}\n')
                v = f'''{''.join(f'{item:8.4f}' for item in principalAxis)}\n'''
                writeResult(f'Principal Axis of Diffusion:  {v}\n')
                writeResult(returnLine)

            if structureFullyAnisotropic:
                writeResult(returnLine)
                writeResult('\n --- Anisotropic Summary --- \n')
                writeResult(returnLine)
                principalAxisVectors = structureLib.getPrincipalAxesDiffusionAnisotropic(eigenvalues, eigenvectors)
                writeResult(f'Principal Axes of Diffusion: \n')
                principalAxis = [v.get_array() for v in principalAxisVectors]
                for ax in principalAxis:
                    v = f'''{''.join(f'{item:8.4f}' for item in ax)}\n'''
                    writeResult(f'{v}')
                writeResult(returnLine)

            eigenData = {
                'Eigenvalues'   : eigenvalues,
                'Eigenvector_X': eigenvectors[:, 0],
                'Eigenvector_Y': eigenvectors[:, 1],
                'Eigenvector_Z': eigenvectors[:, 2]
                }

            eigenDataDf = pd.DataFrame(eigenData)
            eigenDataDf.to_csv(self._eigenDataFileName, index=False)

            writeResult(f'\n~~~~ Other Files ~~~~ \n')
            writeResult(returnLine)
            writeResult(f'EigenData Exported in: {self._eigenDataFileName}')
            writeResult(returnLine)
            writeResult(returnLine)
            writeResult(f'Vectors Exported in: {self._vectorFileName}')
            writeResult(returnLine)
            writeResult(f'Directional Cosines Exported in: {self._cosFileName}')
            writeResult(returnLine)
            if structureAxiallySymmetric:
                writeResult(f'Theta angles Exported in: {self._thetaFileName}')

            writeResult(f'\n~~~~ End Results ~~~~ \n')

    def _runOnPymol(self):
        from ccpn.framework.Application import getApplication
        import os
        import subprocess
        from ccpn.util.Common import copyToClipboard

        application = getApplication()
        if application is None:
            MessageDialog.showMessage('Cannot run pymol', 'Run this popup from within the main CcpNmr Application')
            return
        pymolPath = application.preferences.externalPrograms.pymol
        if not os.path.exists(pymolPath):
            ok = MessageDialog.showOkCancelWarning('Molecular Viewer not Set', 'Select the executable file on preferences')
            if ok:
                from ccpn.ui.gui.popups.PreferencesPopup import PreferencesPopup
                pp = PreferencesPopup(parent=self.mainWindow, mainWindow=self.mainWindow)
                pp.tabWidget.setCurrentIndex(pp.tabWidget.count() - 1)
                pp.exec_()
                return
        pymolTensorPath = aPath('macros/pymol_GyrationTensorMacro.py')
        pymol_script = analysisDynamicsPath / pymolTensorPath
        pdb_file = self.pdbInputWidget.getText()
        axes_file = self._eigenDataFileName
        import sys
        try:
            # Build the command
            cmd = [
                str(pymolPath),  # PyMOL executable
                '-r', str(pymol_script),  # Run the PyMOL Python script
                '--', str(pdb_file), str(axes_file)  # Script arguments: PDB and axes CSV
                ]


            if sys.platform == 'win32':
                process = subprocess.Popen(cmd, creationflags=subprocess.CREATE_NEW_CONSOLE)
            else:
                cmd = f"""
                export PYTHONHOME=/usr/
                {str(pymolPath)} -r {str(pymol_script)} -- {str(pdb_file)} {str(axes_file)}
                """

                process = subprocess.Popen(['bash', '-c', cmd], start_new_session=True)

            # Start PyMOL asynchronously
            cmdTorun = ' '.join(cmd)
            getLogger().info(f'Running PyMol Script:\n {cmdTorun}')


            COPY = 'Copy Path to Clipboard'
            COPYPYMOLEXEC = 'Copy PyMOL Script to Clipboard'
            reply = MessageDialog.showMulti('Gyration Tensor Analysis', f'Check log and results in {str(self._runOutputDirPath)}',
                                            texts=['Close', COPY, COPYPYMOLEXEC],
                                            iconPath='icons/dialog-ok',
                                            parent=self)
            if reply == COPY:
                copyToClipboard([str(self._runOutputDirPath)])

            if reply == COPYPYMOLEXEC:
                copyToClipboard([cmdTorun])


            return process

        except Exception as e:
            getLogger().warn(f"Failed to run PyMOL script: {e}")
            return None

    def _okCallback(self):

        outputDirPath = self.dirOutputWidget.getText()
        self.runName = self.runNameWidget.getText()
        self.runOutputDirPath = self._runOutputDirPath = aPath(fetchDir(outputDirPath, self.runName))
        getLogger().info(f'Output in directory: {self.runOutputDirPath} ')

        self._runScript()
        if self.openPymolW.get():
            self._runOnPymol()
        self._okButton.setEnabled(False)
        self.accept()
        # MessageDialog.showMessage('Minimisation Started', f'Process running on the background. \nResults in {str(runOutputDirPath)}')



if __name__ == '__main__':
    from ccpn.ui.gui.widgets.Application import TestApplication
    app = TestApplication()
    popup = RunTensorAnalysisPopup()
    popup.show()
    popup.raise_()
    app.start()
