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
from PyQt5 import QtCore, QtWidgets
from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.util.Path import aPath, fetchDir
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.AnalysisDynamics.lib.modelAnalysis import SettingsHandler, InputsHandler, structureLib, MALogger
from ccpn.ui.gui.widgets.CompoundWidgets import (EntryCompoundWidget, EntryPathCompoundWidget, PulldownListCompoundWidget, SpinBoxCompoundWidget,
                                                 ScientificSpinBoxCompoundWidget, CheckBoxCompoundWidget, CheckBoxesCompoundWidget, ButtonCompoundWidget, LabelCompoundWidget)
from ccpn.util.Logging import getLogger
from ccpn.framework.PathsAndUrls import testProjectsPath
import datetime


TA_log_NAME = 'TA_log'

# Pre-populate Examples while in alpha testing
EXAMPLES_DIR_PATH = testProjectsPath / 'CcpnModelAnalysisTutorial'
EXAMPLE_OUTPUT_DIR_PATH = EXAMPLES_DIR_PATH
EXAMPLE_DIR_PATH = EXAMPLES_DIR_PATH / aPath('GyrationTensorAnalysis/')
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
                         size=(315, 300), minimumSize=None, **kwds)

        self.settingsHandler = SettingsHandler(None)
        self._initialDirectory = EXAMPLES_DIR_PATH # Just a starting point instead of the user home directory
        self._runOutputDirPath = ''

        self._createWidgets()
        # enable the buttons
        self.setOkButton(callback=self._okCallback, text='Run', enabled=True)
        self.setCloseButton(callback=self.reject, tipText='Close')
        self.setDefaultButton(CcpnDialogMainWidget.CLOSEBUTTON)

    def _postInit(self):
        super()._postInit()
        self._okButton = self.dialogButtons.button(self.OKBUTTON)

    def _createWidgets(self):

        row = 0
        self.runNameWidget = EntryCompoundWidget(self.mainWidget, labelText='New Run Name',
                                                 entryText='TensorAnalysis',
                                                 maximumWidths=(200, 200),
                                                 grid=(row, 0), gridSpan=(1, 1))
        row += 1

        row += 1
        self.pdbInputWidget = EntryPathCompoundWidget(parent=self.mainWidget,
                                        labelText='PDB Input File Path',
                                        entryText=str(EXAMPLE_DIR_PATH / _PDBPATH),
                                        compoundKwds={
                                            'directory': str(self._initialDirectory),
                                         'fileFilter': '.pdb',
                                         },
                                        grid=(row, 0), gridSpan=(1, 1),
                                        maximumWidths=(200, 200),
                                        sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                        )
        row += 1

        self.ensambleNumW = SpinBoxCompoundWidget(parent=self.mainWidget,
                                                      labelText='Ensamble',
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

        self.mainWidget.getLayout().setAlignment(QtCore.Qt.AlignTop)


    def _checkMaxEnsembleCount(self, v):
        from ccpn.ui.gui.widgets.MessageDialog import showWarning
        from ccpn.AnalysisDynamics.lib.modelAnalysis.src.diffusionTensors.structureLib import _getEnsembleCount
        path = self.pdbInputWidget.getText()
        if not path:
            showWarning('File Not Found', 'Select a molecular structure file first.')
            return
        ensambleCount = _getEnsembleCount(path)
        if v > ensambleCount:
            showWarning('Cannot select', f'The provided molecular structure contains only {ensambleCount} ensembles.')
            self.ensambleNumW.setValue(int(ensambleCount))
    
    def _runScript(self):
        # load the pdb
        # calculate any values
        #  put in a log file
        #
        #  calculate angles
        # export tables
        # run pymol

        _resultPath = aPath(self.runOutputDirPath)
        runTime = datetime.datetime.now().strftime("%d-%m-%y_%H-%M")
        pdbfile = self.pdbInputWidget.getText()
        aPathPdbFile = aPath(pdbfile)
        fileName = aPathPdbFile.stem

        self._resultPath = _resultPath / f'{self.runName}_{fileName}_{runTime}.txt'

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

        with open(self._resultPath, 'w') as resultFile:
            writeResult = resultFile.write
            returnLine = '\n'
            writeResult('Gyration Tensor Analysis Results')
            writeResult(returnLine)
            writeResult(f'\n~~~~ PDB Summary ~~~~\n')
            writeResult(returnLine)

            writeResult(f'File Path: {pdbfile}\n')
            writeResult(f'File name: {fileName}\n')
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
            writeResult(f'Is the Molecule (approximately) Isotropic? {"Yes" if structureIsotropic else "No"}\n')
            writeResult(f'Is the Molecule (approximately) Axially-Symmetric? {"Yes" if structureAxiallySymmetric else "No"}\n')
            writeResult(f'Is the Molecule (approximately) Anisotropic? {"Yes" if structureFullyAnisotropic else "No"}\n')

            # if structureIsotropic:
            #     writeResult(returnLine)
            #     writeResult('\n ---Isotropic Summary --- \n')
            #     writeResult(returnLine)

            if structureAxiallySymmetric:
                writeResult(returnLine)
                writeResult('\n --- Axially-Symmetric Summary --- \n')
                writeResult(returnLine)
                shape = structureLib._determineSpheroidShape(eigenvalues)
                writeResult(f'The Overall Shape is {shape}\n')
                Rperpendicular, Rparallel = structureLib._calculateRperpendicularRparallelEigenvalues(eigenvalues)
                writeResult(f'R Perpendicular {PERPENDICULAR_SYMBOL} ({A_SQUARED}) : {Rperpendicular}\n')
                writeResult(f'R Parallel {PARALLEL_SYMBOL} ({A_SQUARED}): {Rparallel}\n')
                writeResult(f'Ratio {PARALLEL_SYMBOL}/{PERPENDICULAR_SYMBOL}: {Rparallel / Rperpendicular}\n')
                
                writeResult(returnLine)

                writeResult(f'\n~~~~ Theta Angles ({CAPITAL_THETA_SYMBOL}) in {DEGREE_SYMBOL} ~~~~ \n')
                pa = structureLib._getPrincipalAxisDiffusion(eigenvalues, eigenvectors)
                anglesByRes = structureLib._calculateThetaAnglesByVectors(vectorsDict, pa)
                for residue_id, angleValues in anglesByRes.items():
                    angle, std = angleValues
                    writeResult(f'Residue {residue_id} Theta angle: {angle}\n')
                
                writeResult(returnLine)

            # if structureFullyAnisotropic:
            #     writeResult(returnLine)
            #     writeResult('\n --- Anisotropic Summary --- \n')
            #     writeResult(returnLine)

            writeResult(returnLine)
            writeResult('\n~~~~ Direction Cosine Angles (x, y, z) ~~~~\n')
            writeResult(returnLine)

            cosines = structureLib._calculateDirectionCosinesByVectors(vectorsDict, gyrationTensor)
            for residue_id, angleValues in cosines.items():
                angle = angleValues
                writeResult(f'Residue {residue_id}: {" ".join(f"{item:8.4f}" for item in angle)}\n')

            writeResult(f'\n~~~~ End Results ~~~~ \n')

    def _okCallback(self):

        outputDirPath = self.dirOutputWidget.getText()
        self.runName = self.runNameWidget.getText()
        self.runOutputDirPath = self._runOutputDirPath = aPath(fetchDir(outputDirPath, self.runName))
        getLogger().info(f'Output in directory: {self.runOutputDirPath} ')

        self._runScript()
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
