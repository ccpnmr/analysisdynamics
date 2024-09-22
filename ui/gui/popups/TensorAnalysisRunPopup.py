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
from ccpn.ui.gui.widgets.MoreLessFrame import MoreLessFrame
from ccpn.util.Path import aPath, fetchDir
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.AnalysisDynamics.lib.modelAnalysis import SettingsHandler, InputsHandler
from ccpn.ui.gui.widgets.CompoundWidgets import (EntryCompoundWidget, EntryPathCompoundWidget, PulldownListCompoundWidget, SpinBoxCompoundWidget,
                                                 ScientificSpinBoxCompoundWidget, CheckBoxCompoundWidget, CheckBoxesCompoundWidget, ButtonCompoundWidget, LabelCompoundWidget)
from ccpn.util.Logging import getLogger

# Examples while in alpha testing
# get From Demo Data
from ccpn.framework.PathsAndUrls import testProjectsPath
# Pre-populate Examples while in alpha testing

EXAMPLES_DIR_PATH = testProjectsPath / 'CcpnModelAnalysisTutorial'
EXAMPLE_OUTPUT_DIR_PATH = EXAMPLES_DIR_PATH / aPath('gb1')
EXAMPLE_DIR_PATH = EXAMPLES_DIR_PATH / aPath('gb1/inputs/')
_RATESPATH = aPath('GB1_rates.xlsx')
_PDBPATH = aPath('gb1.pdb')

class RunTensorAnalysisPopup(CcpnDialogMainWidget):
    """

    """
    FIXEDWIDTH = True
    FIXEDHEIGHT = False

    title = 'Run Tensor Analysis (Alpha)'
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
                                                          entryText= str(self._initialDirectory),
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

        parser = PDBParser(QUIET=True, )
        structure = parser.get_structure("protein", str(gb1))
        # structure = getStructure(ensemble)

        coords = _getCoords(structure)
        com = _getCOM(coords)
        dist2 = _getSquaredDistances(coords, com)
        gyrationRadius = _getGyrationRadius(dist2)
        tensor = _calculateGyrationTensor(coords, com)
        eigenvalues = _getEigenvalues(tensor)
        eigenvectors = _getEigenvectors(tensor)
        structureIsotropic = _isStructureIsotropic(eigenvalues)
        structureAxiallySymmetric = _isStructureAxiallySymmetric(eigenvalues)
        structureFullyAnisotropic = _isStructureFullyAnisotropic(eigenvalues)

        print("Radius of Gyration:", gyrationRadius)
        print("eigenvalues:", eigenvalues)
        print("eigenvectors:\n", eigenvectors)
        print(f"The RoG tensor is approx_isotropic?  {structureIsotropic}")
        print(f"The RoG tensor is approximately axially symmetric?  {structureAxiallySymmetric}")
        print(f"The RoG tensor is Fully Anisotropic?  {structureFullyAnisotropic}")
        if _isStructureAxiallySymmetric:
            shape = _determineSpheroidShape(eigenvalues)
            print(f"The overall shape is  {shape}")

        # Example usage Axially symmetric rotational diffusion. :
        print('==' * 10, 'ANGLES: ')
        Dperpendicular, Dparallel = _calculateDperpendicularDparallelEigenvalues(eigenvalues)
        print(f"_|_D_perpendicular:  {Dperpendicular};  // D_parallel : {Dparallel}")
        print(f"RATIO D_parallel/ D_perpendicular : {Dparallel / Dperpendicular}")
        pa = _getPrincipalAxisDiffusion(eigenvalues, eigenvectors)
        vectorsDict = _calculate_NH_vectors(structure)
        anglesByRes = _calculateThetaAnglesByVectors(vectorsDict, pa)
        for residue_id, angleValues in anglesByRes.items():
            angle, std = angleValues
            # print(f'Residue {residue_id} angle: {angle}')

        cosines = _calculateDirectionCosinesByVectors(vectorsDict, tensor)

    def _okCallback(self):

        outputDirPath = self.dirOutputWidget.getText()
        runName = self.runNameWidget.getText()
        runOutputDirPath = self._runOutputDirPath = aPath(fetchDir(outputDirPath, runName))
        getLogger().info(f'Output in directory: {runOutputDirPath} ')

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
