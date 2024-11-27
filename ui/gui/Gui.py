"""
AnalysisDynamics Gui
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2024"
__credits__ = ("Ed Brooksbank, Morgan Hayward, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Daniel Thompson",
               "Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2024-11-13 08:49:49 +0000 (Wed, November 13, 2024) $"
__version__ = "$Revision: 3.2.10.GWV $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Geerten Vuister $"
__date__ = "$Date: 2024-11-12 17:28:40 +0000 (Fri, Nov 12, 2024) $"
#=========================================================================================
# Start of code
#=========================================================================================

from ccpn.AnalysisAssign.gui.Gui import AnalysisAssignGui

from ccpn.ui.gui.menus.MenuDefs import MACRO_MENU
from ccpn.ui.gui.menus._MenuItems import Menu, Action, Separator
from ccpn.ui.gui.widgets.MessageDialog import showWarning, showInfo, showOkCancel

from ccpn.util.decorators import logCommand


class AnalysisDynamicsGui(AnalysisAssignGui):
    """Extended Gui interface for AnalysisDynamics
    """

    def _getMenuDefs(self):
        """:return the MenuDefs instance; modified with AnalysisMetabolomics menu additions
        """
        def _returnFalse(node):
            return False
        
        menuDefs = super()._getMenuDefs()

        menuDef = \
    Menu('Dynamics',
                
            Action("Imports...", self._showNotImplemented, _returnFalse),
            Action("Exports...",  self._showNotImplemented, _returnFalse),
            
            Separator(),
            Action("Relaxation Analysis (Beta)", self.showRelaxationModule),
            Action("ETA Analysis... ", self._showNotImplemented, _returnFalse),
            Action("Rates Report... ", self._showNotImplemented, _returnFalse),

            Separator(),
            Action("Consistency Tests...", self._showRunConsistencyTestPopup, ),
            Action("Gyration Tensor Analysis...", self._showRunGyrationTensorAnalysisPopup ),
            Action("Models Analysis...", self._showRunModelAnalysisPopup, shortcut='ma'),

            Separator(),
            Action("CEST Analysis...", self._showNotImplemented, _returnFalse),
            Action("CPMG Analysis...", self._showNotImplemented, _returnFalse),

            Separator(),
            Action("More...", self._showNotImplemented, _returnFalse),
                
    ) # end menu Dynamics

        # put it before the MACRO_MENU
        menuDefs.insertBefore([MACRO_MENU], menuDef=menuDef)

        return menuDefs

    def _showNotImplemented(self):
        """Show a not implemented popup
        """
        from ccpn.ui.gui.widgets.MessageDialog import showWarning
        showWarning('Not implemented yet!',  'This function has not been implemented in the current version')

    def _showRunGyrationTensorAnalysisPopup(self, *args):
        from ccpn.AnalysisDynamics.ui.gui.popups.TensorAnalysisRunPopup import RunTensorAnalysisPopup
        popup = RunTensorAnalysisPopup(parent=self.mainWindow)
        popup.show()
        popup.raise_()

    def _showRunModelAnalysisPopup(self, *args):
        from ccpn.AnalysisDynamics.ui.gui.popups.ModelAnalysisRunPopup import RunModelAnalysisPopup
        popup = RunModelAnalysisPopup(parent=self.mainWindow)
        popup.show()
        popup.raise_()

    def _showRunConsistencyTestPopup(self, *args):
        from ccpn.AnalysisDynamics.macros.ConsistencyTestMacro import RunConsistencyTestPopup
        popup = RunConsistencyTestPopup(parent=self.mainWindow)
        popup.show()
        popup.raise_()

