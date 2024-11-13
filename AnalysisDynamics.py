"""
Module Documentation here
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
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2018-12-20 15:44:34 +0000 (Thu, December 20, 2018) $"
#=========================================================================================
# Start of code
#=========================================================================================

from ccpn.framework.Version import applicationVersion
from ccpn.framework.Application import ANALYSIS_DYNAMICS
from ccpn.AnalysisAssign.AnalysisAssign import Assign
from ccpn.util.decorators import logCommand


class Dynamics(Assign):
    """Root class for Screen application
    """
    applicationName = ANALYSIS_DYNAMICS
    applicationVersion = applicationVersion


    #########################################    Start setup Menu      #############################################
    def _getUI(self):
        """Get the user interface
        :return a Ui instance
        """
        if self.args.interface == 'Gui':
            from ccpn.AnalysisDynamics.ui.gui.Gui import AnalysisDynamicsGui
            ui = AnalysisDynamicsGui(application=self)

        else:
            from ccpn.ui.Ui import NoUi
            ui = NoUi(application=self)

        return ui

    # GWV 12/11/2024; now in AnalysisDynamics/ui/gui/Gui
    # def _setupMenus(self):
    #     super()._setupMenus()
    #
    #     menuSpec = ('Dynamics',
    #                 [
    #                     ("Imports...", self._showNotImplemented, [('enabled', False)]),
    #                     ("Exports...",  self._showNotImplemented, [('enabled', False)]),
    #                     (),
    #                     ("Relaxation Analysis (Beta)", self.showRelaxationModule),
    #                     ("ETA Analysis... ", self._showNotImplemented, [('enabled', False)]),
    #                     ("Rates Report... ", self._showNotImplemented, [('enabled', False)]),
    #                     (),
    #                     ("Consistency Tests...", self._showRunConsistencyTestPopup, [('enabled', True)]),
    #                     ("Gyration Tensor Analysis...", self._showRunGyrationTensorAnalysisPopup, [('enabled', True)]),
    #                     ("Models Analysis...", self._showRunModelAnalysisPopup, [('shortcut', 'ma'), ('enabled', True)]),
    #                     (),
    #                     ("CEST Analysis...", self._showNotImplemented, [('enabled', False)]),
    #                     ("CPMG Analysis...", self._showNotImplemented, [('enabled', False)]),
    #                     (),
    #                     ("More...", self._showNotImplemented, []),
    #                     ]
    #                 )
    #
    #     self._addApplicationMenuSpec(menuSpec)
    #
    # def _showNotImplemented(self):
    #     """Show a not implemented popup
    #     """
    #     from ccpn.ui.gui.widgets.MessageDialog import showWarning
    #     showWarning('Not implemented yet!',  'This function has not been implemented in the current version')
    #
    # def _showRunGyrationTensorAnalysisPopup(self, *args):
    #     from ccpn.AnalysisDynamics.ui.gui.popups.TensorAnalysisRunPopup import RunTensorAnalysisPopup
    #     popup = RunTensorAnalysisPopup(parent=self.ui.mainWindow)
    #     popup.show()
    #     popup.raise_()
    #
    # def _showRunModelAnalysisPopup(self, *args):
    #     from ccpn.AnalysisDynamics.ui.gui.popups.ModelAnalysisRunPopup import RunModelAnalysisPopup
    #     popup = RunModelAnalysisPopup(parent=self.ui.mainWindow)
    #     popup.show()
    #     popup.raise_()
    #
    # def _showRunConsistencyTestPopup(self, *args):
    #     from ccpn.AnalysisDynamics.macros.ConsistencyTestMacro import RunConsistencyTestPopup
    #     popup = RunConsistencyTestPopup(parent=self.ui.mainWindow)
    #     popup.show()
    #     popup.raise_()
    #
    #########################################    End setup Menus      #############################################
