"""
init file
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
__dateModified__ = "$dateModified: 2024-06-28 10:33:01 +0100 (Fri, June 28, 2024) $"
__version__ = "$Revision: 3.2.2 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2024-04-04 12:39:28 +0100 (Thu, April 04, 2024) $"
#=========================================================================================
# Start of code
#=========================================================================================


##  ~~~  IO  ~~~  ##
from ccpn.AnalysisDynamics.lib.modelAnalysis.src.io.Outputs import OutputsHandler
from ccpn.AnalysisDynamics.lib.modelAnalysis.src.io.Inputs import InputsHandler
from ccpn.AnalysisDynamics.lib.modelAnalysis.src.io.Settings import SettingsHandler
from ccpn.AnalysisDynamics.lib.modelAnalysis.src.diffusionModels.DiffusionModelABC import DiffusionModelHandler
from ccpn.AnalysisDynamics.lib.modelAnalysis.src.io.Logger import MALogger, MA_USR_LOGGER, MA_INTERNAL_LOGGER, getModelAnalysisLogger

##  ~~~  Structure lib  ~~~  ##

from ccpn.AnalysisDynamics.lib.modelAnalysis.src.diffusionTensors.MolecularStructureParser import MolecularStructureDataParser, ALLOWED_STRUCTURE_FILE_FORMATS
from ccpn.AnalysisDynamics.lib.modelAnalysis.src.diffusionTensors.MolecularShapeAnalyser import MolecularShapeAnalyser
from ccpn.AnalysisDynamics.lib.modelAnalysis.src.diffusionTensors.MolecularVectorsAnalyser import MolecularVectorAnalyser
