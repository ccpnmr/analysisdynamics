"""
This module contains the diffusion tensor structure object.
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

import numpy as np
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
from ..io.Logger import getModelAnalysisLogger
from .MolecularStructureParser import MolecularStructureDataParser, SEQUENCECODE
from .MolecularShapeAnalyser import MolecularShapeAnalyser
from .MolecularVectorsAnalyser import MolecularVectorAnalyser, THETARAD, DIRCOSATTR


class StructureHandler(object):
    """
    The object to handle the molecular structure parsing and calculations.
    This is a pointer to the specialised objects.
    """
    def __init__(self, parent):
        self.parent = parent
        self.settingsHandler = self.parent.settingsHandler
        self.inputsHandler = self.parent.inputsHandler
        self.outputsHandler = self.parent.outputsHandler
        self._structureFilePath = self.inputsHandler._validatePath(self.inputsHandler.molecularStructure_path)
        self._chainCode = self.inputsHandler._getUniqueChainCode()
        self._ensembleModel_ID = self.settingsHandler.ensembleModel_ID
        self._molStructureParser = None
        self._shapeAnalyser = None
        self._vectorAnalyser = None

        if self.settingsHandler._isStructureFileRequired():
            self._molStructureParser = MolecularStructureDataParser(self._structureFilePath)

            isValidForAnalysis, errorMsg = self._isStructureDataValidForModelAnalysis()
            if not isValidForAnalysis:
                raise RuntimeError(f'Cannot compute the ModelAnalysis without a valid structure. Aborted with error: {errorMsg}')

            self._structureData = self._molStructureParser.dataFrame  # full data as read from file. No filters applied
            self._dataByModel = self._molStructureParser.getDataByModel_ID(self._ensembleModel_ID) # used to get the overall shape, etc
            self._dataByNHatoms = self._molStructureParser.filterDataByAtoms(chainCode=self._chainCode, model_Id=self._ensembleModel_ID) # used to get the angles and directional cosines
            self._shapeAnalyser = MolecularShapeAnalyser(self._dataByModel)
            self._vectorAnalyser = MolecularVectorAnalyser()


    def isIsotropic(self):
        return self._shapeAnalyser.isStructureIsotropic(self._shapeAnalyser.eigenvalues)

    def isAxiallySymmetric(self):
        return self._shapeAnalyser.isStructureAxiallySymmetric(self._shapeAnalyser.eigenvalues)

    def isFullyAnisotropic(self):
        return self._shapeAnalyser.isStructureFullyAnisotropic(self._shapeAnalyser.eigenvalues)

    def getSpheroidShape(self):
        if self.isAxiallySymmetric():
            return self._shapeAnalyser.determineSpheroidShape(self._shapeAnalyser.eigenvalues)
        else:
            getModelAnalysisLogger().warn('Cannot determine the Spheroid Shape for a non Axially-Symmetric structure')

    def getDiffusionCoefficientsForSpheroid(self):
        if self.isAxiallySymmetric():
            Dperpendicular, Dparallel = self._shapeAnalyser.getDiffusionCoefficientsForSpheroid(self._shapeAnalyser.eigenvalues)
            return Dperpendicular, Dparallel
        else:
            return np.nan, np.nan

    def getShape(self):
        """Get approximately the shape of the molecular structure based on the gyration Tensor eigenvalues."""
        if self.isIsotropic():
            return sv.ISOTROPIC
        if self.isAxiallySymmetric():
            return sv.AXIALLY_SYMMETRIC
        else:
            return sv.ANISOTROPIC

    # ~~~ Angles ~~~

    def getNHVectorsData(self):
        return self._vectorAnalyser.getNHVectorsData(self._dataByNHatoms)

    def getNHThetaData(self):
        principalAxis = self._shapeAnalyser.getPrincipalAxisDiffusion(self._shapeAnalyser.eigenvalues, self._shapeAnalyser.eigenvectors)
        thetaData = self._vectorAnalyser.getNHThetaData(self.getNHVectorsData(), principalAxis)
        return thetaData

    def getDirectionCosinesData(self):
        return self._vectorAnalyser.getDirectionCosinesData(self.getNHVectorsData(), self._shapeAnalyser.gyration_tensor)

    def _getNHThetaBySequenceCodeDict(self):
        """For each residue, get the angle in radians between the NH vector and the principal axis."""
        df = self.getNHThetaData()
        anglesByResidueDict = dict(zip(df[SEQUENCECODE], df[THETARAD]))
        return anglesByResidueDict

    def get_NH_cosineAnglesByResidueDict(self):
        """For each residue, get the angles between the NH vector and the principal axis.
         :return: dict {sequenceCode : array(x,y,z)...}"""
        df = self.getDirectionCosinesData()
        cosinesByResidueDict = dict(zip(df[SEQUENCECODE], df[DIRCOSATTR].values))
        return cosinesByResidueDict

    def _isStructureDataValidForModelAnalysis(self):
        """ Check if the molecular Structure exists and contains all information necessary for computing the modelAnalysis"""

        isValid, errorMsg = True, ''
        data = self._molStructureParser.dataFrame

        if data is None:
            isValid, errorMsg = False, 'No structural data found.'
            return isValid, errorMsg

        if data.empty:
            isValid, errorMsg = False, 'No structural data found.'
            return isValid, errorMsg

        if len(self._molStructureParser.getChainCodes())==0:
            isValid, errorMsg = False, 'Structure has no chains.'
            return isValid, errorMsg

        if len(self._molStructureParser.getSequenceNames(self._chainCode)) == 0:
            isValid, errorMsg = False, 'Structure has no residues.'
            return isValid, errorMsg

        if not self._molStructureParser._hasRequiredAtoms(data, ['H']):
            isValid, errorMsg = False, 'Structure has no H atoms.'
            return isValid, errorMsg

        if not self._molStructureParser._hasRequiredAtoms(data, ['N']):
            isValid, errorMsg = False, 'Structure has no N atoms.'
            return isValid, errorMsg

        return isValid, errorMsg


