"""
This module contains the Structure dataFrame object.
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
__dateModified__ = "$dateModified: 2024-10-28 12:32:11 +0000 (Mon, October 28, 2024) $"
__version__ = "$Revision: 3.2.2 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2024-10-28 12:31:15 +0000 (Mon, October 28, 2024) $"

#=========================================================================================
# Start of code
#=========================================================================================

import numpy as np
from Bio.PDB import Vector
import pandas as pd
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv

class MolecularShapeAnalyser:

    def __init__(self, structureDataFrame):
        """

        :param structureDataFrame: a Pandas dataframe containing the atomic coordinates from a Molecular Structure file. Requires x,y,z columns
        """

        self.structureDataFrame = structureDataFrame
        coord = ['x','y','z']
        self.coords = self.structureDataFrame[coord].values
        self.com = self.getCOM(self.coords)
        self.squared_distances = self.getSquaredDistances(self.coords, self.com)
        self.gyration_tensor = self.calculateGyrationTensor(self.coords, self.com)
        self.eigenvalues = self.getEigenvalues(self.gyration_tensor)
        self.eigenvectors = self.getEigenvectors(self.gyration_tensor)

    def getShape(self):
        """ Get the overalShape for the molecule"""
        eigenvalues = self.eigenvalues
        if self.isStructureIsotropic(eigenvalues):
            return sv.ISOTROPIC
        elif self.isStructureAxiallySymmetric(eigenvalues):
            return sv.AXIALLY_SYMMETRIC
        else:
            return sv.ANISOTROPIC

    def getEigenData(self):
        eigenData = {
            'Eigenvalues'  : self.eigenvalues,
            'Eigenvector_X': self.eigenvectors[:, 0],
            'Eigenvector_Y': self.eigenvectors[:, 1],
            'Eigenvector_Z': self.eigenvectors[:, 2]
            }
        eigenDataDf = pd.DataFrame(eigenData)
        return eigenDataDf

    @staticmethod
    def getCoords(structure):
        coords = np.array([atom.get_coord() for atom in structure.get_atoms()])
        return coords

    @staticmethod
    def getCOM(coords):
        """
        Get the center of mass for coords
        :param coords:
        :return: float. the COM
        """
        return np.mean(coords, axis=0)

    @staticmethod
    def getSquaredDistances(coords, com):
        """
        Calculate the squared distances of the coords from the center of mass
        :param coords:
        :param com:
        :return: float the squared distances
        """
        return np.sum((coords - com)**2, axis=1)

    @staticmethod
    def getGyrationRadius(squaredDistances):
        """
        Calculate the radius of gyration for a structure
        :param squaredDistances:
        :return: float. the Gyration Radius
        """
        gyrationRadius = np.sqrt(np.mean(squaredDistances))
        return gyrationRadius

    @staticmethod
    def calculateGyrationTensor(coords, com):
        """
        Calculate the covariance matrix for the coords.
        The resulting tensor will have units of Å² and can be considered as a covariance matrix of the atomic positions relative to the center of mass.
        It captures the variance in the atomic coordinates across different dimensions.
        :param coords: array, all structure coord
        :param com: float, the center of mass
        :return: array, of shape 3X3.
        """
        tensor = np.mean(np.einsum('ij,ik->ijk', coords - com, coords - com), axis=0)
        return tensor

    @staticmethod
    def getEigenvalues(gyrationRadiusTensor):
        """
        Get the eigenvalues from a gyration Radius Tensor
        :param gyrationRadiusTensor: array, 3X3
        :return: 1D array. eigenvalues
        """
        eigenvalues, eigenvectors = np.linalg.eigh(gyrationRadiusTensor)
        return eigenvalues

    @staticmethod
    def getEigenvectors(gyrationRadiusTensor):
        """
        Get the eigenvectors from a gyration Radius Tensor
        :param gyrationRadiusTensor: array, 3X3
        :return: nD array. eigenvectors, same shape of the tensor, (3X3 for the structure)
        """
        eigenvalues, eigenvectors = np.linalg.eigh(gyrationRadiusTensor)
        return eigenvectors

    @staticmethod
    def isStructureIsotropic(eigenvalues, tolerance=.2):
        """ Check if the structure is approximately spherical.
        For a system to be approximately spherical, the eigenvalues of the RoG tensor should ideally be similar, but not necessarily identical (a perfect spherical structure is unlikely to exist).
        If the ratios are close to 1:1:1, within a tolerance of 20%, the system is approximately spherical, indicating that the mass is distributed relatively evenly in all directions.
        An example of this system is the M FERRITIN. Pdb: 1MFR
        """
        ratios = eigenvalues / eigenvalues.mean()
        isApproxSpherical = np.allclose(ratios,  np.mean(ratios), rtol=tolerance)
        return isApproxSpherical

    @staticmethod
    def isStructureAxiallySymmetric(eigenvalues, tolerance=.2):
        """ Check if the structure is approximately Axially Symmetric.
        For a system to be approximately Axially Symmetric, 2 of the eigenvalues of the RoG tensor should ideally be similar, but not necessarily identical.
        If 2 out of 3 ratios are close within a tolerance of 20%, the system is approximately Axially Symmetric, indicating that the mass is elongated in one direction.
        An example of this system is GB1, or  ARC REPRESSOR-OPERATOR, pdb: 1PAR.
        """
        sortedIx = np.argsort(eigenvalues)
        sortedEigenvalues = eigenvalues[sortedIx]
        isApproxAxiallySymmetric = np.allclose(sortedEigenvalues[:2], sortedEigenvalues[:2].mean(), rtol=tolerance)  # Tolerance of 20% for axially symmetric
        return isApproxAxiallySymmetric

    @staticmethod
    def isStructureFullyAnisotropic(eigenvalues, tolerance=.2):
        """ Check if the structure is Fully Anisotropic system.
        Its mass distribution is not symmetric in any direction.
        """
        isAnisotropic = not MolecularShapeAnalyser.isStructureAxiallySymmetric(eigenvalues, tolerance)
        return isAnisotropic

    @staticmethod
    def getPrincipalAxisDiffusion(eigenvalues, eigenvectors):
        principalAxis = eigenvectors[:, np.argmax(eigenvalues)]
        return Vector(principalAxis)

    @staticmethod
    def getPrincipalAxisDiffusionIsotropic(eigenvalues, eigenvectors):
        """
        Calculate the principal axis for an isotropic model.

        :param eigenvalues: 1D array of eigenvalues.
        :param eigenvectors: 2D array of eigenvectors.
        :return: Principal axis as a Vector.
        """
        averageEigenvector = np.mean(eigenvectors, axis=1)
        principalAxis = averageEigenvector / np.linalg.norm(averageEigenvector)
        return Vector(principalAxis)

    @staticmethod
    def getPrincipalAxisDiffusionAxiallySymmetric(eigenvalues, eigenvectors):
        """
        Calculate the principal axis for an axially symmetric model.

        :param eigenvalues: 1D array of eigenvalues.
        :param eigenvectors: 2D array of eigenvectors.
        :return: Principal axis as a Vector.
        """
        return MolecularShapeAnalyser.getPrincipalAxisDiffusion(eigenvalues, eigenvectors)

    @staticmethod
    def getPrincipalAxesDiffusionAnisotropic(eigenvalues, eigenvectors):
        """
        Calculate the principal axes for an anisotropic model.

        :param eigenvalues: 1D array of eigenvalues.
        :param eigenvectors: 2D array of eigenvectors.
        :return: List of principal axes (Vector objects).
        """
        sortedIndices = np.argsort(eigenvalues)[::-1]  # Sort in descending order
        sortedEigenvectors = eigenvectors[:, sortedIndices]
        principalAxes = [Vector(sortedEigenvectors[:, i]) for i in range(sortedEigenvectors.shape[1])]
        return principalAxes

    @staticmethod
    def calculateRperpendicularRparallelEigenvalues(eigenvalues):
        """
        Calculate the parallel and perpendicular elements from the eigenvalues.
        R_{\parallel} : Describes the molecule’s largest extension along a principal axis (largest eigenvalue).
        R_{\perp} : Describes the spread perpendicular to the largest axis (average of the other two eigenvalues).
        :param eigenvalues: 1D array
        :return: tuple, Rperpendicular, Rparallel
        """
        # Sort eigenvalues in descending order
        eigenvalues_sorted = np.sort(eigenvalues)[::-1]
        # Extract the parallel (largest eigenvalue) and the perpendicular (average of the two smaller eigenvalues)
        Rparallel = eigenvalues_sorted[0] # Largest eigenvalue corresponds to the longest diffusion axis. Parallel
        Rperpendicular = np.mean(eigenvalues_sorted[1:]) # Average of the other two eigenvalues to get the perpendicular
        return Rperpendicular, Rparallel

    @staticmethod
    def getDiffusionCoefficientsForSpheroid(eigenvalues):
        """Calculate diffusion coefficients D_par and D_per from eigenvalues."""
        Rperpendicular, Rparallel = MolecularShapeAnalyser.calculateRperpendicularRparallelEigenvalues(eigenvalues)
        Dperpendicular, Dparallel = 1/Rperpendicular, 1/Rparallel
        return Dperpendicular, Dparallel

    @staticmethod
    def determineSpheroidShape(eigenvalues):
        """
        Determine if the Spheroid is prolate or oblate based on its eigenvalues.
        Determine if the Spheroid is rotated about its major axis, aka prolate, (like a rugby ball or an egg);
        or if it is rotated about its minor axis, aka oblate, (flattened like a plate or a coin)

        :param eigenvalues: 1D array of eigenvalues of the inertia tensor
        :return: 'Prolate' if prolate spheroid, 'Oblate' if oblate spheroid
        """
        # Calculate diffusion coefficients
        Dperpendicular, Dparallel = MolecularShapeAnalyser.calculateRperpendicularRparallelEigenvalues(eigenvalues)
        # Determine the shape based on diffusion coefficients
        if Dparallel > Dperpendicular:
            return 'Prolate'
        elif Dparallel < Dperpendicular:
            return 'Oblate'
        else:
            return 'Undefined (Equal Diffusion Coefficients)'


