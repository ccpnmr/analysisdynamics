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
import pandas as pd
from Bio.PDB import Vector
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
from ccpn.AnalysisDynamics.lib.modelAnalysis.src.diffusionTensors.MolecularStructureParser import ATOMNAME, SEQUENCECODE, TOPCOLUMNS, COORDATTRS, H, N, CHAINCODE

VECTOR_X = 'Vector_X'
VECTOR_Y = 'Vector_Y'
VECTOR_Z = 'Vector_Z'
VECTORATTR = [VECTOR_X, VECTOR_Y, VECTOR_Z]
THETARAD = 'Theta_rad'
THETADEG = 'Theta_deg'
DIRCOS_X = 'Dir_cos_X'
DIRCOS_Y = 'Dir_cos_Y'
DIRCOS_Z = 'Dir_cos_Z'
DIRCOSATTR = [DIRCOS_X, DIRCOS_Y, DIRCOS_Z]

class MolecularVectorAnalyser:
    """
    A utility class providing methods for angle and directional cosine calculations.
    """

    @staticmethod
    def getNHVectorsData(dataFrame) -> pd.DataFrame:
        # Calculate the NH vector from the N and H coords. Data should be provided already filtered by chain/model/residues as required.
        data = pd.DataFrame([])
        for sequenceCode, seqDF in dataFrame.groupby(SEQUENCECODE):
            for chainCode, chainDF in seqDF.groupby(CHAINCODE):
                if {"H", "N"}.issubset(chainDF[ATOMNAME]): #check if both "H" and "N" are present in chainDF[ATOMNAME]
                    N_coord = chainDF[chainDF[ATOMNAME]==N][COORDATTRS].values[0]
                    H_coord = chainDF[chainDF[ATOMNAME]==H][COORDATTRS].values[0]
                    NH_vector =  Vector(H_coord) - Vector(N_coord)
                    # build-up the data
                    data.loc[f'{sequenceCode}-{chainCode}', TOPCOLUMNS] = chainDF.iloc[0][TOPCOLUMNS]
                    data.loc[f'{sequenceCode}-{chainCode}', VECTORATTR] = NH_vector.get_array()
        data = data.sort_values(by=[CHAINCODE, SEQUENCECODE], ascending=[True, True])
        data.reset_index(drop=True, inplace=True)
        return data

    @staticmethod
    def getNHThetaData(vectorsDf, principalAxis) -> pd.DataFrame:

        df = vectorsDf.copy()
        for ix, row in vectorsDf.iterrows():
            vectorCoord = row[[VECTOR_X, VECTOR_Y, VECTOR_Z]].values
            vector = Vector(vectorCoord)
            angle = MolecularVectorAnalyser._calculateNHAngle(vector, principalAxis)
            df.loc[ix, THETARAD] = angle
            df.loc[ix, THETADEG] = np.degrees(angle)
        return df

    @staticmethod
    def getDirectionCosinesDataV(vectorsDf, tensor) -> pd.DataFrame:
        """
        Vectorized calculation of direction cosines x, y, z for each NH vector relative to the tensor's eigenvectors.
        :param vectorsDf: DataFrame with NH vector coordinates in VECTOR_X, VECTOR_Y, VECTOR_Z columns.
        :param tensor: 3x3 array representing the gyration tensor.
        :return: DataFrame with added columns for direction cosines DIRCOS_X, DIRCOS_Y, DIRCOS_Z.
        """
        vectorsDf = vectorsDf.copy()
        nhVectors = vectorsDf[[VECTOR_X, VECTOR_Y, VECTOR_Z]].values
        directionCosines = MolecularVectorAnalyser._calculateDirectionCosinesNHvectors(nhVectors, tensor)
        vectorsDf[DIRCOSATTR] = directionCosines
        return vectorsDf

    @staticmethod
    def getDirectionCosinesData(vectorsDf, tensor) -> pd.DataFrame:
        """
        Calculate the Direction Cosines x,y,z for each NH vector to the tensor eigenVectors.
        """
        vectorsDfcopy = vectorsDf.copy()
        for ix, row in vectorsDf.iterrows():
            vectorCoord = row[[VECTOR_X, VECTOR_Y, VECTOR_Z]].values
            vector = Vector(vectorCoord)
            nhVector = vector.normalized()
            nhVectorData = nhVector.get_array()
            nhDirectionCosines = MolecularVectorAnalyser._calculateDirectionCosineNHvector(nhVectorData, tensor)
            columns = [DIRCOS_X, DIRCOS_Y, DIRCOS_Z]
            for i, value in enumerate(nhDirectionCosines):
                vectorsDfcopy.loc[ix, columns[i]] = nhDirectionCosines[i]
        return vectorsDfcopy

    @staticmethod
    def _calculateDirectionCosineNHvector(nhVector, tensor):
        """
        :param nhVector: 1d array
        :param tensor: nd array. 3x3 the Gyration Tensor calculated from the pdb coords and its centre of mass.
        :return:
        """
        eigenvalues, eigenvectors = np.linalg.eigh(tensor)
        nhDirectionCosines = eigenvectors.T @ nhVector  # the @ symbol is an operator for matrix multiplication.
        return nhDirectionCosines

    ## ~~~~~ sub-routines ~~~~ ##

    @staticmethod
    def _calculateNHAngle(nhVector, principalAxis):
        """
        Calculate the angle between a vector and a principal axis.
        :param nhVector:
        :param principalAxis:
        :return:  The angle in degrees between the nhVector and the principalAxis.
        """
        nhVector = nhVector.normalized()
        principalAxis = principalAxis.normalized()
        cosTheta = np.dot(nhVector, principalAxis)
        cosTheta = np.clip(cosTheta, -1.0, 1.0)  # Ensure value is in valid range for arccos
        theta = np.arccos(cosTheta)
        return theta

    @staticmethod
    def _calculateDirectionCosinesNHvectors(nhVectors, tensor):
        """
        Vectorised calculation of direction cosines for multiple NH vectors with respect to the tensor eigenvectors.
        :param nhVectors: NumPy array of NH vectors (n, 3).
        :param tensor: 3x3 tensor matrix for eigen decomposition.
        :return: NumPy array of direction cosines (n, 3).
        """
        _, eigenvectors = np.linalg.eigh(tensor)
        # nhVectors = nhVectors / np.linalg.norm(nhVectors, axis=1, keepdims=True) # normalise the vector
        nhDirectionCosines = nhVectors @ eigenvectors  # Matrix multiplication
        return nhDirectionCosines



if __name__ == "__main__":

    from ccpn.AnalysisDynamics.lib.modelAnalysis.src.diffusionTensors.MolecularStructureParser import MolecularStructureDataParser
    from ccpn.AnalysisDynamics.lib.modelAnalysis.src.diffusionTensors.MolecularShapeAnalyser import MolecularShapeAnalyser


    molStructuresPath = '/Users/luca/Projects/AnalysisV3/src/python/ccpn/AnalysisDynamics/lib/modelAnalysis/examples/molStructures/'
    mols = [
        # "1q10.cif",
        "IL17AA.pdb"
        ]

    for i, molName in enumerate(mols):
        print(f'running mol {molName}')
        structurePath = f'{molStructuresPath}{molName}'
        parser = MolecularStructureDataParser(structurePath)
        firstChain = parser.getChainCodes()[0]
        modelIDS = parser.getModel_IDs()
        df = parser.dataFrame
        nhData = parser.filterDataByAtoms(chainCode=None, model_Id=0,)
        shapeAnalysis = MolecularShapeAnalyser(df)
        vectorAnalysis = MolecularVectorAnalyser()
        principalAxis = shapeAnalysis.getPrincipalAxisDiffusion(shapeAnalysis.eigenvalues, shapeAnalysis.eigenvectors)
        eigenData = shapeAnalysis.getEigenData()
        vectorsData = vectorAnalysis.getNHVectorsData(nhData)
        thetaData = vectorAnalysis.getNHThetaData(vectorsData, principalAxis)

        gyrationTensor = shapeAnalysis.gyration_tensor
        cosAnglesDf = vectorAnalysis.getDirectionCosinesData(vectorsData, gyrationTensor)

        op = f'{molStructuresPath}scratch'
        opf = f'{op}/{molName}'
        eigenData.to_csv(f'{opf}_eigenData.csv')
        thetaData.to_csv(f'{opf}_theta.csv')
        cosAnglesDf.to_csv(f'{opf}_cos.csv')

