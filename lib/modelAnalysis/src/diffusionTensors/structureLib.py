"""
This module contains Structure-related library functions.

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
import math
import pandas as pd
from collections import defaultdict
from ccpn.util.Path import aPath
from Bio.PDB import PDBParser, Polypeptide
from Bio.PDB.vectors import Vector
from Bio.SeqUtils import seq1
import warnings
from Bio.PDB.PDBExceptions import PDBConstructionWarning


MODEL_ID = 'Model_ID'
CHAIN_ID = 'Chain_ID'
RESIDUE_ID = 'Residue_ID'
ATOM_IDS = 'Atom_IDs'
VECTOR_X = 'Vector_X'
VECTOR_Y = 'Vector_Y'
VECTOR_Z = 'Vector_Z'
THETA = 'Theta'
DIRCOS_X = 'Dir_cos_X'
DIRCOS_Y = 'Dir_cos_Y'
DIRCOS_Z = 'Dir_cos_Z'

def getStructure(file):
    """Get the Structure object from a file. Only available for PDB extensions"""
    warnings.simplefilter('ignore', PDBConstructionWarning)
    structure = None
    path = aPath(file)
    if path.is_file() and len(path.suffixes) >= 1 and path.suffixes[-1] == '.pdb':
        parser = PDBParser()
        structure = parser.get_structure("protein", str(path))
    return structure

def getPdbSummary(structure):
    """
    Returns a dictionary containing the summary of the PDB file.
    """
    # Collecting summary information
    structureId = structure.id
    numModels = len(structure)
    numChains = 0
    chainNames = []
    numResidues = 0
    numAtoms = 0

    for model in structure:
        for chain in model:
            numChains += 1
            chainNames.append(chain.id)
            for residue in chain:
                numResidues += 1
                for atom in residue:
                    numAtoms += 1

    return {
        "structureId": structureId,
        "numModels": numModels,
        "numChains": numChains,
        "chainNames": chainNames,
        "numResidues": numResidues,
        "numAtoms": numAtoms
    }


def getChainSequences(structure):
    """
    Extracts the chain sequences from the PDB file and returns a dictionary where
    chain IDs are keys and amino acid sequences are values.
    """
    chainSequences = {}

    for model in structure:
        for chain in model:
            sequence = []
            for residue in chain:
                # Check if the residue is a standard amino acid
                if Polypeptide.is_aa(residue, standard=True):
                    # Convert the 3-letter residue name to 1-letter code
                    sequence.append(Polypeptide.three_to_one(residue.get_resname()))
            chainSequences[chain.id] = ''.join(sequence)

    return chainSequences

def _getCoords(structure):
    coords = np.array([atom.get_coord() for atom in structure.get_atoms()])
    return coords

def _getCOM(coords):
    """
    Get the center of mass for coords
    :param coords:
    :return: float. the COM
    """
    return np.mean(coords, axis=0)

def _getSquaredDistances(coords, com):
    """
    Calculate the squared distances of the coords from the center of mass
    :param coords:
    :param com:
    :return: float the squared distances
    """
    return np.sum((coords - com)**2, axis=1)

def _getGyrationRadius(squaredDistances):
    """
    Calculate the radius of gyration for a structure
    :param squaredDistances:
    :return: float. the Gyration Radius
    """
    gyrationRadius = np.sqrt(np.mean(squaredDistances))
    return gyrationRadius

def _calculateGyrationTensor(coords, com):
    """
    Calculate the covariance matrix for the coords.
    The resulting tensor will have units of Å² and can be considered as a covariance matrix of the atomic positions relative to the center of mass.
    It captures the variance in the atomic coordinates across different dimensions.
    :param coords: array, all structure coord
    :param com: foat,  the center of mass
    :return: array, of shape 3X3.
    """
    tensor = np.mean(np.einsum('ij,ik->ijk', coords - com, coords - com), axis=0)
    return tensor

def _getEigenvalues(gyrationRadiusTensor):
    """
    Get the eigenvalues from a gyration Radius Tensor
    :param gyrationRadiusTensor: array, 3X3
    :return: 1D array. eigenvalues
    """
    eigenvalues, eigenvectors = np.linalg.eigh(gyrationRadiusTensor)
    return eigenvalues

def _getEigenvectors(gyrationRadiusTensor):
    """
    Get the eigenvectors from a gyration Radius Tensor
    :param gyrationRadiusTensor: array, 3X3
    :return: nD array. eigenvectors, same shape of the tensor, (3X3 for the structure)
    """
    eigenvalues, eigenvectors = np.linalg.eigh(gyrationRadiusTensor)
    return eigenvectors

def _isStructureIsotropic(eigenvalues, tolerance=.2):
    """ Check if the structure is approximately spherical.
    For a system to be approximately spherical, the eigenvalues of the RoG tensor should ideally be similar, but not necessarily identical (a perfect spherical structure is unlikely to exist).
    If the ratios are close to 1:1:1, within a tolerance of 20%, the system is approximately spherical, indicating that the mass is distributed relatively evenly in all directions.
    An example of this system is the M FERRITIN. Pdb: 1MFR
    """
    ratios = eigenvalues / eigenvalues.mean()
    isApproxSpherical = np.allclose(ratios,  np.mean(ratios), rtol=tolerance)
    return isApproxSpherical

def _isStructureAxiallySymmetric(eigenvalues, tolerance=.2):
    """ Check if the structure is approximately Axially Symmetric.
    For a system to be approximately Axially Symmetric, 2 of the eigenvalues of the RoG tensor should ideally be similar, but not necessarily identical.
    If 2 out of 3 ratios are close  within a tolerance of 20%, the system is approximately Axially Symmetric, indicating that the mass is elongated in one direction.
    An example of this system is GB1, or  ARC REPRESSOR-OPERATOR, pdb: 1PAR.
    """
    sortedIx = np.argsort(eigenvalues)
    sortedEigenvalues = eigenvalues[sortedIx]
    isApproxAxiallySymmetric = np.allclose(sortedEigenvalues[:2], sortedEigenvalues[:2].mean(), rtol=tolerance)  # Tolerance of 20% for axially symmetric

    return isApproxAxiallySymmetric

def _isStructureFullyAnisotropic(eigenvalues, tolerance=.2):
    """ Check if the structure is FullyAnisotropic system.
    Its mass distribution is not symmetric in any direction.
    """
    isAnisotropic = not _isStructureAxiallySymmetric(eigenvalues, tolerance)
    return isAnisotropic


def _getPrincipalAxisDiffusion(eigenvalues, eigenvectors):
    principalAxis = eigenvectors[:, np.argmax(eigenvalues)]
    return Vector(principalAxis)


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


def getPrincipalAxisDiffusionAxiallySymmetric(eigenvalues, eigenvectors):
    """
    Calculate the principal axis for an axially symmetric model.

    :param eigenvalues: 1D array of eigenvalues.
    :param eigenvectors: 2D array of eigenvectors.
    :return: Principal axis as a Vector.
    """
    return _getPrincipalAxisDiffusion(eigenvalues, eigenvectors)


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


def _calculateRperpendicularRparallelEigenvalues(eigenvalues):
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

def getDiffusionCoefficientsForSpheroid(eigenvalues):
    """    Calculate diffusion coefficients D_par and D_per from eigenvalues.
    """
    Rperpendicular, Rparallel =  _calculateRperpendicularRparallelEigenvalues(eigenvalues)
    Dperpendicular, Dparallel = 1/Rperpendicular, 1/Rparallel
    return Dperpendicular, Dparallel


def _determineSpheroidShape(eigenvalues):
    """
    Determine if the Spheroid is prolate or oblate based on its eigenvalues.

    Determine is If the Spheroid is rotated about its major axis, aka prolate, (like a rugby ball or an egg);
     or if it is rotated about its minor axis, aka oblate, (flattened like a plate or a coin)

    :param eigenvalues: 1D array of eigenvalues of the inertia tensor
    :return: 'Prolate' if prolate spheroid, 'Oblate' if oblate spheroid
    """
    # Calculate diffusion coefficients
    Dperpendicular, Dparallel = _calculateRperpendicularRparallelEigenvalues(eigenvalues)
    # Determine the shape based on diffusion coefficients
    if Dparallel > Dperpendicular:
        return 'Prolate'
    elif Dparallel < Dperpendicular:
        return 'Oblate'
    else:
        return 'Undefined (Equal Diffusion Coefficients)'

def _convertEnsembleSelection(ensembleN):
    """Convert a Human entry selection to list-like numbering"""
    if ensembleN < 0:
        N = -1 # take the last
    elif ensembleN == 0:
        N = 0
    else:
        N = ensembleN - 1
    return N

def _calculate_NH_vectors(structure):
    """Given a structure, calculate the NH vector for each residue in each chain and model (could be an ensemble). """
    NH_vectorsByResidue = defaultdict(list)
    for model in structure:
        for chain in model:
            for residue in chain:
                try:
                    N_atom = residue['N']
                    H_atom = residue['H']
                    N_coord = Vector(N_atom.get_coord())
                    H_coord = Vector(H_atom.get_coord())
                    NH_Vector = H_coord - N_coord
                    residueId = residue.get_id()[1] #get only the residue number
                    NH_vectorsByResidue[residueId].append(NH_Vector)
                except KeyError:
                    # getModelAnalysisLogger(MA_INTERNAL_LOGGER).debug(f'Error in {residue.get_id()} while calculating the NH vector. Could be caused by missing atoms information for the residue.')
                    continue
    return NH_vectorsByResidue


def calculateNHVectorsToDataFrame(structure):
    """
    Given a structure, calculate the NH vector for each residue in each chain and model.
    Output the results into a pandas DataFrame with columns:
    ['Model_ID', 'Chain_ID', 'Residue_ID', 'Atom_IDs', 'Vector_X', 'Vector_Y', 'Vector_Z']
    """
    data = defaultdict(list)  # This will hold rows for the DataFrame

    for model in structure:
        modelId = model.get_id()  # Get the model ID
        for chain in model:
            chainId = chain.get_id()  # Get the chain ID
            residues = list(chain)  # Convert chain to list of residues for easier indexing

            for i, residue in enumerate(residues):
                residueId = residue.get_id()[1]  # Get the residue number
                # Check if the residue is Proline or an unusual residue with no backbone N atom
                if residue.get_resname() == 'PRO' or 'N' not in residue:
                    warnings.warn(f"Residue {residue.get_resname()} {residueId} does not have a backbone NH group.")
                    continue

                try:
                    # Get the N atom and its coordinates
                    N_atom = residue['N']
                    N_coord = Vector(N_atom.get_coord())

                    # First, handle the N-terminus (first residue in the chain)
                    if i == 0:
                        # Look for a potential terminal hydrogen (e.g., H3 or H2)
                        H_atom = None
                        for atom in residue:
                            if atom.get_id().startswith('H') and (Vector(atom.get_coord()) - N_coord).norm() <= 1.2:
                                H_atom = atom
                                break
                        if H_atom is None:
                            warnings.warn(f"No valid H atom found for N-terminus residue {residueId}.")
                            continue

                    # Handle non-terminal residues
                    else:
                        # Check for 'H' atom first
                        if 'H' in residue:
                            H_atom = residue['H']
                        else:
                            # Search for another hydrogen atom within 1.2Å of N
                            H_atom = None
                            for atom in residue:
                                if atom.get_id().startswith('H'):
                                    H_coord = Vector(atom.get_coord())
                                    if (H_coord - N_coord).norm() <= 1.2:
                                        H_atom = atom
                                        break

                            if H_atom is None:
                                warnings.warn(f"No valid H atom found for residue {residueId}.")
                                continue

                    # Calculate the NH vector
                    H_coord = Vector(H_atom.get_coord())
                    NH_vector = H_coord - N_coord

                    # Append values to defaultdict
                    data['Model_ID'].append(modelId)
                    data['Chain_ID'].append(chainId)
                    data['Residue_ID'].append(residueId)
                    data['Atom_IDs'].append(f"{N_atom.get_id()},{H_atom.get_id()}")
                    data['Vector_X'].append(NH_vector[0])
                    data['Vector_Y'].append(NH_vector[1])
                    data['Vector_Z'].append(NH_vector[2])

                except KeyError:
                    warnings.warn(f"Error in residue {residue.get_resname()} {residueId}. Could be missing atoms.")
                    continue

    # Convert defaultdict to DataFrame
    df = pd.DataFrame(data)
    return df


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

def _radiansToDegree(value):
    return np.degrees(value)


def _calculateThetaAnglesFromVectorDf(vectorsDf, principalAxis) -> pd.DataFrame:
    """
    """
    vectorsDfcopy = vectorsDf.copy()
    for ix, row in vectorsDf.iterrows():
        vectorCoord = row[[VECTOR_X, VECTOR_Y, VECTOR_Z]].values
        vector = Vector(vectorCoord)
        angle = _calculateNHAngle(vector, principalAxis)
        vectorsDfcopy.loc[ix, THETA] = angle
    return vectorsDfcopy


def _calculateDirectionCosineNHvector(nhVector, tensor):
    """
    :param nhVector: 1d array
    :param tensor: nd array. 3x3 the Gyration Tensor calculated from the pdb coords and its centre of mass.
    :return:
    """
    eigenvalues, eigenvectors = np.linalg.eigh(tensor)
    nhDirectionCosines = eigenvectors.T @ nhVector  # the @ symbol is an operator for matrix multiplication.
    return nhDirectionCosines

def _calculateDirectionCosinesFromVectorsDf(vectorsDf, tensor) -> pd.DataFrame:
    """
    Calculate the Direction Cosines x,y,z for each NH vector to the tensor eigenVectors.
    """
    vectorsDfcopy = vectorsDf.copy()
    for ix, row in vectorsDf.iterrows():
        vectorCoord = row[[VECTOR_X, VECTOR_Y, VECTOR_Z]].values
        vector = Vector(vectorCoord)
        nhVector = vector.normalized()
        nhVectorData = nhVector.get_array()
        nhDirectionCosines = _calculateDirectionCosineNHvector(nhVectorData, tensor)
        columns = [DIRCOS_X, DIRCOS_Y, DIRCOS_Z]
        for i, value in enumerate(nhDirectionCosines):
            vectorsDfcopy.loc[ix, columns[i]] = nhDirectionCosines[i]
    return vectorsDfcopy


def _calculateDirectionCosinesByVectors(vectorsDict, tensor):
    """
    Used in Fully anisotropic rotational diffusion model.
    Calculate the Direction Cosines x,y,z for each NH vector to the tensor eigenVectors.
    Directional cosines describe the orientation of a vector in relation to a set of coordinate axes.
    They are the cosines of the angles between the vector and each of the coordinate axes (x, y, and z in a 3D space).
    """
    NH_cosCoordsByResidue = {}
    for residue_id, vectors in vectorsDict.items():
        for _vector in vectors:
            nhVector = _vector.normalized()
            vector = nhVector.get_array()
            nhDirectionCosines = _calculateDirectionCosineNHvector(vector, tensor)
            NH_cosCoordsByResidue[residue_id] = nhDirectionCosines
            break
    return NH_cosCoordsByResidue


def _getEnsembleCount(path):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", str(path))
    ensembleCount = len(structure)
    return ensembleCount

def _shapeFromPdb(path):
    import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", str(path))
    coords = _getCoords(structure)
    tensor = _calculateGyrationTensor(coords, _getCOM(coords))
    eigenvalues = _getEigenvalues(tensor)
    if _isStructureIsotropic(eigenvalues):
        return sv.ISOTROPIC
    elif _isStructureAxiallySymmetric(eigenvalues):
        return sv.AXIALLY_SYMMETRIC
    else:
        return sv.ANISOTROPIC


## Quick testing
if __name__ == "__main__":
    gb1 = '/Users/luca/Documents/NMR-Data/Relaxation/Fred_Musket/GB1/FWM_analysis_gb1_relax/gb1.pdb'
    ferritin_Spherical = '/Users/luca/Downloads/1mfr.pdb'
    t4_fullyAnisotropic = '/Users/luca/Downloads/8dwj_T4-primosome_alone.pdb'
    arc_axially = '/Users/luca/Downloads/1par_arc_s.pdb'
    il17f = '/Users/luca/Downloads/6hgo_s.pdb'
    ensemble = '/Users/luca/Downloads/6qf8_ensemble.pdb'
    ensemble_pep = '/Users/luca/Downloads/2juy.pdb'
    ubiquitin = '/Users/luca/Documents/NMR-Data/Relaxation/bmrb/6470-ubiquitin/ubiquitinH.pdb'
    gb1_h = '/Users/luca/Downloads/gb1_o.pdb'
    parser = PDBParser(QUIET=True,)
    structure = parser.get_structure("protein", str(ubiquitin))
   # structure = getStructure(ensemble)
    df = calculateNHVectorsToDataFrame(structure)

    coords = _getCoords(structure)
    com = _getCOM(coords)
    dist2 = _getSquaredDistances(coords,com)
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
    print('=='*10, 'ANGLES: ')
    Dperpendicular, Dparallel = _calculateRperpendicularRparallelEigenvalues(eigenvalues)
    print(f"_|_D_perpendicular:  {Dperpendicular};  // D_parallel : {Dparallel}")
    print(f"RATIO D_parallel/ D_perpendicular : {Dparallel/Dperpendicular}")
    pa = _getPrincipalAxisDiffusion(eigenvalues, eigenvectors)
    vectorsDict = _calculate_NH_vectors(structure)
    thetaDf = _calculateThetaAnglesFromVectorDf(df, pa)
    print('Theta-->',thetaDf['Theta'])


    cosines = _calculateDirectionCosinesByVectors(vectorsDict, tensor)


    # GB1 example
    print('====== GB1 Demo ========')
    Gb1TcIso = 4.40 #ns
    Diso = 1/(6*Gb1TcIso)
    Dperp = 0.75*Diso
    Dpar = 1.25*Diso
    ta = 1/(6*Dpar)
    tb = 1/(Dperp + 5*Dpar)
    tc = 1/(4*Dperp + 2*Dpar)
    print(f'Gb1_Tauc_Iso: {Gb1TcIso} ns')
    print(f'Gb1_Diso: {Diso} 1/ns')
    print(f'Gb1_Dperp: {Dperp} 1/ns')
    print(f'Gb1_Dpar: {Dpar} 1/ns')
    print(f'Gb1_TauA: {round(ta,3)} ns')
    print(f'Gb1_TauB: {round(tb,3)} ns')
    print(f'Gb1_TauC: {round(tc,3)} ns')

