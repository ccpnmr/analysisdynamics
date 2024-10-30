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

import pandas as pd
from Bio.PDB import PDBParser, MMCIFParser
from Bio.PDB.Polypeptide import is_aa, three_to_one
from ccpn.util.Path import aPath
import re
import math
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv


# ~~~~ Model  ~~~~~~
MODEL_ID = 'model_id'

# ~~~~ Chain ~~~~~~
CHAINCODE     = 'chain_code'

# ~~~~ Residue ~~~~~~
SEQUENCECODE   = 'sequence_code'
RESIDUENAME   = 'residue_name'

# ~~~~ ATOM ~~~~~~
ATOMNAME      = 'atom_name'
ATOMCOORD = 'atom_coord'
X, Y, Z = 'x', 'y', 'z'
ATOMOCCUPANCY = "atom_occupancy"
ATOMBFACTOR = "atom_bFactor"
ATOMSERIALNUMBER = "atom_serialNumber"
ATOMELEMENT = "atom_element"
DEFAULTCHAINCODE = 'A'

TOPCOLUMNS = [MODEL_ID, CHAINCODE, SEQUENCECODE, RESIDUENAME]
# Individual attribute constants from the BIO parser
GET_ID = "get_id"
GET_RESNAME = "get_resname"
GET_NAME = "get_name"
GET_COORD = "get_coord"
GET_OCCUPANCY = "get_occupancy"
GET_BFACTOR = "get_bfactor"
GET_SERIAL_NUMBER = "get_serial_number"
ELEMENT = "element"

H = 'H'
N = 'N'
COORDATTRS = ['x','y','z']

# Attribute map for each level

MODEL_ATTR_MAP = {
                                        MODEL_ID: GET_ID,
                                        }

CHAIN_ATTR_MAP = {
                                        CHAINCODE: GET_ID,
                                        }


RESIDUE_ATTR_MAP = {
                                        RESIDUENAME: GET_RESNAME,
                                        SEQUENCECODE: GET_ID
                                        }

ATOM_ATTR_MAP = {
                                        ATOMNAME: GET_NAME,
                                        ATOMCOORD: GET_COORD,
                                        ATOMBFACTOR: GET_BFACTOR,
                                        ATOMELEMENT: ELEMENT,
                                        ATOMOCCUPANCY: GET_OCCUPANCY,
                                        ATOMSERIALNUMBER:GET_SERIAL_NUMBER
                                        }


STRUCTURE_PARSERS_DICT = {
                    ".pdb": PDBParser,
                     '.cif':MMCIFParser
                        }
ALLOWED_STRUCTURE_FILE_FORMATS = list(STRUCTURE_PARSERS_DICT.keys())

class MolecularStructureDataParser:
    """ A class to parse and convert a supported molecular structure file (by Bio.PDB) to a Pandas DataFrame.
     """
    def __init__(self, structurePath, defaultChainCode=DEFAULTCHAINCODE):
        """
        :param structurePath: a valid pdb or cif file
        :param defaultChainCode: If only one chain is available and the code is undetermined (none or empty space) then assign the default chain code.
        """
        self.structurePath = aPath(structurePath)
        self._structureObj = self._parseStructure()
        self._dataFrame = None
        self._parser = None
        self._buildDataFrame()
        self.structureName = self.structurePath.basename
        self._defaultChainCode = defaultChainCode
        self._validateChainCodes()

    @property
    def dataFrame(self) -> pd.DataFrame:
        """Return all tabular structural data contained in the file"""
        return self._dataFrame

    def getDataByModel_ID(self, model_ID) -> pd.DataFrame:
        """Filter data by the ensemble model ID """
        return self.getDataBy(self.dataFrame, MODEL_ID, [model_ID])

    def getDataByChainCode(self, chainCode) -> pd.DataFrame:
        """Return the DataFrame filtered by the specified chain ID if it exists."""
        if self.isChainCodeAvailable(chainCode):
            return self.getDataBy(self.dataFrame, CHAINCODE, [chainCode])
        else:
            raise RuntimeError(f'Chain code "{chainCode}" not found in structural data. Available chains: {self.getChainCodes()}')

    def getDataBy(self, dataFrame,  attr, matchingValues) -> pd.DataFrame:
        """Get the DataFrame by attribute and matching values.
         E.g.: attr = 'AtomName'  matchingValues = ['H', 'N'] """
        if attr not in dataFrame:
            raise RuntimeError(f'Attr {attr} not in Data')
        return dataFrame[dataFrame[attr].isin(matchingValues)]

    def excludeDataBy(self, dataFrame,  attr, matchingValues):
        """Exclude rows from the DataFrame by attribute and matching values.
        E.g.: attr = 'ResName', matchingValues = ['PRO'] will exclude rows where 'ResName' is 'Pro'.
        """
        if attr not in dataFrame:
            raise RuntimeError(f'Attr {attr} not in Data')
        return dataFrame[~dataFrame[attr].isin(matchingValues)]

    def filterDataByAtoms(self, chainCode=None, model_Id=None, excludedResidues=['PRO'], requiredAtoms=['H', 'N']):
        """
        Convenient method to get the filtered DataFrame containing only specified atoms (default: N and H)
        for a given chain and model.
        :param chainCode: e(str, optional): The chain code to filter by. If None, no filtering is applied.
        :param model_Id: (str, optional): The model ID to filter by. If None, no filtering is applied.
        :param excludedResidues: (list of str, optional): Prolines are always excluded from the DataFrame if the required atoms are N and H.
        :param requiredAtoms:  (list of str, optional): List of atom names to filter by. Defaults to ['H', 'N'].
        :return: pd.DataFrame: A filtered DataFrame based on the given arguments.
        """
        df = self.dataFrame.copy()
        if chainCode is not None:
            df = self.getDataBy(df, CHAINCODE, [chainCode])
        if model_Id is not None:
            df = self.getDataBy(df, MODEL_ID, [model_Id])
        if sorted(requiredAtoms)==sorted(['H', 'N']) and 'PRO' not in excludedResidues:
            excludedResidues.append('PRO')
        df = self.excludeDataBy(df, RESIDUENAME, excludedResidues)
        df = self.getDataBy(df, ATOMNAME, requiredAtoms)
        # df = df.groupby(SEQUENCECODE).filter(lambda group: group[ATOMNAME].isin(requiredAtoms).sum() == len(requiredAtoms))
        return df

    def getTotalModelCount(self) -> int:
        """Return the total count of models by adding one to the last model ID."""
        return len(self.getModel_IDs())

    def getMaxModelID(self):
        return max(self.getModel_IDs())

    def getChainCodes(self) -> list:
        """Return a list of unique chain IDs present in the DataFrame."""
        chainColumn = sv.NMRCHAINNAME
        if chainColumn not in self.dataFrame.columns:
            possibleChainCodeColumnNames = [CHAINCODE, 'ChainCode']
            for cn in possibleChainCodeColumnNames:
                if cn in self.dataFrame.columns:
                    chainColumn = cn
        if chainColumn not in self.dataFrame.columns:
            raise RuntimeError('Cannot find any ChainCode in the rates data. Please provide a ChainCode')
        return self.dataFrame[chainColumn].unique().tolist()

    def getModel_IDs(self) -> list:
        """Return a list of unique chain IDs present in the DataFrame."""
        return self.dataFrame[MODEL_ID].unique().tolist()

    def isChainCodeAvailable(self, chainCode) -> bool:
        """Check if the specified chain code exists in the DataFrame."""
        return chainCode in self.dataFrame[CHAINCODE].values

    def getSequenceCodes(self, chainCode) -> list:
        """Return the  sequence code (residue ID) for the specified chain code."""
        chainData = self.getDataByChainCode(chainCode=chainCode)
        return chainData.drop_duplicates(subset=[SEQUENCECODE])[SEQUENCECODE].values.tolist()

    def getSequence1Letter(self, chainCode) -> str:
        """Return the sequence in one-letter codes for the specified chain ID."""
        sequence = ''.join(three_to_one(residue) for residue in self.getSequenceNames(chainCode))
        return sequence

    def getSequenceNames(self, chainCode) -> list:
        """Return the residue names for the specified chain ID."""
        chainData = self.getDataByChainCode(chainCode=chainCode)
        resNames = chainData.drop_duplicates(subset=[SEQUENCECODE])[RESIDUENAME ].values.tolist()
        return resNames

    def _validateChainCodes(self):
        """Ensure the chain codes are valid. If only one chain and the code is not defined, add the default code."""
        codes = self.dataFrame[CHAINCODE].unique().tolist()
        if len(codes)==1:
            code = codes[0]
            if not self._isChainCodeDefined(code):
                self.dataFrame[CHAINCODE] = self._defaultChainCode

    ## ~~~~~~ Convenient Methods ~~~~~~~ ##

    def _hasRequiredAtoms(self, df, atomNames=['H', 'N']) ->bool:
        """ Convenient method to check if the data contains the required atoms"""
        return not self.getDataBy(df, ATOMNAME, atomNames).empty

    @staticmethod
    def _isChainCodeDefined(value):
        """
        Check if the chain code value is defined.
        This function determines if a given value is a valid, defined chain code by verifying
        that it is not None, NaN, or an empty/whitespace-only string. It returns True if the
        value is a defined chain code and False otherwise.
        """
        # Check if the value is None or NaN
        if value is None or (isinstance(value, float) and math.isnan(value)):
            return False
        # Use regex to check if the string is not empty or whitespace-only
        return not bool(re.fullmatch(r'^\s*$', str(value)))

    ## ~~~~~~ Parser Methods ~~~~~~~ ##

    def _parseStructure(self):
        """Parse structure using appropriate parser based on file extension."""
        suffix = self.structurePath.suffix
        parser = STRUCTURE_PARSERS_DICT.get(suffix)
        if parser is not None:
            self._parser = parser(QUIET=True)
        else:
            raise ValueError(f'Unsupported file format. Please use one of the supported file: {ALLOWED_STRUCTURE_FILE_FORMATS}')
        return self._parser.get_structure("structure", self.structurePath)

    def _detectStructureType(self):
        """ A pragmatic approach to determining the molecule type based on the residue names"""
        resNames = self.getSequenceNames(self.getChainCodes()[0])
        molTypes = []
        for name in resNames:
            if is_aa(name, standard=True):
                molTypes.append('protein')
            elif name in ["DA", "DT", "DG", "DC"]:
                molTypes.append('DNA')
            elif name in ["A", "U", "G", "C"]:
                molTypes.append('RNA')
            else:
                molTypes.append('other')
        uniqueItems = set(molTypes)
        molType = uniqueItems.pop() if len(uniqueItems) == 1 else 'complex'
        return molType

    @staticmethod
    def _getAttributes(obj, attributeNamesMap):
        """Get attributes or call methods from an object."""
        attributes = {}
        for columnName, attr in attributeNamesMap.items():
            if hasattr(obj, attr):
                attrValue = getattr(obj, attr)
                attributes[columnName] = attrValue() if callable(attrValue) else attrValue
        return attributes

    def _buildDataFrame(self):
        """Build a DataFrame from the parsed structure."""
        data = []
        # Traverse structure and collect data
        for model in self._structureObj:
            modelData = self._getAttributes(model, MODEL_ATTR_MAP)
             ## chain data
            for chain in model:
                chainData = self._getAttributes(chain, CHAIN_ATTR_MAP)
                ## residue data
                for residue in chain:
                    residueData = self._getAttributes(residue, RESIDUE_ATTR_MAP)
                    resCode = residueData.get(SEQUENCECODE, [None] * 3)[1]
                    residueData.update({SEQUENCECODE: resCode})
                    ## atom data
                    for atom in residue:
                        atomData = self._getAttributes(atom, ATOM_ATTR_MAP)
                        atomData[X], atomData[Y], atomData[Z] = atomData.pop(ATOMCOORD, [None, None, None])
                        ## Combine data from all levels
                        row = {**modelData, **chainData, **residueData, **atomData}
                        data.append(row)
        self._dataFrame = pd.DataFrame(data)
        return self._dataFrame





if __name__ == "__main__":
    # Usage
    molStructuresPath = '/Users/luca/Projects/AnalysisV3/src/python/ccpn/AnalysisDynamics/lib/modelAnalysis/examples/molStructures/'
    mols = [
                '1mfr.pdb',
                '1par_arc_s.pdb',
                '1par_arc.pdb',
                '6hgo_s.pdb',
                '6hgo.pdb',
                '6qf8_ensemble.pdb',
                '8dwj_T4-primosome_alone.pdb',
                '8dwj_T4-primosome.pdb',
                '8dyf_s.pdb',
                '8dyf.pdb',
                '1q10.pdb',
                '1q10.cif',
                '8um7.cif'
                    ]
    for i, molName in enumerate(mols[:1]):
        structurePath = f'{molStructuresPath}{molName}'
        parser = MolecularStructureDataParser(structurePath)
        _df = parser.dataFrame
