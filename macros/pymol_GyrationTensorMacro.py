import pandas as pd
from pymol import cmd, cgo
import numpy as np
from Bio import PDB
from Bio.PDB.vectors import Vector
import warnings
# Suppress all warnings
from Bio.PDB.PDBExceptions import PDBConstructionWarning
warnings.simplefilter('ignore', PDBConstructionWarning)


def drawPrincipalAxes(axes, center_of_mass, axis_lengths=(10, 10, 10)):
    """
    Draws three principal axes from the given axes and center of mass in PyMOL.

    :param axes: 3x3 array or list of principal axes (each row represents an axis)
    :param center_of_mass: The center of mass coordinates (array-like)
    :param axis_lengths: The length of the axes to be drawn in both directions
    """
    colors = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]  # Colors: red, green, blue for the three axes
    axesLabels = [f'{i+1}' for i,k in enumerate(axes) ]
    if len(axes) == 3:
        axesLabels = ['X', 'Y', 'Z']
    if len(axes) == 1:
        axesLabels = ['Principal']

    for i, axis in enumerate(axes):
        principal_axis = Vector(axis).normalized()
        start_point = center_of_mass - principal_axis.get_array() * axis_lengths[i]  # Extend in both directions
        end_point = center_of_mass + principal_axis.get_array() * axis_lengths[i]

        # Create CGO object for each principal axis (cylinder and cones at both ends)
        axisCGO = [
            cgo.CYLINDER, *start_point, *end_point, 0.2, *colors[i], *colors[i],
            cgo.CONE, *end_point, *(end_point + principal_axis.get_array() * 2), 0.4, 0.0, *colors[i], *colors[i],
            cgo.CONE, *start_point, *(start_point - principal_axis.get_array() * 2), 0.4, 0.0, *colors[i], *colors[i]
            ]

        # Load the CGO object into PyMOL with a unique name
        cmd.load_cgo(axisCGO, f'{axesLabels[i]}_Axis')


def createNhArrow(n_coord, h_coord, residue_id, group_name, scale=5, shaft_radius=0.05, cone_radius=0.2, cone_height=1.0):
    """
    Creates and visualizes an arrow representing the NH axis in PyMOL, with a cylinder for the shaft
    and a cone for the arrowhead.

    :param n_coord: N atom coordinate (array-like)
    :param h_coord: H atom coordinate (array-like)
    :param residue_id: Unique identifier for the residue to name the CGO object
    :param group_name: The group name under which to group the CGO objects
    :param scale: Scaling factor for visualization of the NH axis (default: 5)
    :param shaft_radius: The radius of the cylinder for the arrow (default: 0.05)
    :param cone_radius: The radius of the arrowhead cone (default: 0.2)
    :param cone_height: The height of the arrowhead cone (default: 1.0)
    """
    # Calculate the NH axis
    nh_axis = np.array(h_coord - n_coord)
    nh_axis_normalized = nh_axis / np.linalg.norm(nh_axis) * scale  # Scale for visualization

    # Compute the end point for the cone (arrowhead)
    arrow_end = n_coord + nh_axis_normalized
    cone_tip = arrow_end + (nh_axis_normalized / np.linalg.norm(nh_axis_normalized)) * cone_height

    # Create the CGO object: cylinder for the shaft and cone for the arrowhead
    nh_axis_cgo = [
        cgo.CYLINDER, *n_coord, *arrow_end, shaft_radius, 1, 1, 1, 1, 1, 1,  # Cylinder (shaft)
        cgo.CONE, *arrow_end, *cone_tip, cone_radius, 0.0, 1, 0, 0, 1, 0, 0  # Cone (arrowhead)
        ]

    # Load the CGO object into PyMOL
    cgo_name = f'nh_axis_{residue_id}'
    cmd.load_cgo(nh_axis_cgo, cgo_name)

    # Add the CGO object to the specified group
    cmd.group(group_name, cgo_name, 'add')


def runMacro(pdb_file, axes):
    # Load the PDB file in PyMOL
    cmd.reinitialize()
    cmd.load(pdb_file)

    # Initialize a group for NH vectors
    NH_vectors_group = 'NH_Vectors_Group'
    cmd.group(NH_vectors_group, 'none')  # Create the NH group

    # Iterate through all atoms to find N and H atoms
    for atom in cmd.get_model("all").atom:
        if atom.name == 'N':
            n_coord = np.array([atom.coord[0], atom.coord[1], atom.coord[2]])
            residue_id = atom.resi  # Residue index
            chain_id = atom.chain if atom.chain else ''  # Handle empty chain ID

            # Create a selection string for the hydrogen atom
            selection_string = f"name H and resi {residue_id}"
            if chain_id:  # Add chain ID only if it's not empty
                selection_string += f" and chain {chain_id}"

            # Select the corresponding H atom
            cmd.select("H_atom", selection_string)
            h_model = cmd.get_model("H_atom")
            if len(h_model.atom) > 0:
                h_coord = np.array([h_model.atom[0].coord[0], h_model.atom[0].coord[1], h_model.atom[0].coord[2]])
                # Draw the NH axis
                createNhArrow(n_coord, h_coord, residue_id=residue_id, group_name=NH_vectors_group)

    # Calculate the center of mass for the entire structure
    coordinates = np.array([atom.coord for atom in cmd.get_model("all").atom])
    center_of_mass = np.mean(coordinates, axis=0)

    # Draw principal axes
    drawPrincipalAxes(axes, center_of_mass)

    # Select the backbone N and H atoms
    backbone_NH = 'backbone_NH'
    cmd.select(backbone_NH, "backbone and (name N or name H)")
    cmd.show("sticks", backbone_NH)
    cmd.deselect()

def csv2arrayList(filename):
    data = np.loadtxt(filename, delimiter=',')
    if data.ndim == 1:
        return [data]
    else:
        return [data[i, :] for i in range(data.shape[0])]


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description='PyMOL script to load PDB and visualise principal axes')

    # Add arguments
    parser.add_argument('pdb_file', type=str, help='Path to the PDB file')
    parser.add_argument('axes_file', type=str, help='Path to the csv file containing the axes, 1X3  or 3X3 (columnsXrows) no header, no index.')

    # Parse the arguments
    args = parser.parse_args()
    axes = csv2arrayList(args.axes_file)
    # Run the macro with the parsed arguments
    runMacro(args.pdb_file, axes)


# pdb_file = gb1 = '/Users/luca/Projects/AnalysisV3/data/testProjects/CcpnModelAnalysisTutorial/GyrationTensorAnalysis/2juy.pdb'
# axesFile = '/Users/luca/Projects/AnalysisV3/data/testProjects/CcpnModelAnalysisTutorial/GyrationTensorAnalysis/TensorAnalysisi/Axes_2juy_23-09-24_17-30.csv'



# Run: Open Pymol and
# run /Users/luca/Projects/AnalysisV3/src/python/ccpn/AnalysisDynamics/lib/modelAnalysis/macros/pymol_GyrationTensorMacro.py

'''
/Applications/PyMOL.app/Contents/MacOS/MacPyMOL  -r /Users/luca/Projects/AnalysisV3/src/python/ccpn/AnalysisDynamics/macros/pymol_GyrationTensorMacro.py -- /Users/luca/Projects/AnalysisV3/data/testProjects/CcpnModelAnalysisTutorial/GyrationTensorAnalysis/gb1.pdb  /Users/luca/Projects/AnalysisV3/data/testProjects/CcpnModelAnalysisTutorial/GyrationTensorAnalysis/TensorAnalysis/Axes_gb1_23-09-24_19-22.csv

'''