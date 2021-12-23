
############## ========= PRIVATE  MACRO ========= #########################


#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2021-12-23 17:37:45 +0000 (Thu, December 23, 2021) $"
__version__ = "$Revision: 3.0.4 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2017-05-28 10:28:42 +0000 (Sun, May 17, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================


#  all in
import  glob
import numpy as np
import pandas as pd

def initMacro(project, directoryPath, type='csv'):
  """directoryPath: top directory containing all the csv files.
  Format like /Users/me/Desktop/
  """
  ## parse CSV
  input_paths = glob.glob(directoryPath+"*."+type)
  for path in input_paths:
    fileName = path.split('/')[-1].split('.')[0]
    dataFrame = pd.read_table(path)
    print(path, dataFrame)
    dataFrame.columns = ['x', 'y']
    positions = dataFrame.as_matrix(columns=['x']).ravel()
    intensities = dataFrame.as_matrix(columns=['y']).ravel()

    ## create spectrum
    spectrum = project.newEmptySpectrum(isotopeCodes=['1H'], name = str(fileName))
    spectrum.positions = positions
    spectrum.intensities = intensities
    spectrum.referencePoints = (0.0,)
    spectrum.referenceValues = (spectrum.positions[0],)
    spectrum.pointCounts = (len(spectrum.intensities),)
    spectrum.spectralWidths = ((spectrum.positions[0] + abs(spectrum.positions[-1])),)

  ## create dataset to store the positions and intensities.
  dataSet = project.newStructureData(title='spectra')
  for spectrum in project.spectra:
    data = dataSet.newData(name=spectrum.pid)
    data.attachedObjectPid = spectrum.pid
    data.attachedObject = spectrum
    data.setDataParameter('positions', spectrum.positions)
    data.setDataParameter('intensities', spectrum.intensities)

initMacro(project, '/Users/luca/Desktop/phd/data/Andrea_Beatson/txt/', type='txt')
