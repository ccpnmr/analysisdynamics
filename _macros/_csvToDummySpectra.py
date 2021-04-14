
############## ========= PRIVATE  MACRO ========= #########################


#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2021-04-14 19:56:56 +0100 (Wed, April 14, 2021) $"
__version__ = "$Revision: 3.0.3 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2017-05-28 10:28:42 +0000 (Sun, May 17, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

'''
opens a csv file containing two columns x,y values
converts to ccpn spectra
save as hdf5 in disk

Give input path and where to save the files

'''


#  all in
import  glob
import pandas as pd
output_path='/Users/luca/PycharmProjects/LucaCodes/screening1/data/real_data/hdf5/'
input_paths = glob.glob("/Users/luca/PycharmProjects/LucaCodes/screening1/data/real_data/*.csv")


for path in input_paths:
  fileName = path.split('/')[-1].split('.')[0]
  dataFrame = pd.read_csv(path)
  dataFrame.columns = ['','x', 'y']
  x = dataFrame.as_matrix(columns=['x']).ravel()
  y = dataFrame.as_matrix(columns=['y']).ravel()
  ds = project.newEmptySpectrum(isotopeCodes=['1H'], name = str(fileName))
  ds.positions = x
  ds.intensities = y
  ds.pointCounts = (len(y),)

from ccpn.util.Hdf5 import convertDataToHdf5

for spectrum in  project.spectra:
  spectrumPath = str(output_path)+str(spectrum.name)+'.hdf5'
  convertDataToHdf5(spectrum, spectrumPath)

ds = project.newEmptySpectrum(isotopeCodes=['1H'], name = str('TEST'))
ds.positions = [0,1,2,3,4,5]
ds.intensities = [0,0,22,0,0,0]
ds.pointCounts = (len(ds.intensities),)
ds.referenceValues = (ds.positions[0],)
ds.pointCounts = (len(ds.intensities),)
ds.aliasingLimits = ((0,5),)
print(ds.aliasingLimits, ds.spectrumLimits)
from ccpn.util.Hdf5 import convertDataToHdf5
convertDataToHdf5(ds, "/Users/luca/Desktop/test.hdf5")

# Using just python
import numpy as np
with open("/Users/luca/Desktop/cpd_WL.csv", "r") as f:
    lines = f.read().split("\n") # "\r\n" if needed
x = []
y = []
for line in lines:
    if line != "": # add other needed checks to skip titles
        cols = line.split(",")
        x.append(float(cols[0]))
        y.append(float(cols[1]))
xArray = np.array(x)
yArray = np.array(y)

ds =  project.newEmptySpectrum(isotopeCodes=['1H'], name = str('TEST'))
ds.positions = np.around(xArray,3)
ds.intensities = yArray
ds.referencePoints = (0.0,)
ds.referenceValues = (ds.positions[0],)
ds.pointCounts = (len(ds.intensities),)
ds.spectralWidths = ((ds.positions[0] + abs(ds.positions[-1])),)
from ccpn.util.Hdf5 import convertDataToHdf5
convertDataToHdf5(ds, outputPath="/Users/luca/Desktop/cpd_WL.hdf5" )
