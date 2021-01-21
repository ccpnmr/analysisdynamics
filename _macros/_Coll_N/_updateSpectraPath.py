'''
Update path for spectra in a specific SG.
'''


import glob

mySpectraPath = '/Users/luca/Desktop/PhD/data/novartis/latest_timeXreferenceMixtures_2020-11-25/REF_CF3_0ms_Nov20/'
spectrumGroupPid = 'SG:ReferenceMix_tX'


for filepath in glob.iglob('%s*.hdf5'%mySpectraPath):
    spName = filepath.split('/')[-1]
    spName = spName.split('.hdf5')[0]
    print(spName + ' found at:' +  filepath)
    sg = project.getByPid(spectrumGroupPid)
    if sg is None:
        print('no spectrumGroup found')
    else:
        for sp in sg.spectra:
            if sp.name == spName:
                sp.filePath = filepath