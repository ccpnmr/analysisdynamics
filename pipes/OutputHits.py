#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2019"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2017-07-07 16:32:39 +0100 (Fri, July 07, 2017) $"
__version__ = "$Revision: 3.0.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2017-05-28 10:28:42 +0000 (Sun, May 28, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

#### GUI IMPORTS

from ccpn.ui.gui.widgets.PipelineWidgets import GuiPipe
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from PyQt5 import QtGui, QtWidgets
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.FileDialog import LineEditButtonDialog
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons

#### NON GUI IMPORTS
from ccpn.framework.lib.Pipe import SpectraPipe
from ccpn.util.Hdf5 import convertDataToHdf5
import pandas as pd
from collections import OrderedDict
import os
import datetime
from ccpn.AnalysisScreen.pipes.HitsOutput import hitsToDataFrame

########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################

PipeName = 'Output Hits'
SavePath = 'Save_Directory_Path'
SaveOutputMode = 'Save_Output_Mode'
CSV = 'CSV'
TAB = 'Tab'
XLSX = 'XLSX'
Json = 'Json'
Modes = [CSV, TAB, XLSX, Json]
DefaultPath = os.path.expanduser("~")


########################################################################################################################
##########################################      ALGORITHM       ########################################################
########################################################################################################################




########################################################################################################################
##########################################     GUI PIPE    #############################################################
########################################################################################################################


class OutputHitsGuiPipe(GuiPipe):
    preferredPipe = True
    pipeName = PipeName

    def __init__(self, name=pipeName, parent=None, project=None, **kwds):
        super(OutputHitsGuiPipe, self)
        GuiPipe.__init__(self, parent=parent, name=name, project=project, **kwds)
        self._parent = parent

        row = 0

        row += 1
        self.modeLabel = Label(self.pipeFrame, SaveOutputMode, grid=(row, 0))
        setattr(self, SaveOutputMode,
                RadioButtons(self.pipeFrame, texts=Modes, direction='v', vAlign='c', selectedInd=1, grid=(row, 1)))

        row += 1
        self.savePathLabel = Label(self.pipeFrame, SavePath, grid=(row, 0))
        setattr(self, SavePath,
                LineEditButtonDialog(self.pipeFrame,  textDialog='',fileMode=QtWidgets.QFileDialog.Directory, grid=(row, 1)))
        # self._setDefaultDataPath()

    def _setDefaultDataPath(self):
        'writes the default data path in the pipe lineEdit'
        if self.application is not None:
            getattr(self, SavePath).lineEdit.set(self.application.preferences.general.dataPath)


########################################################################################################################
##########################################       PIPE      #############################################################
########################################################################################################################


class OutputHitsPipe(SpectraPipe):
    guiPipe = OutputHitsGuiPipe
    pipeName = PipeName
    _kwargs = {
        SavePath      : DefaultPath,
        SaveOutputMode: ''
        }

    def runPipe(self, spectra):
        '''

        '''
        date = datetime.datetime.now().strftime("%y-%m-%d-%H-%M")
        df = hitsToDataFrame(self.project, self.project.spectrumHits)

        path = self._kwargs[SavePath] + '/'
        newPath = path + self.pipeline.pipelineName+'_'+date
        mode = self._kwargs[SaveOutputMode]
        print(newPath, df)
        sucess = False
        if df is not None:
            if mode == CSV:
                df.to_csv(newPath)
                sucess = True
            if mode == TAB:
                df.to_csv(newPath, sep='\t')
                sucess = True
            if mode == Json:
                df.to_json(newPath + '.json', orient='split')
                sucess = True
            if mode == XLSX:
                df.to_excel(newPath + '.xlsx', sheet_name=self.pipeline.pipelineName, index=False, )


        if sucess:
            self.project._logger.info("Hits Output saved in %s" % path)

        return spectra


OutputHitsPipe.register()
