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
__dateModified__ = "$dateModified: 2017-07-07 16:32:26 +0100 (Fri, July 07, 2017) $"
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

#### NON GUI IMPORTS
from ccpn.framework.lib.pipeline.PipeBase import SpectraPipe, PIPE_SCREEN


########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################


## Widget variables and/or _kwargs keys
## defaults


## PipeName
PipeName = 'Output Hits'


########################################################################################################################
##########################################     GUI PIPE    #############################################################
########################################################################################################################


class OutputHitsGuiPipe(GuiPipe):
    pipeName = PipeName
    _alreadyOpened = False
    pipeCategory = PIPE_SCREEN

    def __init__(self, name=pipeName, parent=None, project=None, **kwds):
        super(OutputHitsGuiPipe, self)
        GuiPipe.__init__(self, parent=parent, name=name, project=project, **kwds)
        self._parent = parent
        OutputHitsGuiPipe._alreadyOpened = True

    def _closePipe(self):
        'reset alreadyOpened flag '
        OutputHitsGuiPipe._alreadyOpened = False
        self.closePipe()


########################################################################################################################
##########################################       PIPE      #############################################################
########################################################################################################################


class OutputHitsPipe(SpectraPipe):
    guiPipe = OutputHitsGuiPipe
    pipeName = PipeName

    _kwargs = {

        }

    def runPipe(self, spectra):
        '''
        :param spectra: inputData
        :return: spectra
        '''

        return spectra

# OutputHitsPipe.register() # Registers the pipe in the pipeline
