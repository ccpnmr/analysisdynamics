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
__dateModified__ = "$dateModified: 2024-01-16 17:48:53 +0000 (Tue, January 16, 2024) $"
__version__ = "$Revision: 3.2.2 $"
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
from ccpn.AnalysisScreen.gui.widgets import HitFinderWidgets as hw
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.LineEdit import LineEdit

#### NON GUI IMPORTS
from ccpn.util.Logging import getLogger
import numpy as np
from ccpn.framework.lib.pipeline.PipeBase import SpectraPipe, PIPE_SCREEN
from ccpn.pipes.lib._new1Dspectrum import _createSTDSpectrum


########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################

## Widget variables and/or _kwargs keys
OffResonanceSpectrumGroup = 'Off_Resonance_SpectrumGroup'
OnResonanceSpectrumGroup = 'On_Resonance_SpectrumGroup'
NewSTDSpectrumPrefixName = 'New_STD_SpectrumPrefix_Name'
NewSTDSpectrumGroupName = 'New_STD_SpectrumGroup_Name'
SGVarNames = [OffResonanceSpectrumGroup, OnResonanceSpectrumGroup]

## defaults
DefaultSTDname = 'STD_'
DefaultSTDPrefixName = 'STD_'

## PipeName
PipeName = 'STD Creator'


########################################################################################################################
##########################################      ALGORITHM       ########################################################
########################################################################################################################


def spectrumDifference(spectrumA, spectrumB):
    '''
    :param spectrumA: first spectrum
    :param spectrumB: second spectrum
    :return: diff. An array  with the abs intensity
            difference between the two spectra
            Spectrum A and B must have the same number of position points.

            This array can be used for create a new spectrum. Like an STD
    '''

    if ((spectrumA.dimensionCount == 1) and (spectrumA.dimensionCount == 1)):
        diff = abs(spectrumA.intensities - spectrumB.intensities)
        return diff
    else:
        getLogger().warning('%s Pipe. Spectrum Difference available only for 1D spectra' %PipeName)
        return np.array([])


def _createSTDs( offResonanceSpectrumGroup, onResonanceSpectrumGroup,
                 prefixName=DefaultSTDPrefixName, savingPath=None):
    spectraSTD = []
    if offResonanceSpectrumGroup and onResonanceSpectrumGroup is not None:
        if len(offResonanceSpectrumGroup.spectra) == len(onResonanceSpectrumGroup.spectra):
            for i, (offResSpectrum, onResSpectrum) in enumerate(zip(offResonanceSpectrumGroup.spectra, onResonanceSpectrumGroup.spectra)):
                std = _createSTDSpectrum(onResSpectrum, offResSpectrum, stdName=str(i),
                                         stdNamePrefix=prefixName, stdPath=savingPath)
                std.sample = onResSpectrum.sample
                spectraSTD.append(std)
    return spectraSTD


########################################################################################################################
##########################################     GUI PIPE    #############################################################
########################################################################################################################


class STDCreatorGuiPipe(GuiPipe):
    pipeName = PipeName

    def __init__(self, name=pipeName, parent=None, project=None, **kwds):
        super(STDCreatorGuiPipe, self)
        GuiPipe.__init__(self, parent=parent, name=name, project=project, **kwds)
        self._parent = parent

        row = 0
        hw._addSGpulldowns(self, row, SGVarNames)
        row += len(SGVarNames)

        self.newSTDSpectrumGroupLabel = Label(self.pipeFrame, NewSTDSpectrumGroupName, grid=(row, 0))
        setattr(self, NewSTDSpectrumGroupName, LineEdit(self.pipeFrame, text=DefaultSTDname, textAlignment='l', hAlign='l', grid=(row, 1)))
        row +=1
        Label(self.pipeFrame, NewSTDSpectrumPrefixName, grid=(row, 0))
        setattr(self, NewSTDSpectrumPrefixName, LineEdit(self.pipeFrame, text=DefaultSTDPrefixName, textAlignment='l', hAlign='l', grid=(row, 1)))
        row +=1

        self._updateWidgets()

    def _updateWidgets(self):
        self._setSpectrumGroupPullDowns(SGVarNames)


########################################################################################################################
##########################################       PIPE      #############################################################
########################################################################################################################


class STDCreator(SpectraPipe):
    guiPipe = STDCreatorGuiPipe
    pipeName = PipeName
    pipeCategory = PIPE_SCREEN

    _kwargs = {
        OffResonanceSpectrumGroup: 'OffResonanceSpectrumGroup.pid',
        OnResonanceSpectrumGroup: 'OnResonanceSpectrumGroup.pid',
        NewSTDSpectrumGroupName: DefaultSTDname,
        NewSTDSpectrumPrefixName:DefaultSTDPrefixName,
        }

    def _createNewSTDspectrumGroup(self, name, stdSpectra):
        newSTDspectrumGroup = None
        if not self.project.getByPid('SG:' + name):
            newSTDspectrumGroup = self.project.newSpectrumGroup(name=name, spectra=stdSpectra)
        else:
            newSTDspectrumGroup = self.project.newSpectrumGroup(name=name + '_new', spectra=stdSpectra)

        if newSTDspectrumGroup is not None:
            return newSTDspectrumGroup

    def runPipe(self, spectra, **kwargs):
        '''
        :param spectra: inputData
        :return: aligned spectra
        '''

        offResonanceSpectrumGroup = self._getSpectrumGroup(self._kwargs[OffResonanceSpectrumGroup])
        onResonanceSpectrumGroup = self._getSpectrumGroup(self._kwargs[OnResonanceSpectrumGroup])
        newSTDSpectrumGroupName = self._kwargs[NewSTDSpectrumGroupName]
        newSTDSpectrumPrefixName = self._kwargs[NewSTDSpectrumPrefixName]

        if None not in [offResonanceSpectrumGroup, onResonanceSpectrumGroup, newSTDSpectrumGroupName]:
            stds = _createSTDs(offResonanceSpectrumGroup,
                               onResonanceSpectrumGroup,
                               prefixName=newSTDSpectrumPrefixName,
                               savingPath=None)
            if len(stds) == len(offResonanceSpectrumGroup.spectra):
                newSTDspectrumGroup = self._createNewSTDspectrumGroup(name=newSTDSpectrumGroupName, stdSpectra=stds)
                if newSTDspectrumGroup is not None:
                    self.spectrumGroups.update([newSTDspectrumGroup])
                    self.project._logger.info("STD SpectrumGroup added on pipeline inputData")
                    self.pipeline.updateInputData = True
                    listsOfSpectra = [onResonanceSpectrumGroup.spectra, offResonanceSpectrumGroup.spectra, newSTDspectrumGroup.spectra]
                    sg_spectra = set([spectrum for listSpectra in listsOfSpectra for spectrum in listSpectra])
                    spectra = set(spectra)
                    spectra.update(sg_spectra)

        return set(spectra)


STDCreator.register()  # Registers the pipe in the pipeline
