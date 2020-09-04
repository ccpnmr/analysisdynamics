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
from ccpn.AnalysisScreen.gui.widgets import HitFinderWidgets as hw

#### NON GUI IMPORTS
import numpy as np
from ccpn.framework.lib.pipeline.PipeBase import SpectraPipe, PIPE_SCREEN
from ccpn.AnalysisScreen.lib.experimentAnalysis.LineBroadening import findBroadenedPeaks
from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchPositions import matchHitToReference
from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _getReferencesFromSample

# FIXME -> Needs refactoring.

########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################


## Widget variables and/or _kwargs keys
ReferenceSpectrumGroup = 'Reference_SpectrumGroup'

SCasRefs = 'Use_SampleComponents_as_References'
TargetSpectrumGroup = 'Target_SpectrumGroup'
ControlSpectrumGroup = 'Control_SpectrumGroup'
SGVarNames = [ControlSpectrumGroup, TargetSpectrumGroup, ReferenceSpectrumGroup]

MatchPeaksWithin = 'Match_Peaks_Within_(ppm)'
RefPLIndex = 'Reference_PeakList'
TargetPeakListIndex = 'Target_PeakList'
MinLWvariation = 'Minimal_Volume_Variation(Ratio)'

## defaults
DefaultMinimalLW = 0.50
DefaultPeakListIndex = -1
DefaultMinimumDistance = 0.01

## PipeName
PipeName = 'Peak Broadening Hit Finder'


########################################################################################################################
##########################################      ALGORITHM       ########################################################
########################################################################################################################

## See AnalysisScreen Lib

########################################################################################################################
##########################################     GUI PIPE    #############################################################
########################################################################################################################


class PeakBroadeningFinderGuiPipe(GuiPipe):
    pipeName = PipeName

    def __init__(self, name=pipeName, parent=None, project=None, **kwds):
        super(PeakBroadeningFinderGuiPipe, self)
        GuiPipe.__init__(self, parent=parent, name=name, project=project, **kwds)
        self._parent = parent

        row = 0
        hw._addSGpulldowns(self, row, SGVarNames)
        row += len(SGVarNames)
        hw._addCommonHitFinderWidgets(self, row, ReferenceSpectrumGroup, SCasRefs,
                                      MatchPeaksWithin, DefaultMinimumDistance, MinLWvariation, DefaultMinimalLW)
        self._updateWidgets()

    def _updateWidgets(self):
        'CCPN internal. Called from gui Pipeline when the input data has changed'
        self._setSpectrumGroupPullDowns(SGVarNames)


########################################################################################################################
##########################################       PIPE      #############################################################
########################################################################################################################


class PeakBroadeningFinder(SpectraPipe):
    guiPipe = PeakBroadeningFinderGuiPipe
    pipeName = PipeName
    pipeCategory = PIPE_SCREEN

    _kwargs = {
        ReferenceSpectrumGroup: 'spectrumGroup.pid',
        TargetSpectrumGroup: 'spectrumGroup.pid',
        MatchPeaksWithin: DefaultMinimumDistance,
        MinLWvariation: DefaultMinimalLW,
        TargetPeakListIndex: 1,
        SCasRefs: False,
        }

    def runPipe(self, spectra):
        '''
        :param spectra: inputData
        :return: aligned spectra
        '''

        referenceSpectrumGroup = self._getSpectrumGroup(self._kwargs[ReferenceSpectrumGroup])
        controlSpectrumGroup = self._getSpectrumGroup(self._kwargs[ControlSpectrumGroup])
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[TargetSpectrumGroup])
        minimumDistance = float(self._kwargs[MatchPeaksWithin])
        minLWvariation = float(self._kwargs[MinLWvariation])
        sampleComponents_as_References = self._kwargs[SCasRefs]
        references = []

        # TODO refactor

        return spectra

# PeakBroadeningFinder.register() # Registers the pipe in the pipeline
