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
from ccpn.ui.gui.widgets.PipelineWidgets import GuiPipe, _getWidgetByAtt
from ccpn.AnalysisScreen.gui.widgets import HitFinderWidgets as hw
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.DoubleSpinbox import ScientificDoubleSpinBox, DoubleSpinbox

#### NON GUI IMPORTS
from ccpn.framework.lib.Pipe import SpectraPipe
from ccpn.AnalysisScreen.lib.experimentAnalysis.STD import _find_STD_Hits
from ccpn.AnalysisScreen.lib.experimentAnalysis.NewHit import _addNewHit, _getReferencesFromSample
from ccpn.util.Logging import getLogger, _debug3
from ccpn.core.lib.ContextManagers import undoBlockWithoutSideBar
from ccpn.AnalysisScreen.lib.experimentAnalysis.MatchPositions import matchHitToReference
from ccpn.AnalysisScreen.lib.experimentAnalysis.NewHit import _addNewHit, _getReferencesFromSample

########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################


## Widget variables and/or _kwargs keys
ReferenceSpectrumGroup = 'Reference_SpectrumGroup'
Control_SpectrumGroup = 'Control_SpectrumGroup'
Target_SpectrumGroup = 'Target_SpectrumGroup'
SC_as_Refs = 'Use_SampleComponents_as_References'
SGVarNames = [Target_SpectrumGroup]

MatchPeaksWithin = 'Match_Peaks_Within_(ppm)'
RefPLIndex = 'Reference_PeakList'
TargetPeakListIndex = 'Target_PeakList'

## defaults

DefaultMinDist = 0.01
DefaultPeakListIndex = -1

## PipeName
PipeName = 'Hit Finder'


########################################################################################################################
##########################################      ALGORITHM       ########################################################
########################################################################################################################

## See AnalysisScreen Lib

########################################################################################################################
##########################################     GUI PIPE    #############################################################
########################################################################################################################


class HitFinderGuiPipe(GuiPipe):
    preferredPipe = False
    applicationSpecificPipe = True
    pipeName = PipeName

    def __init__(self, name=pipeName, parent=None, project=None, **kwds):
        super(HitFinderGuiPipe, self)
        GuiPipe.__init__(self, parent=parent, name=name, project=project, **kwds)
        self._parent = parent

        row = 0
        hw._addSGpulldowns(self, row, SGVarNames)
        row += len(SGVarNames)

        # add experiment type
        row += 1
        minimumDistanceLabel = Label(self.pipeFrame, MatchPeaksWithin, grid=(row, 0))
        setattr(self, MatchPeaksWithin, DoubleSpinbox(self.pipeFrame, value=DefaultMinDist,
                                                     step=DefaultMinDist, min=DefaultMinDist, decimals=3,
                                                     grid=(row, 1)))

        self._updateWidgets()

    def _updateWidgets(self):
        self._setSpectrumGroupPullDowns(SGVarNames, headerText='None', headerEnabled=True, )


########################################################################################################################
##########################################       PIPE      #############################################################
########################################################################################################################


class HitFinder(SpectraPipe):
    guiPipe = HitFinderGuiPipe
    pipeName = PipeName

    _kwargs = {
        Target_SpectrumGroup: 'spectrumGroup.pid',
        MatchPeaksWithin: DefaultMinDist,
        }

    def runPipe(self, spectra):
        '''
        :param spectra: inputData
        :return: same spectra after finding hits. The spectra should be the same
        '''
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[Target_SpectrumGroup])
        minimumDistance = float(self._kwargs[MatchPeaksWithin])


        for targetSpectrum in targetSpectrumGroup.spectra:
            references = _getReferencesFromSample(targetSpectrum)
            if len(targetSpectrum.peakLists) > 0:
                matchedRef = matchHitToReference(targetSpectrum, references, limitRange=minimumDistance,
                                                 refPeakListIndex=DefaultPeakListIndex)  # 1

                matchedRef = [i for hit in matchedRef for i in hit]
                _addNewHit(targetSpectrum, matchedRef)
            return spectra


HitFinder.register()  # Registers the pipe in the pipeline
