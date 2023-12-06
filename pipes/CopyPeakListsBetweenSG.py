#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2023"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2023-12-06 09:36:47 +0000 (Wed, December 06, 2023) $"
__version__ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2017-05-28 10:28:42 +0000 (Sun, May 28, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================


#### GUI IMPORTS
from ccpn.AnalysisScreen.gui.widgets import HitFinderWidgets as hw
from ccpn.ui.gui.widgets.PipelineWidgets import GuiPipe
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.DoubleSpinbox import ScientificDoubleSpinBox

#### NON GUI IMPORTS
import numpy as np
from ccpn.framework.lib.pipeline.PipeBase import SpectraPipe, PIPE_SCREEN
from ccpn.core.lib.peakUtils import recalculatePeaksHeightAtPosition
from ccpn.core.lib.PeakPickers.PeakSnapping1D import snap1DPeaks, _getSnappingPeakLimits
from ccpn.util.Logging import getLogger
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.HitAnalysisLib as hLib

########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################

PipeName = 'Copy PeakLists'
ReferenceSpectrumGroup = 'Origin_SpectrumGroup'
TargetSpectrumGroup = 'Destination_SpectrumGroup'
SnapNewPeak = 'Snap_Peaks'
SnapNegPeak = 'Snap_To_Negative_Peaks'
RereferenceSpectra = 'Re-reference_Spectra'
RefitPeak = 'Refit_Peaks'
InitialTolerance = 'Initial_snap_distance_(ppm)'
MaxTolerance = 'Max_snap_distance_(ppm)'
ToleranceSteps = 'Snap_distance_increase(ppm)'
ToleranceFoM = 'Skip_Below_Merit'
UpdateFoM = 'Update_Merit'
UsePeakList = 'Destination_PeakList'
PeakProperties = 'Peak_Properties'
Limits = 'Limits'
StaticLimits = 'Static'
DynamicLimits = 'Dynamic'
LimitOptions = [StaticLimits, DynamicLimits]

Original = 'Same_as_Origin'
AtPosition = 'Recalculate_Height_Only'
Snapped = 'Snap_To_Extremum'
HeightOptions = [Snapped, AtPosition, Original]
Last = 'Last'
New = 'New'
PlistOptions = [Last, New]
SGVarNames = [ReferenceSpectrumGroup, TargetSpectrumGroup]
defaultPeakListIndice = -1
DefaultSnap = True
DefaultRefit = True
DefaultTolerance = 0.1  #ppm
DefaultMaximumTolerance = 0.5 #ppm
DefaultStepTolerance = 0.1 #ppm
DefaultToleranceFoM = 0.5 #ppm
DefaultOptimiseReferencing = True
DefaultSnapToNegative = False
DefaultRereferenceSpectra = True
DefaultUpdateFigureOfMerit = False

########################################################################################################################
##########################################      ALGORITHM       ########################################################
########################################################################################################################


########################################################################################################################
##########################################     GUI PIPE    #############################################################
########################################################################################################################


class CopyPeakListsBetweenSGroupsGuiPipe(GuiPipe):
    pipeName = PipeName

    def __init__(self, name=pipeName, parent=None, project=None, **kw):
        super(CopyPeakListsBetweenSGroupsGuiPipe, self)
        GuiPipe.__init__(self, parent=parent, name=name, project=project, **kw)
        self.parent = parent

        row = 0
        hw._addSGpulldowns(self, row, SGVarNames)
        row += len(SGVarNames)

        self.copyToPeaksLabel = Label(self.pipeFrame, UsePeakList, grid=(row, 0))
        setattr(self, UsePeakList, RadioButtons(self.pipeFrame,
                                                    texts=PlistOptions, selectedInd=0,
                                                    direction='h',
                                                    callback=None, grid=(row, 1)))
        row += 1
        self.peakHeightLabel = Label(self.pipeFrame, PeakProperties, grid=(row, 0))
        setattr(self, PeakProperties, RadioButtons(self.pipeFrame,
                                                   texts=HeightOptions, selectedInd=0,
                                                   direction='h',
                                                   callback=None, grid=(row, 1)))

        row += 1
        self.tolleranceLabel = Label(self.pipeFrame, text=InitialTolerance, grid=(row, 0))
        setattr(self, InitialTolerance, ScientificDoubleSpinBox(self.pipeFrame, value=DefaultTolerance, min=0.001,
                                                step=0.01, decimals=3, grid=(row, 1)))

        row += 1
        self.maxTolleranceLabel = Label(self.pipeFrame, text=MaxTolerance, grid=(row, 0))
        setattr(self, MaxTolerance, ScientificDoubleSpinBox(self.pipeFrame, value=DefaultMaximumTolerance, min=0.001,
                                                step=0.1, decimals=3, grid=(row, 1)))

        row += 1
        self.stepTolleranceLabel = Label(self.pipeFrame, text=ToleranceSteps, grid=(row, 0))
        setattr(self, ToleranceSteps, ScientificDoubleSpinBox(self.pipeFrame, value=DefaultStepTolerance, min=0.001,
                                                step=0.1, decimals=3, grid=(row, 1)))

        row += 1
        self.tolleranceFoMLabel = Label(self.pipeFrame, text=ToleranceFoM, grid=(row, 0))
        setattr(self, ToleranceFoM, ScientificDoubleSpinBox(self.pipeFrame, value=DefaultToleranceFoM, min=0,
                                                            step=0.1, decimals=3, grid=(row, 1)))

        row += 1
        self.snapToNeg = Label(self.pipeFrame, SnapNegPeak, grid=(row, 0))
        setattr(self, SnapNegPeak, CheckBox(self.pipeFrame, checked=DefaultSnapToNegative,
                                                    callback=None, grid=(row, 1)))
        row += 1
        self.rereferenceSpectra = Label(self.pipeFrame, RereferenceSpectra, grid=(row, 0))
        setattr(self, RereferenceSpectra, CheckBox(self.pipeFrame, checked=DefaultRereferenceSpectra,
                                                    callback=None, grid=(row, 1)))
        self._updateWidgets()

    def _updateWidgets(self):
        self._setSpectrumGroupPullDowns(SGVarNames)


########################################################################################################################
##########################################       PIPE      #############################################################
########################################################################################################################


class  CopyPeakListsBetweenSGroupsPipe(SpectraPipe):
    """
    Apply  phasing to all the spectra in the pipeline
    """

    guiPipe = CopyPeakListsBetweenSGroupsGuiPipe
    pipeName = PipeName
    pipeCategory = PIPE_SCREEN


    _kwargs = {
        ReferenceSpectrumGroup: 'ReferenceSpectrumGroup.pid', #this will be replaced by the SG pid in the gui
        TargetSpectrumGroup: 'TargetSpectrumGroup.pid',
        UsePeakList: Last,
        InitialTolerance : DefaultTolerance,
        MaxTolerance: DefaultMaximumTolerance,
        ToleranceSteps: DefaultStepTolerance,
        ToleranceFoM : DefaultToleranceFoM,
        PeakProperties : Snapped,
        SnapNegPeak: DefaultSnapToNegative,
        RereferenceSpectra: DefaultRereferenceSpectra
    }

    def _snap_nDPeaks(self, peaks, keepPos=False):
        if keepPos:
            recalculatePeaksHeightAtPosition(peaks)
        else:
            for peak in peaks:
                peak.snapToExtremum(halfBoxSearchWidth=4, halfBoxFitWidth=4,
                    minDropFactor=self.application.preferences.general.peakDropFactor,
                    searchBoxMode=self.application.preferences.general.searchBoxMode,
                    searchBoxDoFit=self.application.preferences.general.searchBoxDoFit,
                    fitMethod=self.application.preferences.general.peakFittingMethod)

    def _snap1Dpeaks(self,  peaks, limits=None, keepPos=False):
        tolerance = self._kwargs[InitialTolerance]
        maxTolerance = self._kwargs[MaxTolerance]
        toleranceStep = self._kwargs[ToleranceSteps]
        toleranceFoM = self._kwargs[ToleranceFoM]
        snapToNeg = self._kwargs[SnapNegPeak]
        rawDataDict = self.pipeline._rawDataDict
        if keepPos:
            recalculatePeaksHeightAtPosition(peaks)
        else:
            snap1DPeaks(peaks,
                               ppmLimit=tolerance,
                               figOfMeritLimit=toleranceFoM,
                               rawDataDict=rawDataDict,
                                limits=limits)


    def runPipe(self, spectra):
        '''
        :param spectra: inputData
        :return: spectra
        '''
        self.pipeline._set1DRawDataDict()  # we need to refresh the rawData as we shift the values
        controlSpectrumGroup = self._getSpectrumGroup(self._kwargs[ReferenceSpectrumGroup])
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[TargetSpectrumGroup])
        createNewPL = True if self._kwargs[UsePeakList] == New else False
        original = self._kwargs[PeakProperties] == Original
        keepPos = self._kwargs[PeakProperties] == AtPosition
        rereferenceSpectra =  self._kwargs[RereferenceSpectra]
        self._reRunAfterReferencing = False
        tolerance = self._kwargs[InitialTolerance]
        maxTolerance = self._kwargs[MaxTolerance]

        if self.project is None:
            return spectra

        if controlSpectrumGroup is None or targetSpectrumGroup is None:
            return spectra
        totControlSpectra = len(controlSpectrumGroup.spectra)
        if totControlSpectra != len(targetSpectrumGroup.spectra):
            getLogger().warning('%s: Spectra count mismatched between SpectrumGroups. Copy aborted ' %PipeName)
            return spectra

        for i, (controlSpectrum, targetSpectrum) in enumerate(zip(controlSpectrumGroup.spectra, targetSpectrumGroup.spectra)):
            getLogger().info(f'Copying Peaks from {controlSpectrum.pid} to {targetSpectrum.pid}. Operation {i+1}/{totControlSpectra}')

            if createNewPL:
                targetPeakList=None # if None a new peakList will be created

            else:
                targetPeakList = targetSpectrum.peakLists[-1]
                self.project.deleteObjects(*targetPeakList.peaks)

            controlPeakList = controlSpectrum.peakLists[defaultPeakListIndice]
            # targetPeakList = controlPeakList.copyTo(targetSpectrum, targetPeakList=targetPeakList)
            otherPeaksPointPosition = np.array([p.pointPositions[0] for p in controlPeakList.peaks])

            newPeaks = []
            limits = {}
            for peak in controlPeakList.peaks:
                limit = _getSnappingPeakLimits(peak, otherPeaksPointPosition, defaultLimitPpm = tolerance, maxLimitPpm = maxTolerance)
                newPeak = peak.copyTo(targetPeakList)
                limits[newPeak] = limit
                newPeaks.append(newPeak)

            if targetSpectrum.dimensionCount == 1:
                if not original:
                    self._snap1Dpeaks(peaks = newPeaks, keepPos=keepPos, limits=limits)
            else:
                if not original:
                    self._snap_nDPeaks(peaks = targetPeakList.peaks,  keepPos=keepPos)

            # re-referenceSpectrum  from matches . then, delete peaks. re-copy and resnap.
            if rereferenceSpectra:

                shift = hLib._getReferencingShiftFromMatches(controlPeakList, targetPeakList, thresholdScore=3,  rawDataDict=self.pipeline._rawDataDict)
                targetSpectrum.referenceShiftValues = [shift]
                targetSpectrum.referenceValues = [targetSpectrum.referenceValues[0] - shift]
                self.project.deleteObjects(*targetPeakList.peaks)
                self._reRunAfterReferencing = True
                self._kwargs[RereferenceSpectra] = False


        self.pipeline._set1DRawDataDict(force=True)  # we need to refresh the rawData as we shift the values
        if self._reRunAfterReferencing:
            self.runPipe(spectra)

        return spectra


CopyPeakListsBetweenSGroupsPipe.register()  # Registers the pipe in the pipeline
