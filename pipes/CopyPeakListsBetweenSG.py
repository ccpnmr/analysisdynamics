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
__dateModified__ = "$dateModified: 2023-12-13 17:04:09 +0000 (Wed, December 13, 2023) $"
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
from ccpn.util.Common import percentage
from ccpn.framework.lib.pipeline.PipeBase import SpectraPipe, PIPE_SCREEN
from ccpn.core.lib.peakUtils import recalculatePeaksHeightAtPosition
from ccpn.core.lib.PeakPickers.PeakSnapping1D import snap1DPeaks, _getClosestHeight, _find1DCoordsForPeaks
from ccpn.util.Logging import getLogger
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.HitAnalysisLib as hLib
from collections import defaultdict


########################################################################################################################
###   Attributes:
###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
########################################################################################################################

PipeName = 'Copy PeakLists'
ORIGINSPECTRUMGROUP = 'Origin_SpectrumGroup'
DestinationSpectrumGroups = 'Destination_SpectrumGroups'
ReferenceSpectrumGroup = 'Reference_SpectrumGroup'
ControlSpectrumGroup = 'Control_SpectrumGroup'
DisplacerSpectrumGroup = 'Displacer_SpectrumGroup'
TargetSpectrumGroup = 'Target_SpectrumGroup'
SGVarNames = [ReferenceSpectrumGroup, ControlSpectrumGroup, TargetSpectrumGroup, DisplacerSpectrumGroup]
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
defaultPeakListIndice = -1
DefaultSnap = True
DefaultRefit = True
DefaultTolerance = 0.300  #ppm
DefaultMaximumTolerance = 1 #ppm
DefaultStepTolerance = 0.1 #ppm
DefaultToleranceFoM = 0.5 #ppm
DefaultOptimiseReferencing = True
DefaultSnapToNegative = False
DefaultRereferenceSpectra = False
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
        # row += 1
        # self.tolleranceLabel = Label(self.pipeFrame, text=InitialTolerance, grid=(row, 0))
        # setattr(self, InitialTolerance, ScientificDoubleSpinBox(self.pipeFrame, value=DefaultTolerance, min=0.001,
        #                                         step=0.01, decimals=3, grid=(row, 1)))

        row += 1
        self.tolleranceFoMLabel = Label(self.pipeFrame, text=ToleranceFoM, grid=(row, 0))
        setattr(self, ToleranceFoM, ScientificDoubleSpinBox(self.pipeFrame, value=DefaultToleranceFoM, min=0,
                                                            step=0.1, decimals=3, grid=(row, 1)))

        # row += 1
        # self.snapToNeg = Label(self.pipeFrame, SnapNegPeak, grid=(row, 0))
        # setattr(self, SnapNegPeak, CheckBox(self.pipeFrame, checked=DefaultSnapToNegative,
        #                                             callback=None, grid=(row, 1)))
        row += 1
        self.rereferenceSpectra = Label(self.pipeFrame, RereferenceSpectra, grid=(row, 0))
        setattr(self, RereferenceSpectra, CheckBox(self.pipeFrame, checked=DefaultRereferenceSpectra, checkable=False, # temporarly disabled
                                                    callback=None, grid=(row, 1)))
        self._updateWidgets()

    def _updateWidgets(self):
        self._setSpectrumGroupPullDowns(SGVarNames, headerEnabled=True)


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
        ReferenceSpectrumGroup: 'ReferenceSpectrumGroup.pid',
        ControlSpectrumGroup  : 'ControlSpectrumGroup.pid',  # this will be replaced by the SG pid in the gui
        TargetSpectrumGroup   : 'TargetSpectrumGroup.pid',
        DisplacerSpectrumGroup: 'DisplacerSpectrumGroup.pid',
        UsePeakList         : Last,
        InitialTolerance    : DefaultTolerance,
        ToleranceFoM        : DefaultToleranceFoM,
        PeakProperties      : Snapped,
        SnapNegPeak         : DefaultSnapToNegative,
        RereferenceSpectra  : DefaultRereferenceSpectra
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

    def _getDeltasFromSnapping(self, originPeakList, destinationPeakList, tolerance, toleranceFoM):

        rawDataDict = self.pipeline._rawDataDict
        destinationPeaks = list(destinationPeakList.peaks)
        if len(destinationPeaks) == 0:
            return 0
        snap1DPeaks(destinationPeaks,ppmLimit=tolerance, figOfMeritLimit=toleranceFoM, rawDataDict=rawDataDict,)
        shift = hLib._getReferencingShiftFromMatches(originPeakList, destinationPeakList, thresholdScore=1, rawDataDict=self.pipeline._rawDataDict)
        return shift

    def runPipe(self, spectra, rerun=False):
        '''
        :param spectra: inputData
        :return: spectra
        '''
        self.pipeline._set1DRawDataDict()  # we need to refresh the rawData as we shift the values
        referenceSpectrumGroup = self._getSpectrumGroup(self._kwargs[ReferenceSpectrumGroup])
        controlSpectrumGroup = self._getSpectrumGroup(self._kwargs[ControlSpectrumGroup])
        targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[TargetSpectrumGroup])
        displacerSpectrumGroup = self._getSpectrumGroup(self._kwargs[DisplacerSpectrumGroup])
        groups = [controlSpectrumGroup, targetSpectrumGroup, displacerSpectrumGroup]
        _spectra = []
        destinationSpectrumGroups = []
        for sg in groups:
            if sg is not None:
                destinationSpectrumGroups.append(sg)
                _spectra.extend(sg.spectra)

        self.pipeline._updateTheNoiseSDBase(_spectra,  self.pipeline._rawDataDict)
        createNewPL = True if self._kwargs[UsePeakList] == New else False
        keepAllProperties = self._kwargs[PeakProperties] == Original
        keepPos = self._kwargs[PeakProperties] == AtPosition
        rereferenceSpectra =  self._kwargs[RereferenceSpectra]
        tolerance = DefaultTolerance
        toleranceFoM = self._kwargs[ToleranceFoM]

        if self.project is None:
            return spectra

        if referenceSpectrumGroup is None or len(destinationSpectrumGroups) is None:
            return spectra

        originSpectrumGroupSpectraLen = len(referenceSpectrumGroup.spectra)
        totSpectraCount = np.sum([len(sg.spectra) for sg in destinationSpectrumGroups])

        shifts = {}
        if rereferenceSpectra:
            # get The shifts
            getLogger().info(f'Getting Re-referencing values')

            targetSpectrumGroup = destinationSpectrumGroups[0]
            for i, (referenceSpectrum, targetSpectrum) in enumerate(zip(referenceSpectrumGroup.spectra, targetSpectrumGroup.spectra)):
                originPeakList = referenceSpectrum.peakLists[defaultPeakListIndice]
                _tempDestinationPeakList = targetSpectrum.newPeakList()

                for pk in originPeakList.peaks:
                    # if pk.figureOfMerit >= toleranceFoM:
                        newpk = pk.copyTo(_tempDestinationPeakList)
                shift = self._getDeltasFromSnapping(originPeakList, _tempDestinationPeakList, tolerance, toleranceFoM, )
                _tempDestinationPeakList.delete() # is not needed anymore
                shifts[originPeakList] = shift

        _groups = [referenceSpectrumGroup] + destinationSpectrumGroups
        # apply the shifts
        for k in range(len(_groups) - 1):
            getLogger().info(f'Applying re-referencing values to spectra')

            originSpectrumGroup = _groups[k]
            destinationSpectrumGroup = _groups[k+1]
            for i, originSpectrum in enumerate(originSpectrumGroup.spectra):
                referenceSpectrum = referenceSpectrumGroup.spectra[i]
                referencePeakList = referenceSpectrum.peakLists[defaultPeakListIndice]
                shift = shifts.get(referencePeakList, 0)
                destinationSpectra = destinationSpectrumGroup.spectra
                if originSpectrumGroupSpectraLen != len(destinationSpectra):
                    getLogger().warning(f'Pipeline: {self.pipeName} - Spectra count mismatched between SpectrumGroups. Copy aborted in {destinationSpectrumGroup.pid}')
                    continue
                destinationSpectrum = destinationSpectra[i]
                # apply the shift if any
                destinationSpectrum.referenceValues = [destinationSpectrum.referenceValues[0] - shift]
        # Copy peaks from A to B, B to C, C to D, etc.
        self.pipeline._set1DRawDataDict(force=True)  # we need to refresh the rawData as we shift the values
        rawDataDict = self.pipeline._rawDataDict
        # after re-referencing - do the copy and snap
        _groups = [referenceSpectrumGroup] + destinationSpectrumGroups
        # Copy values from A to B, B to C, C to D, etc.
        getLogger().info(f'Copying peaks started...')
        copiedPeaks = defaultdict(list)
        for k in range(len(_groups) - 1):
            originSpectrumGroup = _groups[k]
            destinationSpectrumGroup = _groups[k + 1]
            for i, originSpectrum in enumerate(originSpectrumGroup.spectra):
                referenceSpectrum = referenceSpectrumGroup.spectra[i]
                referencePeakList = referenceSpectrum.peakLists[defaultPeakListIndice]
                originPeakList = originSpectrum.peakLists[defaultPeakListIndice]

                destinationSpectra = destinationSpectrumGroup.spectra
                destinationSpectrum = destinationSpectra[i]
                getLogger().info(f'Copying Peaks from {originSpectrum.pid} to {destinationSpectrum.pid}. ')
                if createNewPL:
                    destinationPeakList = destinationSpectrum.newPeakList()  # if None a new peakList will be created
                else:
                    destinationPeakList = destinationSpectrum.peakLists[-1]
                    self.project.deleteObjects(*destinationPeakList.peaks)

                for referencePeak, originPeak in zip(referencePeakList.peaks, originPeakList.peaks): #they must be the same length, as we just copied!
                    newDestinationPeak = originPeak.copyTo(destinationPeakList)
                    copiedPeaks[referencePeak].append(newDestinationPeak)

                # finally we snap the peaks to new maxima.
                # Snap

                if keepAllProperties:
                    continue
                elif keepPos:
                    recalculatePeaksHeightAtPosition(destinationPeakList.peaks)
                else:
                    getLogger().info(f'Snapping peaks for {destinationPeakList.pid}...')
                    snap1DPeaks(destinationPeakList.peaks,
                                ppmLimit=tolerance,
                                figOfMeritLimit=toleranceFoM,
                                rawDataDict=rawDataDict, )

        ## we need to go each peakGroup and check if some peaks were snapped and other not
        # check all deltas ref-cont-targ
        # if ctr-targ-disp delta is too far from std. recalculate peak at control height-  give height error 1
        allDeltas  = []
        for originPeak, groupPeaks in copiedPeaks.items():
            positions = [pk.position for pk in groupPeaks]
            positions = np.array(positions)
            positions = positions.flatten()
            deltas = np.diff(positions)
            if len(deltas)>0:
                allDeltas.append(abs(deltas[0]))
        meDelta = np.mean(allDeltas)
        stdDelta = np.std(allDeltas)
        minDelta = meDelta+stdDelta
        maxDelta = meDelta+3*stdDelta
        for originPeak, groupPeaks in copiedPeaks.items():
            positions = [pk.position for pk in groupPeaks]
            positions = np.array(positions)
            positions = positions.flatten()
            deltas = np.diff(positions)
            if len(deltas) > 0:
                _delta = abs(deltas[0])
                if _delta >= minDelta:
                    #this is bad
                    controlPeak = None
                    for pk in groupPeaks:
                        if pk.spectrum in controlSpectrumGroup.spectra:
                            controlPeak = pk
                            break
                    if controlPeak:
                        if controlPeak.signalToNoiseRatio <= 2.5 or _delta >= maxDelta: # decided after manual inspections
                            for pk in groupPeaks:
                                spectrum = pk.spectrum
                                if spectrum not in rawDataDict:
                                    x, y = np.array(spectrum.positions), np.array(spectrum.intensities)
                                else:
                                    x, y = rawDataDict.get(spectrum)
                                pk.position = originPeak.position
                                height = float(_getClosestHeight(x, y, pk.position, pk.height))
                                pk.height = height
                                pk.heightError = 1

        return spectra


CopyPeakListsBetweenSGroupsPipe.register()  # Registers the pipe in the pipeline
