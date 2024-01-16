# #=========================================================================================
# # Licence, Reference and Credits
# #=========================================================================================
# __copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2019"
# __credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
# __licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
# __reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
#                  "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
#                  "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
# #=========================================================================================
# # Last code modification
# #=========================================================================================
# __modifiedBy__ = "$modifiedBy: Luca Mureddu $"
# __dateModified__ = "$dateModified: 2017-07-07 16:32:26 +0100 (Fri, July 07, 2017) $"
# __version__ = "$Revision: 3.0.0 $"
# #=========================================================================================
# # Created
# #=========================================================================================
# __author__ = "$Author: Luca Mureddu $"
# __date__ = "$Date: 2017-05-28 10:28:42 +0000 (Sun, May 28, 2017) $"
# #=========================================================================================
# # Start of code
# #=========================================================================================
#
#
# #### GUI IMPORTS
# from ccpn.ui.gui.widgets.PipelineWidgets import GuiPipe
# from ccpn.AnalysisScreen.gui.widgets import HitFinderWidgets as hw
# from ccpn.ui.gui.widgets.Label import Label
# from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox
# from ccpn.util.Logging import getLogger
#
# #### NON GUI IMPORTS
# from ccpn.framework.lib.pipeline.PipeBase import SpectraPipe, PIPE_SCREEN
# from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchPositions import matchReferenceToTarget
# from ccpn.AnalysisScreen.lib.experimentAnalysis.Common import _getReferencesFromSample
# from ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchesObjects import ReferenceMatches1D
# import numpy as np
# import datetime
#
# ########################################################################################################################
# ###   Attributes:
# ###   Used in setting the dictionary keys on _kwargs either in GuiPipe and Pipe
# ########################################################################################################################
#
#
# ## Widget variables and/or _kwargs keys
# ReferenceSpectrumGroup = 'Reference_SpectrumGroup'
# Control_SpectrumGroup = 'Control_SpectrumGroup'
# Target_SpectrumGroup = 'Target_SpectrumGroup'
# RefsFromSU = 'Use_SampleComponents_as_References'
# SGVarNames = [Target_SpectrumGroup]
#
# InitialMatchingTolerance = 'Initial_matching_tolerance(ppm)'
# MatchingStep = 'Increasing_matching_step(ppm)'
# FinalMatchingTolerance = 'Final_matching_tolerance(ppm)'
# ReferencePeakListIndex = 'Reference_PeakList'
# TargetPeakListIndex = 'Target_PeakList'
#
# ## defaults
#
# DefaultReferencePeakListIndex = -1
# DefaultTargetPeakListIndex = -1
# DefaultInitialTolerance = 0.01
# DefaultMatchingStep = 0.01
# DefaultFinalTolerance = 1
# DefaultMatchTargetOnlyOnce=False
# DefaultMatchingEngine = 'ClosestChemicalShift'
#
#
#
# ## PipeName
# PipeName = 'Hit Finder'
#
#
# ########################################################################################################################
# ##########################################      ALGORITHM       ########################################################
# ########################################################################################################################
#
# ## See AnalysisScreen Lib
# def populateReferenceMatchesDF(project, referenceMatches1D, peakMatchesDFs):
#     for peakMatchesDf in peakMatchesDFs:
#         reference = project.getByPid(peakMatchesDf.parameterDataKey)
#         if reference:
#             referenceMatches1DRow = referenceMatches1D.getRowByIndex(reference.pid)
#             referenceMerits = peakMatchesDf[SingleScore].values
#             merits = np.array([x for x in referenceMerits if x is not None])
#             referenceMeritScore = merits.sum() or 0
#             referenceMatches1DRow[ReferenceTotalScore] = referenceMeritScore
#             referenceMatches1DRow[ReferenceTotalPeaksCount] = len(peakMatchesDf)
#
#     # set a total normalised score based on each reference score
#     # _norm(referenceMatches1D[ReferenceTotalScore]) * 100
#     # set a score per spectrumHit based on the total of each reference for the sample
#     referenceMatches1D[SpectrumHitMerit] = referenceMatches1D[ReferenceTotalScore].groupby(
#         referenceMatches1D[SampleName]).transform('sum')
#
# ########################################################################################################################
# ##########################################     GUI PIPE    #############################################################
# ########################################################################################################################
#
#
# class HitFinderGuiPipe(GuiPipe):
#     pipeName = PipeName
#
#
#     def __init__(self, name=pipeName, parent=None, project=None, **kwds):
#         super(HitFinderGuiPipe, self)
#         GuiPipe.__init__(self, parent=parent, name=name, project=project, **kwds)
#         self._parent = parent
#
#         row = 0
#         hw._addSGpulldowns(self, row, SGVarNames)
#         row += len(SGVarNames)
#
#         '''
#         limitRange=0.01, maxLimitRange=1,
#         matchTargetOnlyOnce=False,
#         matchingEngine='ClosestChemicalShift',
#         refPeakListIndex=-1,
#         targetPeakListIndex=-1
#         '''
#
#         # add experiment type
#         row += 1
#         minimumToleranceLabel = Label(self.pipeFrame, InitialMatchingTolerance, grid=(row, 0))
#         setattr(self, InitialMatchingTolerance, DoubleSpinbox(self.pipeFrame, value=DefaultInitialTolerance,
#                                                      step=DefaultMatchingStep, min=DefaultInitialTolerance, decimals=3,
#                                                      grid=(row, 1)))
#         row += 1
#         stepLabel = Label(self.pipeFrame, MatchingStep, grid=(row, 0))
#         setattr(self, MatchingStep, DoubleSpinbox(self.pipeFrame, value=DefaultMatchingStep,
#                                                      step=DefaultMatchingStep, min=DefaultMatchingStep, decimals=3,
#                                                      grid=(row, 1)))
#         row += 1
#         finalToleranceLabel = Label(self.pipeFrame, FinalMatchingTolerance, grid=(row, 0))
#         setattr(self, FinalMatchingTolerance, DoubleSpinbox(self.pipeFrame, value=DefaultFinalTolerance,
#                                                      step=DefaultMatchingStep, min=DefaultInitialTolerance, decimals=3,
#                                                      grid=(row, 1)))
#
#         # TODO add peakList index choice and engine method
#
#         self._updateWidgets()
#
#     def _updateWidgets(self):
#         self._setSpectrumGroupPullDowns(SGVarNames, headerText='None', headerEnabled=True, )
#
#
# ########################################################################################################################
# ##########################################       PIPE      #############################################################
# ########################################################################################################################
#
#
# class HitFinder(SpectraPipe):
#     guiPipe = HitFinderGuiPipe
#     pipeName = PipeName
#     pipeCategory = PIPE_SCREEN
#
#     _kwargs = {
#         Target_SpectrumGroup: 'spectrumGroup.pid',
#         InitialMatchingTolerance: DefaultInitialTolerance,
#         MatchingStep: DefaultMatchingStep,
#         FinalMatchingTolerance:DefaultFinalTolerance,
#         TargetPeakListIndex:DefaultTargetPeakListIndex,
#         ReferencePeakListIndex:DefaultReferencePeakListIndex
#         }
#
#
#     def runPipe(self, spectra, **kwargs):
#         '''
#         :param spectra: inputData
#         :return: same spectra after finding hits. The spectra should be the same
#         '''
#         targetSpectrumGroup = self._getSpectrumGroup(self._kwargs[Target_SpectrumGroup])
#         initialLimitRange = float(self._kwargs[InitialMatchingTolerance])
#         matchingStep = float(self._kwargs[MatchingStep])
#         maxLimitRange = float(self._kwargs[FinalMatchingTolerance])
#         # refPeakListIndex = int(self._kwargs[ReferencePeakListIndex])
#         # targPeakListIndex = int(self._kwargs[TargetPeakListIndex])
#         referenceMatches1D = ReferenceMatches1D()
#         allReferences = [ref for targetSpectrum in targetSpectrumGroup.spectra
#                          for ref in _getReferencesFromSample(targetSpectrum.sample)]
#
#         referenceMatches1D._setIndexFromPids(allReferences)
#
#         peakMatchesDFs = []
#         for targetSpectrum in targetSpectrumGroup.spectra:
#             references = _getReferencesFromSample(targetSpectrum.sample)
#
#             if len(references) == 0:
#                 getLogger().warning('No references found for %s. Nothing to match' % str(targetSpectrum.pid))
#
#
#             for reference in references:
#                 # match the peaks
#                 print('Matching reference %s to target %s' % (reference.pid, targetSpectrum.pid))
#                 peakMatches1D = matchReferenceToTarget(reference, targetSpectrum,
#                                             limitRange=initialLimitRange,
#                                             maxLimitRange=maxLimitRange,
#                                             step=matchingStep,
#                                             matchTargetOnlyOnce=False,
#                                             matchingEngine='ClosestChemicalShift',
#                                             refPeakListIndex=DefaultReferencePeakListIndex,
#                                             targetPeakListIndex=DefaultTargetPeakListIndex)
#                 referenceMatches1DRow = referenceMatches1D.getRowByIndex(reference.pid)
#                 referenceMatches1DRow[ReferenceName] = reference.name
#                 referenceMatches1DRow[SpectrumHitPid] = targetSpectrum.pid
#                 referenceMatches1DRow[SpectrumHitName] = targetSpectrum.name
#                 if targetSpectrum.sample is not None:
#                     referenceMatches1DRow[SampleName] = targetSpectrum.sample.name
#
#                 referenceMatches1DRow[ExperimentTypeName] = targetSpectrum.experimentType
#                 peakMatchesDFs.append(peakMatches1D)
#
#         # create dataset
#         date = datetime.datetime.now().strftime("%y-%m-%d-%H-%M")
#         runName = self.pipeline.pipelineName+'_'+date
#         dataSet = self.project.newDataSet(title=runName)
#         ccpnData = dataSet.newData(name='hits', attachedObjectPid=dataSet.pid)
#         ccpnData.setParameter(referenceMatches1D.parameterDataKey, referenceMatches1D)
#         for peakMatchesDf in peakMatchesDFs:
#             ccpnData.setParameter(peakMatchesDf.parameterDataKey, peakMatchesDf)
#
#         populateReferenceMatchesDF(self.project, referenceMatches1D, peakMatchesDFs)
#         return spectra # probably this should return the dataset instead.
#
#
#
#
#
# # HitFinder.register()  # Registers the pipe in the pipeline
