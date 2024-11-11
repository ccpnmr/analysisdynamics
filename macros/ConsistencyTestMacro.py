"""
This popup is used for plotting the Consistency test data
"""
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
__dateModified__ = "$dateModified: 2024-06-21 10:00:10 +0100 (Fri, June 21, 2024) $"
__version__ = "$Revision: 3.2.2 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2024-06-21 10:00:10 +0100 (Fri, June 21, 2024) $"
#=========================================================================================
# Start of code
#=========================================================================================



import pandas as pd
import datetime
# import ccpn.core #this is needed it to avoid circular imports
from PyQt5 import QtCore, QtWidgets
from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.util.Path import aPath, fetchDir
from ccpn.ui.gui.widgets.CompoundWidgets import (EntryCompoundWidget, EntryPathCompoundWidget,)
from ccpn.AnalysisDynamics.lib.modelAnalysis import SettingsHandler, InputsHandler
from ccpn.framework.PathsAndUrls import testProjectsPath
# Pre-populate Examples while in alpha testing

EXAMPLES_DIR_PATH = testProjectsPath / 'CcpnModelAnalysisTutorial'
EXAMPLE_OUTPUT_DIR_PATH = EXAMPLES_DIR_PATH / aPath('ConsistencyTestData/')
EXAMPLE_DIR_PATH = EXAMPLES_DIR_PATH / aPath('ConsistencyTestData/')
_RATESPATH = aPath('GB1_rates.xlsx')
_PDBPATH = aPath('gb1.pdb')


class RunConsistencyTestPopup(CcpnDialogMainWidget):
    """

    """
    FIXEDWIDTH = True
    FIXEDHEIGHT = False

    title = 'Run ConsistencyTest (Alpha)'
    def __init__(self, parent=None, title=title,  **kwds):
        super().__init__(parent, setLayout=True, windowTitle=title,
                         # size=(315, 300),
                         minimumSize=None, **kwds)

        self.settingsHandler = SettingsHandler(None)
        self._createWidgets()
        # enable the buttons
        self.setOkButton(callback=self._okCallback, text='Run', enabled=True)
        self.setCloseButton(callback=self.reject, tipText='Close')
        self.setDefaultButton(CcpnDialogMainWidget.CLOSEBUTTON)
        # self._postInit()

    def _postInit(self):
        super()._postInit()
        self._okButton = self.dialogButtons.button(self.OKBUTTON)


    def _createWidgets(self):
        row = 0
        self.runNameWidget = EntryCompoundWidget(self.mainWidget, labelText='Run Name',
                                                 entryText='ConsistencyTest',
                                                 maximumWidths=(200, 200),
                                                 grid=(row, 0), gridSpan=(1, 1))
        row += 1

        fType = 'XLSX (*.xlsx)'
        initialDirectory = EXAMPLES_DIR_PATH # Just a starting point instead of the user home directory
        self.rateInputWidget = EntryPathCompoundWidget(parent=self.mainWidget,
                                                          compoundKwds={
                                                              'directory': str(initialDirectory),
                                                              'fileFilter': fType,
                                                              },
                                            grid=(row, 0), gridSpan=(1, 1),
                                            labelText='Rates Input File Path',
                                            entryText=str(EXAMPLE_DIR_PATH / _RATESPATH),
                                            maximumWidths=(200, 200),
                                            sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                        )
        row += 1
        self.dirOutputWidget = EntryPathCompoundWidget(parent=self.mainWidget,
                                                       labelText='Output Directory Path',
                                                       entryText=str(initialDirectory),
                                                       compoundKwds={
                                                           'directory': str(initialDirectory),
                                                           'fileMode' : 'directory',
                                                           },
                                                       grid=(row, 0), gridSpan=(1, 1),
                                                       maximumWidths=(200, 200),
                                                       sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                                       )

        self.getLayout().setAlignment(QtCore.Qt.AlignTop)

    def _okCallback(self):

        ratesPath = self.rateInputWidget.getText()
        outputDirPath = self.dirOutputWidget.getText()
        runName = self.runNameWidget.getText()
        self._runOutputDirPath = aPath(fetchDir(outputDirPath, runName))
        self._plotData(ratesPath)
        self.accept()

    def _plotData(self, dataPath):
        import numpy as np
        import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
        import matplotlib.pyplot as plt
        from ccpn.util.Path import aPath
        import ccpn.framework.lib.experimentAnalysis.calculationModels.relaxation.spectralDensityLib as sdl
        from ccpn.AnalysisDynamics.lib.modelAnalysis.src.io._inputDataLoader import Rates_Excel_DataLoader
        from ccpn.framework.lib.experimentAnalysis.experimentConstants import N15gyromagneticRatio, HgyromagneticRatio
        from sklearn.decomposition import PCA
        from sklearn.preprocessing import StandardScaler
        import itertools

        plt.close('all')
        runTime = datetime.datetime.now().strftime("%d-%m-%y_%H-%M")
        joDf = pd.DataFrame()
        pcaDf = pd.DataFrame()
        qScoresDf = pd.DataFrame()

        _path = aPath(dataPath)
        filename = _path.stem
        loader = Rates_Excel_DataLoader(dataPath)
        dataDict = loader.loadAndGroupDataByFrequency()
        ## calculate the J0s
        sfs = list(dataDict.keys())
        scalingFactor = 1e6
        arrays = []
        for sf, df in dataDict.items():
            R1 = df[sv.R1].values
            R2 = df[sv.R2].values
            NOE = df[sv.HETNOE].values
            R1_err = df[sv.R1_ERR].values
            R2_err = df[sv.R2_ERR].values
            NOE_err = df[sv.HETNOE_ERR].values
            wN = sdl.calculateOmegaN(sf, scalingFactor)
            csaN = -160 / scalingFactor
            C1 = sdl.calculate_c_factor(wN, csaN)
            D1 = sdl.calculate_d_factor()
            j0 = sdl.calculateJ0(NOE, R1, R2, D1, C1, N15gyromagneticRatio, HgyromagneticRatio)
            arrays.append(j0 * scalingFactor)
            joDf[f'J0_{sf}'] = j0 * scalingFactor
            joDf[f'J0_{sf}'] = j0 * scalingFactor

        resCodes = df[sv.NMRRESIDUECODE]
        resCodes = resCodes.astype(int)
        resCodes = resCodes.values
        arrayCount = len(arrays)
        items = list(range(arrayCount))
        joDf[sv.NMRRESIDUECODE] = resCodes
        joDf = joDf[[joDf.columns[-1]] + joDf.columns[:-1].tolist()] #reorder columns
        joDataFilePath = self._runOutputDirPath / f'j0_{filename}_{runTime}.csv'
        joDf.to_csv(joDataFilePath)

        ## Perform PCA
        data = np.vstack(arrays).T
        scaler = StandardScaler()
        dataStandardised = scaler.fit_transform(data)
        pca = PCA(n_components=arrayCount)
        principal_components = pca.fit_transform(dataStandardised)
        reconstructed_data = pca.inverse_transform(principal_components)

        ## Calculate Q-scores (PCA)
        reconstruction_error = np.linalg.norm(dataStandardised - reconstructed_data, axis=1)
        q_scores = reconstruction_error**2
        q_scores_normalized = (q_scores - np.min(q_scores)) / (np.max(q_scores) - np.min(q_scores))
        qscore_scaler = StandardScaler()
        q_scores_standardized = qscore_scaler.fit_transform(q_scores.reshape(-1, 1))
        q_scores_standardized = q_scores_standardized.flatten()

        # Create a 2x2 subplot grid
        fig, axs = plt.subplots(2, 2, figsize=(12, 10))
        fig.suptitle(f'Data Consistency Analysis\n{filename}', fontsize=16)

        pairs = list(itertools.combinations(items, 2))
        xs = []
        ys = []
        for pair in pairs:
            ix, iy = pair
            x, y = arrays[ix], arrays[iy]
            xSF, ySF = sfs[ix], sfs[iy]
            xs.append(x)
            ys.append(y)
            axs[0, 0].scatter(x, y, label=f'{xSF} MHz vs {ySF} MHz', alpha=0.5, )

            for i, txt in enumerate(resCodes):
                axs[0, 0].annotate(str(txt), (x[i], y[i]))

        maxX = np.max(xs)
        maxY = np.max(ys)

        axs[0, 0].plot([0, maxX * 2], [0, maxY * 2], color='black', linestyle='--', linewidth=0.5)  # diagonal line. Syntax as for x and y in the range [0,1]
        axs[0, 0].set_title('J0 data')
        axs[0, 0].set_xlabel('Field 1')
        axs[0, 0].set_ylabel('Field 2')
        axs[0, 0].legend()

        # ratios
        if False:
            for pair in pairs:
                ix, iy = pair
                x, y = arrays[ix], arrays[iy]
                xSF, ySF = sfs[ix], sfs[iy]
                ratios = y / x
                axs[0, 1].hist(ratios, bins='fd', label=f'{ySF}/{xSF} MHz', alpha=0.5)  #bins = fd is Freedman-Diaconis Rule.
            axs[0, 1].set_title('Ratio distribution (Freedman-Diaconis bins)')
            axs[0, 1].legend()
            axs[0, 1].margins(x=0.35, y=0.35)  # 35% margin on both axes

        # Q-Q

        xs = []
        ys = []
        for pair in pairs:
            ix, iy = pair
            x, y = arrays[ix], arrays[iy]
            xSF, ySF = sfs[ix], sfs[iy]
            xs.append(x)
            ys.append(y)
            # Define the quantiles to compute
            quantile_probs = np.linspace(0, 1, len(y))
            # Compute the quantiles for each dataset
            data1_quantiles = np.percentile(x, quantile_probs * 100)
            data2_quantiles = np.percentile(y, quantile_probs * 100)

            axs[0, 1].scatter(data1_quantiles, data2_quantiles, alpha=0.5)
            axs[0, 1].plot([data1_quantiles.min(), data1_quantiles.max()], [data1_quantiles.min(), data1_quantiles.max()], 'r--')  # Diagonal reference line
            axs[0, 1].set_xlabel(f'Quantiles of {xSF}')
            axs[0, 1].set_ylabel(f'Quantiles of {ySF}')
            axs[0, 1].margins(x=0.35, y=0.35)  # 35% margin on both axes

            axs[0, 1].set_title(f'Q-Q Plot of {xSF} vs {ySF}')
            for i, txt in enumerate(resCodes):
                axs[0, 1].annotate(str(txt), (data1_quantiles[i], data2_quantiles[i]))

        # Modelling
        # PCA Component 1 vs Component 2
        axs[1, 0].scatter(principal_components[:, 0], principal_components[:, 1], c='purple', alpha=0.5)
        axs[1, 0].set_title('PCA')
        axs[1, 0].set_xlabel('Component 1')
        axs[1, 0].set_ylabel('Component 2')
        axs[1, 0].margins(x=0.35, y=0.35)  # 35% margin on both axes
        # labels
        for i, txt in enumerate(resCodes):
            # axs[0, 0].annotate(str(txt), (x[i], y[i]))
            axs[1, 0].text(principal_components[i, 0], principal_components[i, 1], txt, )
        axs[1, 0].axhline(0, color='black', linestyle='--', linewidth=0.5)
        axs[1, 0].axvline(0, color='black', linestyle='--', linewidth=0.5)

        # Export PCA
        pcaDf[sv.NMRRESIDUECODE] = resCodes
        pcaDf[f'PC1'] = principal_components[:, 0]
        pcaDf[f'PC2'] = principal_components[:, 1]
        pcaDataFilePath = self._runOutputDirPath / f'PCA_{filename}_{runTime}.csv'
        pcaDf.to_csv(pcaDataFilePath)

        # Q-score
        percentileValue = 90
        qdata = q_scores_standardized
        percentileData = np.percentile(qdata, percentileValue)
        axs[1, 1].plot(resCodes, qdata, 'o', color='blue')
        axs[1, 1].axhline(y=percentileData, color='red', linestyle='--', linewidth=0.5, label=f'{percentileValue}th percentile')

        axs[1, 1].set_xlabel('Residue Code')
        axs[1, 1].set_ylabel('Q-score (Standardised)')
        axs[1, 1].set_title('Q-scores for PCA')
        axs[1, 1].legend()

        # export  Q-scores

        qScoresDf[sv.NMRRESIDUECODE] = resCodes
        qScoresDf[f'Q-scores'] = qdata
        qScoresDf[f'{percentileValue}th percentile'] = [percentileData]*len(qdata)
        qScoresDataFilePath = self._runOutputDirPath / f'Q-scores_{filename}_{runTime}.csv'
        qScoresDf.to_csv(qScoresDataFilePath)

        plt.tight_layout()
        plotFilePath = self._runOutputDirPath / f'ConsistencyTests_{filename}_{runTime}.pdf'
        plt.savefig(plotFilePath, format='pdf')
        plt.show(block=False)


if __name__ == '__main__':
    from ccpn.ui.gui.widgets.Application import TestApplication
    app = TestApplication()
    popup = RunConsistencyTestPopup()
    popup.show()
    popup.raise_()
    app.start()
