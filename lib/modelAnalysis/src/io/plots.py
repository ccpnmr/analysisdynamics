"""
Still a Macro level.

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
__dateModified__ = "$dateModified: 2024-04-15 15:38:25 +0100 (Mon, April 15, 2024) $"
__version__ = "$Revision: 3.2.2 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2024-04-04 12:39:28 +0100 (Thu, April 04, 2024) $"

import glob

#=========================================================================================
# Start of code
#=========================================================================================

import numpy as np
import pandas as pd
from ccpn.util.Common import percentage
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib.backends.backend_pdf import PdfPages
from ccpn.util.Path import aPath
from ccpn.framework.lib.experimentAnalysis.fittingModels.relaxation.ExponentialDecayModels import _OnePhaseDecayPlateauMinimiser, _OnePhaseDecayMinimiser, onePhaseDecayPlateau_func
# from .Logger import getLogger, MF_INTERNAL_LOGGER, MF_USR_LOGGER

figureTitleFontSize = 8
barErrorLW = 1
barErrorCapsize=2
barErrorCapthick=0.5
fontTitleSize = 6
fontXSize = 4
fontYSize =  4
labelMajorSize=4
labelMinorSize=3
titleColor = 'blue'
hspace= 1
scatterColor = 'navy'
scatterColorError = 'darkred'
scatterExcludedByNOEColor = 'orange'
scatterSize = 3
scatterErrorLinewidth=0.1
scatterErrorCapSize=0.8
TrimmedLineColour = 'black'
scatterFontSize = 5

colours = {
    'Black':    '#000000',
    "Purple": "#800080",
    "Red": "#FF0000",
    "Brown": "#A52A2A",
    "Green": "#00FF00",
    "Blue": "#0000FF",
    "Yellow": "#FFFF00",
    "Cyan": "#00FFFF",
    "Magenta": "#FF00FF",
    "Orange": "#FFA500",
    "Pink": "#FFC0CB",
}

matplotlibColours = [
    'blue', 'green', 'red', 'cyan', 'magenta', 'yellow', 'black', 'white',
    'orange', 'purple', 'brown', 'pink', 'gray', 'olive', 'navy', 'teal',
    'lime', 'indigo', 'gold', 'crimson'
]

def _addModelLabels(ax, df, modelColum, xColumn, yColumn, colour):
    # add labels for models
    modelNumbers = df[modelColum].values
    ys =  df[yColumn].values
    xs = df[xColumn].values
    for i, txt in enumerate(modelNumbers):
        extraY = percentage(0.5, ys[i])
        yPos = ys[i] + extraY
        extraX = percentage(0.5, xs[i])
        xPos = xs[i] + extraX
        ax.annotate(str(txt), xy=(xs[i], ys[i]), xytext=(xPos, yPos), fontsize=3.5, arrowprops=dict(facecolor=colour,arrowstyle="-",lw=0.3 ))

def getX(df, column):
    x = df[column]
    x = x.astype(int)
    x = x.values
    return x


def plotS2TeRexResults(dfs, outputPath, titlePdf='', windowTitle='', scatterSize = 3, colours=None, modelColumnName='model_id', interactive=False):

    plt.close('all')
    fig = plt.figure(dpi=300)
    titlePdf = ' '.join(titlePdf.split('_'))
    fig.suptitle(titlePdf, fontsize=10)
    fig.canvas.manager.set_window_title(windowTitle)

    axSe = plt.subplot(411)
    axTe = plt.subplot(412)
    axRex = plt.subplot(413)
    axTm = plt.subplot(414)

    for i, df in enumerate(dfs):
        x = getX(df, sv.NMRRESIDUECODE)
        label = getattr(df, 'name', None)
        if colours is None or len(colours)!= len(dfs):
            colours = matplotlibColours
        colour = colours[i]
        if not label:
            label = f'Data_{i+1}'

        ## plot S2
        s2Values = df[sv.S2].values
        s2ErrValues = df[sv.S2_ERR].values
        axSe.errorbar(x, s2Values, yerr=s2ErrValues, ms=scatterSize, fmt='o', label=label, color=colour, )
        _addModelLabels(axSe, df, modelColumnName, sv.NMRRESIDUECODE, sv.S2, colour)

        ########### plot Te
        teValues = df[sv.TE].values
        teValues = [v*1e12 for v in teValues if v not in [None, np.nan]]
        teErrValues = df[sv.TE_ERR].values
        axTe.errorbar(x, teValues, yerr=None, label=label, ms=scatterSize, fmt='o', color=colour)

        ## plot Rex
        rexValues = df[sv.REX].values
        rexErrValues = df[sv.REX_ERR].values
        axRex.errorbar(x, rexValues, yerr=None, ms=scatterSize, fmt='o', label=label, color=colour )

        # plot Tc
        tcValues = df[sv.TC].values
        tcValues = [v*1e9 if v not in [None, np.nan] else v for v in df[sv.TC].values]
        tcErrValues = [v * 1e9 if v not in [None, np.nan] else v for v in df[sv.TC_ERR].values]
        # axTm.errorbar(x, y, ms=scatterSize, fmt='o', label=label, color=color)
        axTm.plot(x, [tcValues]*len(x),label=label, color=colour )

    axSe.set_ylim(ymin=0, ymax=1.2)
    axTe.set_ylim(ymin=0)
    axRex.set_ylim(ymin=0)
    axTm.set_ylim(ymin=0, ymax=10)
    axSe.set_xlim(xmin=18, xmax=70)
    axTe.set_xlim(xmin=18, xmax=70)
    axRex.set_xlim(xmin=18, xmax=70)
    axTm.set_xlim(xmin=18, xmax=70)


    axSe.set_title('$S^2$', fontsize=fontTitleSize, color=titleColor)
    axTe.set_title('T$_{e}$', fontsize=fontTitleSize, color='blue')
    axRex.set_title('$R_{ex}$', fontsize=fontTitleSize, color=titleColor)
    axTm.set_title('T$_{c}$', fontsize=fontTitleSize, color=titleColor)

    axSe.set_ylabel(f'$S^2$', fontsize=fontYSize)
    axTe.set_ylabel('T$_{e}$ (psec)', fontsize=fontYSize)
    axRex.set_ylabel('$R_{ex}$', fontsize=fontYSize)
    axTm.set_ylabel('T$_{c}$ (nsec)', fontsize=fontYSize)

    ml = MultipleLocator(1)
    for ax in [axSe, axTe, axRex, axTm]:
        ax.spines[['right', 'top']].set_visible(False)
        ax.minorticks_on()
        ax.xaxis.set_minor_locator(ml)
        ax.tick_params(axis='both', which='major', labelsize=labelMajorSize)
        ax.tick_params(axis='both', which='minor', labelsize=labelMinorSize)
        ax.yaxis.get_offset_text().set_x(-0.02)
        ax.yaxis.get_offset_text().set_size(5)
        ax.yaxis.set_label_coords(-0.05, 0.5)  # align the labels to vcenter and middle

    axes = axSe, axTe, axRex
    # macrosLib.createFigCrosshairs(axes)
    axSe.get_shared_x_axes().join(axSe, axTe, axRex, axTm)
    axRex.set_xlabel('Residue Number', fontsize=fontXSize, )
    plt.tight_layout()
    plt.subplots_adjust(hspace=hspace)

    axSe.legend(fontsize=5)


    filePath = aPath(outputPath) # / 'results'
    filePath = filePath.assureSuffix('.pdf')
    with PdfPages(filePath) as pdf:
        pdf.savefig()
        # getLogger().info(f'Report saved in {filePath}')

    if interactive:
        plt.show()
    else:
        plt.close(fig)


def plotExpRatesResults(dfs, outputPath, name, ratesLabels, fieldId, titlePdf='', windowTitle='', scatterSize = 3, colors=[], interactive=True):

    plt.close('all')
    fig = plt.figure(dpi=300)

    axes = {}
    for i, ratesLabel in enumerate(ratesLabels):
        c = f'{len(ratesLabels)}1{i+1}'
        ax = plt.subplot(int(c))
        axes[ratesLabel] = ax

    titleDict = {'Experimental':'green'}
    for i, df in enumerate(dfs):
        x = getX(df, sv.NMRRESIDUECODE)
        label = getattr(df, 'name', None)
        color = colors[i]
        titleDict[label]= color
        if not label:
            label = f'Data_{i+1}'
        ## plot S2


        for res, row in df.iterrows():
            x = row[sv.NMRRESIDUECODE]
            ratesValues = np.fromstring(row['rates'][1:-1], sep=' ')
            ratesErrValues = np.fromstring(row[f'rates{sv._ERR}'][1:-1], sep=' ')
            predValues =  np.fromstring(row['predictions'][1:-1], sep=' ')

            size = len(ratesLabels)
            ratesValues = [ratesValues[i:i + size] for i in range(0, len(ratesValues), size)][fieldId]
            ratesErrValues = [ratesErrValues[i:i + size] for i in range(0, len(ratesErrValues), size)][fieldId]
            predValues = [predValues[i:i + size] for i in range(0, len(predValues), size)][fieldId]

            for i, ratesLabel in enumerate(ratesLabels):
                ax = axes[ratesLabel]

                yExp = ratesValues[i]
                yExpErr = ratesErrValues[i]
                yPreErr = predValues[i]

                ax.errorbar(x, yExp, yerr=yExpErr, ms=scatterSize, fmt='o', label=f'{ratesLabel} Experimental', color='green', )
                ax.errorbar(x, yPreErr, yerr=None, ms=scatterSize, fmt='o', label=f'{ratesLabel} {df.name} Calculated', color=color, )

                # ax.set_ylim(ymin=0, ymax=1)
                ax.set_title(ratesLabel, fontsize=fontTitleSize, color=titleColor)
                ax.set_ylabel(ratesLabel, fontsize=fontYSize)



    ml = MultipleLocator(1)
    for ax in axes.values() :
        ax.spines[['right', 'top']].set_visible(False)
        ax.minorticks_on()
        ax.xaxis.set_minor_locator(ml)
        ax.tick_params(axis='both', which='major', labelsize=labelMajorSize)
        ax.tick_params(axis='both', which='minor', labelsize=labelMinorSize)
        ax.yaxis.get_offset_text().set_x(-0.02)
        ax.yaxis.get_offset_text().set_size(5)
        ax.yaxis.set_label_coords(-0.05, 0.5)  # align the labels to vcenter and middle

    plt.tight_layout()
    # fig.suptitle(title, fontsize=5)
    pos = [0.70, 0.80, 0.90, 1]
    for i, (label, colour) in enumerate(titleDict.items()):

        plt.text(0.90, pos[i], label, color=colour, ha='left', va='center', fontsize=5, transform=plt.gca().transAxes)

    plt.subplots_adjust(hspace=hspace)
    filePath = aPath(outputPath) / name
    filePath = filePath.assureSuffix('.pdf')
    with PdfPages(filePath) as pdf:
        pdf.savefig()
        # getLogger().info(f'Report saved in {filePath}')
    if interactive:
        plt.show()
    else:
        plt.close(fig)



def _runATest():
    d = 'results_24-04-24_19-35'
    n = f'1'
    o = f'/Users/luca/Projects/AnalysisV3/src/python/ccpn/framework/lib/experimentAnalysis/calculationModels/relaxation/modelFreeAnalysis/examples/{n}/outputs/{d}/'
    pts = [
           f'/Users/luca/Projects/AnalysisV3/src/python/ccpn/framework/lib/experimentAnalysis/calculationModels/relaxation/modelFreeAnalysis/examples/{n}/outputs/{d}/fitting_result_Model_selection.csv',
           # f'/Users/luca/Projects/AnalysisV3/src/python/ccpn/framework/lib/experimentAnalysis/calculationModels/relaxation/modelAnalysis/examples/{n}/outputs/{d}/fitting_result_TM_vary.csv',
           # f'/Users/luca/Projects/AnalysisV3/src/python/ccpn/framework/lib/experimentAnalysis/calculationModels/relaxation/modelAnalysis/examples/{n}/outputs/{d}/fitting_result_TM_fixed_MC.csv'
        ]
    colors = ['red', 'black', 'pink']
    dfs = []
    for i, pt in enumerate(pts):
        pt = aPath(pt)
        df = pd.read_csv(pt)
        name = pt.basename.split('.csv')[0]
        name = name.strip('fitting_result_')
        df.name =name
        dfs.append(df)
    plotS2TeRexResults(dfs,o, colors=colors )

    # for df in dfs:
    for i, field in enumerate([600,800]):
        name = f'Rates_{field}' # f'{df.name}_{field}'
        plotExpRatesResults(dfs, o, name, [sv.R1, sv.R2, sv.HETNOE], i, titlePdf=name, windowTitle=name, scatterSize = 3, colors=colors , interactive=False)

def extract_integer(filename):
    return int(filename.split('_')[-1].split('.')[0])

def extract_res_from_path(filename):
    try:
        return int(filename.basename)
    except:
        return 0

def _makeIntermediatePlots(topDir, fields=[600.053, 800.19]):
    """
    make a pdf file with
        For each residue make one page with models in each row, field in each column:

    :param topDir:
    :return:
    """
    plt.close('all')

    markers = ['.', '*', '+', 'o', 'x', 'D', ',', 's' ,'d'] # '.' : Point ,  's' : Square, 'p' : Pentagon, '*' : Star, '+' : Plus, 'x' : Cross , 'D' : Diamond,  'd' : Thin Diamond
    topDir = aPath(topDir)
    figures = []
    sorted_Residues = sorted(topDir.listdir(), key=extract_res_from_path, reverse=False)

    for residueDirPath in sorted_Residues:
        # getLogger().info(f'Processing residueDirPath: {residueDirPath}, files:', residueDirPath)
        if not residueDirPath.is_dir():
            continue
        files = glob.glob(f'{residueDirPath}/*.csv')
        sorted_files = sorted(files, key=extract_integer, reverse=True)
        residueDirPath = aPath(residueDirPath)
        resName = residueDirPath.name

        # loop over each file we have per residue and concat dataframes
        # fig, ax s = plt.subplots(nrows=3, ncols=len(fields), sharex='col', sharey='row', figsize=(10, 10))
        fig = plt.figure()
        gs = fig.add_gridspec(3, 2, hspace=0, wspace=0)
        axs = gs.subplots(sharex='col', sharey='row')

        for row_index, modelDataPath in enumerate(sorted_files):
            modelDataPath = aPath(modelDataPath)
            df = pd.read_csv(str(modelDataPath))
            model_id = df['model_id'].values[0]
            colour = list(colours.values())[row_index]

            for col_index, field in enumerate(fields):
                x = df.index.values
                r1col = f'{sv.R1}_{field}'
                r1pcol = f'{sv.R1}_{field}_p'
                r2col = f'{sv.R2}_{field}'
                r2pcol = f'{sv.R2}_{field}_p'
                noeCol = f'{sv.HETNOE}_{field}'
                noepCol = f'{sv.HETNOE}_{field}_p'
                r1_ax = axs[0, col_index]
                r1exp = df[r1col].values[-1]
                r1_ax.plot(x, df[r1pcol].values, color= colour, linestyle=' ', marker=markers[row_index], label=f'Model {model_id}')
                r1_ax.plot(x,  df[r1col].values, color='green',)
                # r1_ax.set_ylim(ymin=r1exp-(r1exp/4), ymax=r1exp+(r1exp/4))
                r1_ax.set_title(f'{field}Mhz')

                r2_ax = axs[1, col_index]
                r2exp = df[r2col].values[-1]
                r2_ax.plot(x, df[r2pcol].values, color= colour, linestyle=' ', marker=markers[row_index], label=f'Model {model_id}')
                r2_ax.plot(x, df[r2col].values, color='green')
                r2_ax.set_ylim(ymin=-1.0, ymax=10.0)

                noe_ax = axs[2, col_index]
                noeExp = df[noeCol].values[-1]
                noe_ax.plot(x, df[noepCol].values, color= colour, linestyle=' ', marker=markers[row_index], label=f'Model {model_id}')
                noe_ax.plot(x, df[noeCol].values, color='green')
                # noe_ax.set_ylabel('HetNOE', fontsize=10)
                noe_ax.set_ylim(ymin=0.5, ymax=1)

        axs[0,0].set_ylabel('R1 sec$^{-1}$', fontsize=10,  va='center', ha='center')
        axs[1,0].set_ylabel('R2 sec$^{-1}$', fontsize=10,  va='center',ha='center')
        axs[2,0].set_ylabel('HetNoe', fontsize=10,  va='center', ha='center')
        axs[0,0].legend(fontsize=8)
        fig.suptitle(f'Residue {resName} - Experimental vs Computed rates')
        fig.subplots_adjust(left=0.15, right=0.95, bottom=0.05, top=0.85, wspace=0.05, hspace=0.05)
        figures.append(fig)
        # plot STATS
        fig, axs = plt.subplots(nrows=3, ncols=1)
        fig.suptitle(f'{resName} Statistics')

        biccs= []
        for row_index, modelDataPath in enumerate(sorted_files):
            colour = list(colours.values())[row_index]
            modelDataPath = aPath(modelDataPath)
            df = pd.read_csv(str(modelDataPath))
            model_id = df['model_id'].values[0]
            x = df.index.values
            lastX2 = df[sv.CHISQR].values[-1]
            x2_ax = axs[0]
            x2_ax.plot(x, df[sv.CHISQR].values, color= colour, linestyle=' ', marker=markers[row_index], label=f'Model {model_id} ') #-> {round(lastX2,2)}
            x2_ax.set_ylim(ymin=0, ymax=500)
            x2_ax.legend(fontsize=8)
            x2_ax.set_title(f'$\chi^2$',)
            x2_ax.set_ylabel(f'$\chi^2$', fontsize=10)

            #BICc

            biccValues = df[sv.BIC].values
            bicc_ax = axs[1]
            lastBic = biccValues[-1]
            bicc_ax.plot(x, biccValues, color= colour, linestyle=' ', marker=markers[row_index], label=f'Model {model_id} ') #--> BICc: {round(lastBic,3)}
            bicc_ax.set_ylabel('BICc', fontsize=10)
            bicc_ax.set_title('BICc',)
            bicc_ax.legend(fontsize=8)
            biccs.append((model_id,lastBic, colour))

            # fit
            if False:
                biccFit_ax = axs[2]
                minimiser = _OnePhaseDecayPlateauMinimiser()
                params = minimiser.guess(biccValues, x=np.arange(len(biccValues)))
                params[sv.PLATEAU].set(value=lastBic, vary=False)

                result = minimiser.fit(biccValues, params, x=np.arange(len(biccValues)))
                rate = result.params.get('rate').value
                fitted_params = result.best_values
                x_data = np.linspace(0, np.max(x), len(x))
                y_fit = onePhaseDecayPlateau_func(x_data, **fitted_params)
                biccFit_ax.plot(x_data, y_fit, 'r-', label=f'Fitted  model {model_id} -> rate: {round(rate,4)}', color= colour)
                biccFit_ax.set_ylabel('BICc Convergence rate', fontsize=10)
                biccFit_ax.set_title('BICc Convergence rate', )

                biccFit_ax.legend(fontsize=8)
                biccFit_ax.set_xlabel('iterations count', fontsize=10)

        sortedBiccs = sorted(biccs, key=lambda x: x[0])
        mods = np.array([i[0] for i in sortedBiccs])
        biccs = np.array([i[1] for i in sortedBiccs])
        _colours = np.array([i[2] for i in sortedBiccs])
        ix = np.argmin(biccs)
        lowMod = mods[ix]
        minBicc = biccs[ix]
        _colour = _colours[ix]

        # text = f'Lowest BICc Model: {lowMod} - value: {round(minBicc,3)} '
        # bicc_ax.set_title(text, color=_colour)
        fig.subplots_adjust(right=0.95, bottom=0.05, top=0.85, wspace=0.05, hspace=0.05)
        figures.append(fig)
        # break


    plt.minorticks_on()
    plt.yticks(minor=True)
    plt.tight_layout()
    # plt.subplots_adjust(hspace=0.5)
    # plt.show()

    with PdfPages(f'{topDir}/multipage.pdf') as pdf:
        # Save each figure to a separate page in the PDF
        for fig in figures:
            pdf.savefig(fig)
            plt.close(fig)  # Close the figure to free memory





if __name__ == '__main__':
    # _runATest()
    exnum = 5
    model = 'isotropic'
    model = 'Axially-Symmetric'
    model = 'Fully-Anisotropic'
    t = '29-05-24_11-04'
    # /Users/luca/Projects/AnalysisV3/src/python/ccpn/framework/lib/experimentAnalysis/calculationModels/relaxation/modelAnalysis/examples/5/outputs/ccpn_mf_29-05-24_09-05
    fields = [600.053]
    fields = [600.053, 800.19]
    # fields = [800.19]
    # fields = [500.130]
    p = f'/Users/luca/Projects/AnalysisV3/src/python/ccpn/framework/lib/experimentAnalysis/calculationModels/relaxation/modelFreeAnalysis/examples/{exnum}/outputs/ccpn_mf_{t}/{model}/tables'
    p =f'/Users/luca/Projects/AnalysisV3/data/testProjects/CcpnModelAnalysisTutorial/ModelAnalysisData/outputExample/ModelAnalysisU/ModelAnalysisU_10-10-24_23-01/Isotropic/tables'
    p = f'/Users/luca/Documents/V3-testings/ModelAnalysis-OtherEquation-2fields-ax-low-progress/ModelAnalysis-OtherEquation-2fields-ax-low-progress_17-10-24_10-12/Axially-Symmetric/tables'
    _makeIntermediatePlots(f'{p}/minimiserProgress',  fields=fields)
    resultPath = f'{p}/Step_3_finalOptimisation.csv'
    pt = aPath(resultPath)
    df = pd.read_csv(pt)
    df.name = 'Final Results'
    resultPath2 = f'{p}/Isotropic_fitting_result_final.csv'
    pt2 = aPath(resultPath2)
    df2 = pd.read_csv(pt2)
    df2.name = 'Isotropic_fitting_result_final'# 'Model selection Results'

    plotS2TeRexResults([df], p, interactive=False)


