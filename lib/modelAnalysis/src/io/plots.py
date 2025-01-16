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
#=========================================================================================
# Start of code
#=========================================================================================

import re
import glob
import sys
import numpy as np
import pandas as pd
from ccpn.util.Common import percentage
import ccpn.framework.lib.experimentAnalysis.SeriesAnalysisVariables as sv
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib.backends.backend_pdf import PdfPages
from ccpn.util.Path import aPath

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

def _getX(df, column):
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
    xRes = []
    for i, gdf in enumerate(dfs):
        for modID, df in gdf.groupby([sv.MODEL_ID]):
            x = _getX(df, sv.NMRRESIDUECODE)
            xRes.extend(x)
            label = getattr(df, 'name', None)
            if colours is None or len(colours)!= len(dfs):
                colours = matplotlibColours
            colour = colours[modID]
            if not label:
                label = f'Model_{modID}'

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
    axTm.set_ylim(ymin=0)
    # set the xLim
    xlim = [min(xRes),max(xRes)]
    axSe.set_xlim(*xlim)
    axTe.set_xlim(*xlim)
    axRex.set_xlim(*xlim)
    axTm.set_xlim(*xlim)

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

def _extractInteger(filename):
    return int(filename.split('_')[-1].split('.')[0])

def _extractResCodeFromPath(filename):
    try:
        return int(filename.basename)
    except:
        return 0

def _extractFieldsByPrefixes(columns, prefixes):
    """Given a set of columns containing the field and the rate Id, return the sorted unique fields. E.g.:
    columns = ["R1_err_800.19", "R2_800.19", "R2_err_800.19", "HetNoe_800.19", "HetNoe_err_800.19"]
    prefixes = ["R1", "R2", "HetNoe"]
    fields = _extractFieldsByPrefixes(columns, prefixes)  >> 800.109
    """

    pattern = re.compile(rf"({'|'.join(map(re.escape, prefixes))})(?:_err)?_(\d+\.\d+)")
    values = {float(match.group(2)) for string in columns if (match := pattern.search(string))}
    return sorted(values)

def _getColumnsByPrefixes(df, prefixes):
    matching_columns = [col for col in df.columns if any(col.startswith(prefix) for prefix in prefixes)]
    return matching_columns

def getLastElements(arr, count=100):
    """
    Returns the last x elements of the given array.
    If the array has fewer than x elements, returns the entire array.
    """
    return arr[-count:] if len(arr) >= count else arr

def _plotRates(ratesFiles, steps=None):

    markers = ['.', '*', '+', 'o', 'x', 'D', ',', 's', 'd']
    rates = [sv.R1, sv.R2, sv.HETNOE]

    # ~~~~~ Plot Experimental vs Computed Rates ~~~~~
    # get the fields count
    fieldsCounts = []
    for row_index, modelDataPath in enumerate(ratesFiles):
        modelDataPath = aPath(modelDataPath)
        df = pd.read_csv(str(modelDataPath))
        model_id = df['model_id'].values[0]
        colour = list(colours.values())[row_index]
        columns = _getColumnsByPrefixes(df, rates)
        fields = _extractFieldsByPrefixes(columns, rates)
        fieldsCounts.append(len(fields))
    maxFieldCount = max(fieldsCounts)
    fig = plt.figure()
    gs = fig.add_gridspec(len(rates), maxFieldCount, hspace=0, wspace=0.25)
    axs = gs.subplots()  #sharex='col', sharey='row')

    for row_index, modelDataPath in enumerate(ratesFiles):
        modelDataPath = aPath(modelDataPath)
        df = pd.read_csv(str(modelDataPath))
        model_id = df['model_id'].values[0]
        colour = list(colours.values())[row_index]
        columns = _getColumnsByPrefixes(df, rates)
        fields = _extractFieldsByPrefixes(columns, rates)
        # if we have multiple runs, take only the last subset (e.g.: last montecarlo sampling)
        x = df['iter'].max()
        last_subset_start = df[df['iter'] == 1].index[-1]
        last_subset = df.loc[last_subset_start:last_subset_start + x - 1]
        for col_index, field in enumerate(fields):
            for rateIndex, rate in enumerate(rates):
                if len(fields)>1:
                    rateAx = axs[rateIndex, col_index]
                else:
                    rateAx = axs[rateIndex]

                expValues = last_subset[f'{rate}_{field}'].values
                pValues = last_subset[f'{rate}_{field}_p'].values
                if steps is not None:
                    # Set major ticks only every 10 units
                    major_ticks = np.arange(0, steps, 10)  # Ticks at 0, 10, 20, ..., 90
                    rateAx.set_xticks(major_ticks)
                    # Set the x-tick labels to be reversed from -100 to -1
                    rateAx.set_xticklabels(np.arange(-steps, 0, 10))  # Labels at -100, -90, ..., -10
                    expValues = getLastElements(expValues, steps)
                    pValues = getLastElements(pValues, steps)
                rateAx.plot(pValues, color=colour, linestyle=' ', marker=markers[row_index], label=f'Model {model_id}', ms=2)
                rateAx.plot(expValues, color='green', ms=2)

                rateAx.set_xlabel('Iteration count', fontsize=7)
                rateAx.tick_params(axis='x', labelsize=6)
                rateAx.set_ylabel(f'{rate}', fontsize=7, va='center', ha='center')
                rateAx.tick_params(axis='y', labelsize=6)
                rateAx.set_ylim(ymin=expValues[0]/2, ymax=expValues[0]*2)
    # axs[0,0].legend(loc='upper right', fontsize=5)
    return fig

def _plotParamsProgress(ratesFiles, steps=None):

    markers = ['.', '*', '+', 'o', 'x', 'D', ',', 's', 'd']
    params = [sv.S2, sv.TE, sv.REX]
    # ~~~~~ Plot Experimental vs Computed Rates ~~~~~
    fig = plt.figure()
    gs = fig.add_gridspec(3, 1)
    axs = gs.subplots()  #sharex='col', sharey='row')

    for row_index, modelDataPath in enumerate(ratesFiles):
        modelDataPath = aPath(modelDataPath)
        df = pd.read_csv(str(modelDataPath))
        model_id = df['model_id'].values[0]
        colour = list(colours.values())[row_index]
        columns = _getColumnsByPrefixes(df, params)
        # if we have multiple runs, take only the last subset (e.g.: last montecarlo sampling)
        x = df['iter'].max()
        last_subset_start = df[df['iter'] == 1].index[-1]
        last_subset = df.loc[last_subset_start:last_subset_start + x - 1]

        for columnIdx, column in enumerate(columns):
            rateAx = axs[columnIdx]
            paramValues = last_subset[column].values
            if steps is not None:
                # Set major ticks only every 10 units
                major_ticks = np.arange(0, steps, 10)  # Ticks at 0, 10, 20, ..., 90
                rateAx.set_xticks(major_ticks)
                # Set the x-tick labels to be reversed from -100 to -1
                rateAx.set_xticklabels(np.arange(-steps, 0, 10))  # Labels at -100, -90, ..., -10
                paramValues = getLastElements(paramValues, steps)
            rateAx.plot(paramValues, color=colour, linestyle=' ', marker=markers[row_index], label=f'Model {model_id}', ms=2)
            rateAx.set_xlabel('Iteration count', fontsize=7)
            rateAx.tick_params(axis='x', labelsize=6)
            rateAx.set_ylabel(f'{column}', fontsize=7, va='center', ha='center')
            rateAx.tick_params(axis='y', labelsize=6)
    axs[0].legend(loc='upper right', fontsize=5)
    return fig

def _plotProgressData(progressDataPath, outputPdfPath, plotRates=True, plotMinimisationStatistics=False, plotTail=False, plotParams=False ):
    """
    topDir/ resultDir / model / tables / group dirs/ residue dirs / .csv
    -  # loop over each file we have per residue and concat dataframes
    fieldsData = [R1_600.053 R1_err_600.053 R1_600.053_p R2_600.053 R2_err_600.053 R2_600.053_p HetNoe_600.053 HetNoe_err_600.053 HetNoe_600.053 R1_800.19 R1_err_800.19  R2_800.19 R2_err_800.19 HetNoe_800.19 HetNoe_err_800.19]
    """
    plt.close('all')
    markers = ['.', '*', '+', 'o', 'x', 'D', ',', 's', 'd']
    topDir = aPath(progressDataPath)
    sorted_Residues = sorted(topDir.listdir(), key=_extractResCodeFromPath, reverse=False)


    with PdfPages(outputPdfPath) as pdf:
        for residueDirPath in sorted_Residues:

            if not residueDirPath.is_dir():
                continue
            files = glob.glob(f'{residueDirPath}/*.csv')
            sorted_files = sorted(files, key=_extractInteger, reverse=True)
            residueDirPath = aPath(residueDirPath)
            resName = residueDirPath.name
            msg = f'Processing progress data for residue {resName}. Updating pdf report ({outputPdfPath})... \n'
            sys.stdout.write(msg)
            if plotRates:
                fig = _plotRates(sorted_files)
                fig.suptitle(f'Residue {resName} - Experimental vs Computed rates')
                pdf.savefig(fig)
                plt.close(fig)
                # # ~~~~~ Plot last minimisation region ~~~~~
                if plotTail:
                    tail_iterCount = 50
                    fig = _plotRates(sorted_files, tail_iterCount)
                    fig.suptitle(f'Iteration tail for Residue {resName} - Experimental vs Computed rates')
                    pdf.savefig(fig)
                    plt.close(fig)

            if plotParams:
                fig = _plotParamsProgress(sorted_files)
                fig.suptitle(f'Residue {resName} - Optimised Params')
                pdf.savefig(fig)
                plt.close(fig)
                # # ~~~~~ Plot last minimisation region ~~~~~
                if plotTail:
                    tail_iterCount = 50
                    fig = _plotRates(sorted_files, tail_iterCount)
                    fig.suptitle(f'Iteration tail for Residue {resName} - Optimised Params')
                    pdf.savefig(fig)
                    plt.close(fig)

            # ~~~~~ Plot Minimisation Statistics ~~~~~
            if plotMinimisationStatistics:
                stats = [sv.CHISQR, sv.BIC, sv.BICc, sv.AIC, sv.AICc]
                fig = plt.figure()
                gs = fig.add_gridspec(len(stats), 2, hspace=0, wspace=0.25)
                axsStats = gs.subplots()  #sharex='col', sharey='row')
                fig.suptitle(f'Residue {resName} - Minimisation Statistics')
                for row_index, modelDataPath in enumerate(sorted_files):
                    modelDataPath = aPath(modelDataPath)
                    df = pd.read_csv(str(modelDataPath))
                    availableStats = [stat for stat in stats if stat in df]
                    maxIter = df['iter'].max()
                    last_subset_start = df[df['iter'] == 1].index[-1]
                    last_subset = df.loc[last_subset_start:last_subset_start + maxIter - 1]
                    colour = list(colours.values())[row_index]
                    model_id = last_subset['model_id'].values[0]
                    for istat, stat in enumerate(availableStats):
                        values = last_subset[stat].values
                        for col in [0,1]:
                            if col == 0:
                                ax = axsStats[istat, col]
                                ax.plot(values, color=colour, linestyle=' ', marker=markers[row_index], label=f'Model {model_id}', ms=2)
                                lab = r'$\chi^2$' if stat == sv.CHISQR else stat
                                ax.set_ylabel(f'{lab}', fontsize=7, va='center', ha='center')
                                ax.set_xlabel('Iteration count', fontsize=7)
                                ax.tick_params(axis='x', labelsize=6)
                                ax.tick_params(axis='y', labelsize=6)
                            else:
                                #   show only the tail
                                ax = axsStats[istat, col]
                                values = getLastElements(values, tail_iterCount)
                                major_ticks = np.arange(0, tail_iterCount, 10)
                                ax.set_xticks(major_ticks)
                                ax.set_xticklabels(np.arange(-tail_iterCount, 0, 10))  # Labels at -100, -90, ..., -10
                                ax.plot(values, color=colour, linestyle=' ', marker=markers[row_index], label=f'Model {model_id}', ms=2)
                                lab = r'$\chi^2$' if stat == sv.CHISQR else stat
                                ax.set_xlabel('Iteration count', fontsize=7)
                                ax.tick_params(axis='x', labelsize=6)
                                ax.set_ylabel(f'{lab}', fontsize=7, va='center', ha='center')
                                ax.tick_params(axis='y', labelsize=6)
                axsStats[0,0].legend(loc='upper right', fontsize=5)
                pdf.savefig(fig)
                plt.close(fig)




if __name__ == '__main__':
    pp = '/Users/luca/Documents/V3-testings/UBI/UBI_high/UBI_high_21-11-24_12-07/Isotropic/tables/combined_models.csv'
    df = pd.read_csv(pp)
    plotS2TeRexResults([df], pp+'.pdf')
    # p = f'/Users/luca/Documents/V3-testings/randtobest1bin-high-progress-lowmutation/randtobest1bin-high-progress-lowmutation_18-11-24_19-15/Axially-Symmetric/tables/_progress_data_final_optimisation'
    # nameP = f'{p.split("/")[-4]}-final_param-optimisation.pdf'
    # _plotProgressData(p,  f'{p}/{nameP}', plotRates=False, plotParams=True)


