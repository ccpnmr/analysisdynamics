
import matplotlib.pyplot as plt  # to plot
import numpy as np
import pandas as pd
import ccpn.AnalysisScreen.lib.experimentAnalysis.matching.MatchingVariables as mv
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
from ccpn.AnalysisScreen.lib.experimentAnalysis.r2CalcutationMethods import correlateProfiles
from scipy import signal



RCSIMILARITES =  'Ref-Control_Similarity'
CTSIMILARITES = 'Target-Control_Similarity'
RCRATIOS =  'Ref-Control_Ratio'
CTRATIOS = 'Target-Control_Ratio'
RCDISTANCES = 'Ref-Control_Distance'
CTDISTANCES = 'Target-Control_Distance'

VERYLARGE = 'Large'
LARGE = 'Large'
MEDIUM = 'Medium'
MINOR = 'Minor'
NA = 'N/A'


def _correlationCurve(y):
      const = int(len(y) * 0.0039)
      const = const if const > 0 else 1
      yC = signal.correlate(y, np.ones(const), mode='same') / const
      return yC

def _calculatePreScreeningReport(rr, cc, tt):
      df = pd.DataFrame()
      for i, (r, c, t) in enumerate(zip(rr,cc,tt)):
            x1,y1 = r.positions, r.intensities
            x2,y2 = c.positions, c.intensities
            x3,y3 = t.positions, t.intensities
            ## similarities
            y1C = _correlationCurve(y1)
            y2C =_correlationCurve(y2)
            y3C =_correlationCurve(y3)
            rcSim, *_ = correlateProfiles(y1C, y2C)
            ctSim, *_ = correlateProfiles(y2C, y3C)
            ## ratios
            rcRatio = y2.sum() / y1.sum()
            ctRatio = y2.sum() / y3.sum()
            ## Distances
            rcDist = (np.argmax(signal.correlate(y1, y2)) - (len(y2) - 1)) * np.mean(np.diff(x1))
            ctDist = (np.argmax(signal.correlate(y2, y3)) - (len(y3) - 1)) * np.mean(np.diff(x2))
            # buildData
            df.loc[i, mv.Reference_Pid] = r.pid
            df.loc[i, mv.Control_Pid] = c.pid
            df.loc[i, mv.Target_Pid] = t.pid
            df.loc[i, RCSIMILARITES] = rcSim
            df.loc[i, CTSIMILARITES] = ctSim
            df.loc[i, RCRATIOS] = rcRatio
            df.loc[i, CTRATIOS] = ctRatio
            df.loc[i, RCDISTANCES] = rcDist
            df.loc[i, CTDISTANCES] = ctDist
      return df

def _getMsgForScore(value):
      if value <= 0.05:
            msg = MINOR
      elif 0.05 < value <= 0.1:
            msg = MEDIUM
      elif 0.1 < value < 0.3:
            msg = LARGE
      elif value > 0.3:
            msg =  VERYLARGE
      else:
            msg = NA
      return msg

def _getMsgForDistScore(value):
      if value <= 0.01:
            msg = MINOR
      elif 0.01 < value <= 0.05:
            msg = MEDIUM
      elif 0.05 < value <= 0.1:
            msg = LARGE
      elif value > 0.1:
            msg =  VERYLARGE
      else:
            msg = NA
      return msg

def _calculateFinalScores(df, func = np.median):
      rcSims = df[RCSIMILARITES].values
      ctSims = df[CTSIMILARITES].values
      rcRatios = df[RCRATIOS].values
      ctRatios = df[CTRATIOS].values
      rcDistances = df[RCDISTANCES].values
      ctDistances = df[CTDISTANCES].values

      ## similarities
      rcsResult = 1 - func(rcSims)
      ctsResult = 1 - func(ctSims)
      rcsResultMsg = _getMsgForScore(rcsResult)
      ctsResultMsg = _getMsgForScore(ctsResult)

      ## Ratios
      rcrResult = 1 - func(rcRatios)
      ctrResult = 1 - func(ctRatios)
      rcrResultMsg = _getMsgForScore(rcrResult)
      ctrResultMsg = _getMsgForScore(ctrResult)

      ## Distances
      rcdistResult = abs(0 - func(rcDistances))
      ctdistResult = abs(0 - func(ctDistances))
      rcdistResultMsg = _getMsgForDistScore(rcdistResult)
      ctdistResultMsg = _getMsgForDistScore(ctdistResult)
            
      rResult = {mv.Similarity : [rcsResult, rcsResultMsg],
            mv.Ratio: [rcrResult, rcrResultMsg],
            mv.Delta: [rcDistances, rcdistResultMsg]
            }
      cResult = {mv.Similarity : [ctsResult, ctsResultMsg],
            mv.Ratio: [ctrResult, ctrResultMsg],
            mv.Delta: [ctDistances, ctdistResultMsg]
            }
      return rResult, cResult


def _getInspectionResultFigure(df):

      fig, axs = plt.subplots(ncols=2, nrows=3, figsize=(5.5, 3.5),
                              layout="constrained")

      title = 'Reference-Control Similarities'
      axs[0,0].plot(df[RCSIMILARITES].values, 'o',markersize=1 )
      axs[0,0].plot([1]*len(df[RCSIMILARITES].values), 'green' )
      axs[0,0].set_title(title)

      title = 'Control-Target Similarities'
      axs[0,1].plot(df[CTSIMILARITES].values, 'o',markersize=1)
      axs[0,1].plot([1]*len(df[CTSIMILARITES].values), 'green')
      axs[0,1].set_title(title)

      title = 'Control/Reference Intensity Ratios'
      axs[1,0].plot(df[RCRATIOS].values, 'o',markersize=1)
      axs[1,0].plot([1]*len(df[RCRATIOS].values), 'green' )
      axs[1,0].set_title(title)

      title = 'Control/Target Intensity Ratios'
      axs[1,1].plot(df[CTRATIOS].values, 'o',markersize=1)
      axs[1,1].plot([1]*len(df[CTRATIOS].values), 'green')
      axs[1,1].set_title(title)

      title = 'Reference-Control C-Distance'
      axs[2,0].plot(df[RCDISTANCES].values, 'o',markersize=1 )
      axs[2,0].plot([0]*len(df[RCDISTANCES].values),'green' )
      axs[2,0].set_title(title)

      title = 'Control-Target C-Distance'
      axs[2,1].plot(df[CTDISTANCES].values, 'o',markersize=1)
      axs[2,1].plot([0]*len(df[CTDISTANCES].values), 'green')
      axs[2,1].set_title(title)
      return fig

