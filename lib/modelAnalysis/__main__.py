"""
This module is the entry point to the ModelAnalysis Plugin
It defines the command-line arguments and parser for the No-gui usage.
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
__dateModified__ = "$dateModified: 2024-06-28 10:33:01 +0100 (Fri, June 28, 2024) $"
__version__ = "$Revision: 3.2.2 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2024-04-04 12:39:28 +0100 (Thu, April 04, 2024) $"
#=========================================================================================
# Start of code
#=========================================================================================

import argparse
from ccpn.AnalysisDynamics.lib.modelAnalysis.CcpnModelAnalysis import CcpnModelAnalysis, MODELANALYSISVERSION



def _defineProgramArguments():
    """Define the arguments of the program
    return argparse instance
    """

    parser = argparse.ArgumentParser(
            description='This script runs ModelAnalysis fittings based on the provided JSON input files and settings.'
            )

    parser.add_argument(
            '--input',
            '-i',
            help='File path for the JSON file containing the rates information and other inputs. See inputTemplate.json.',
            # required=True
            )
    parser.add_argument(
            '--settings',
            '-s',
            help='File path for the JSON file containing the running settings.',
            # required=True
            )

    parser.add_argument(
            '--version',
            '-v',
            action='version',
            version=f'{MODELANALYSISVERSION}',
            help='Echo the current version identifier', )

    parser.add_argument(
            '--demo',
            '-d',
            help='Run a demo version', )

    return parser


def main(demo=True):
    """
    Entry point, defines the command-line arguments and starts the machinery based on the input settings.
    """

    parser = _defineProgramArguments()
    args = parser.parse_args()


    if not (args.input and args.settings) and not demo:
        parser.print_help()
        parser.error('The following arguments are required: --input, --settings')

    # Get file paths from arguments
    inputFilePath = args.input
    settingsFilePath = args.settings

    # Initialize and run ModelAnalysis
    mf = CcpnModelAnalysis(inputJsonPath=inputFilePath, settingsJsonPath=settingsFilePath)
    mf.runFittings()
    return mf

if __name__ == "__main__":
    mf = main()

