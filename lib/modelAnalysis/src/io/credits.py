"""
This module defines the code for creating the credits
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

from ccpn.framework.credits import _strList
from ccpn.framework.PathsAndUrls import ccpnLicenceUrl, ccpnAboutUrl
from ...__version__ import MODEL_ANALYSIS_VERSION, PROGRAM_NAME

creditNames = ('Luca G. Mureddu', 'Frederick W. Muskett', 'Geerten W. Vuister')
references = ('N/A. Manuscript in preparation',)

def getCreditsText():
    """Initial text to terminal"""


    lines = [
        f"{PROGRAM_NAME}, version: {MODEL_ANALYSIS_VERSION}",
        "",
        f"CCPN licence. See {ccpnLicenceUrl}. Not to be distributed without prior consent!",
        "",
    ]

    # Authors section
    prefix = "Credits:      "
    creditNamesList = _strList(creditNames, maxlen=60)
    lines.append(f"{prefix}{creditNamesList[0]}")
    lines.extend(f"{' ' * len(prefix)}{crLine}" for crLine in creditNamesList[1:])
    lines.append(" " * len(prefix) + f"See {ccpnAboutUrl} for more information about the main software and people")

    # Reference section
    lines.append("")
    lines.append(f"Please cite:  {references[0]}")
    lines.extend(f"              {refLine}" for refLine in references[1:])

    # Disclaimer section
    lines.extend((
        "",
        "DISCLAIMER:   This program is offered 'as-is'. Under no circumstances will the authors, CCPN,",
        "              the Department of Molecular and Cell Biology, or the University of Leicester be",
        "              liable for any damage, loss of data, loss of revenue or any other undesired",
        "              consequences originating from the usage of this software."
    ))

    # Create framed output
    maxlen = max(map(len, lines))
    border = '=' * (maxlen + 8)
    framed_lines = [f'\n{border}\n']
    for line in lines:
        framed_lines.append(f'|   {line} ' + ' ' * (maxlen - len(line)) + '  |\n')
    framed_lines.append(f'{border}\n')

    return ''.join(framed_lines)


