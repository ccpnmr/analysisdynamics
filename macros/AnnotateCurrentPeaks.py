
#=========================================================================================
# General CCPN Licence, Reference and Credits
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2022"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")

#=========================================================================================
# Macro Created by:
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2022-04-12 14:49:24 +0100 (Tue, April 12, 2022) $"
__version__ = "$Revision: 3.1.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author__author__      =   "$Author: Luca Mureddu $"
__date__ = "$Date__date__        =   "$Date: 2021-05-20 12:34:46 +0100 (Thu, May 20, 2021) $"
#=========================================================================================
# Start of code
#=========================================================================================
__version__ = "$Revision: 3.1.0 $"
__Title__       =   "Annotate Peaks"
__Category__    =   "Screening"
__tags__        =   ("Current", "Annotations", "Peaks")
__Description__ =   """
                    Append a Tag to the annotation of current peaks and 
                    set figureOfMerit to a value.          
                    """
__Prerequisites__ = '''"""
                    Select peaks from display 
                         
                    """'''

##################################################################################################
#####################################    User's  Parameters  #####################################
##################################################################################################

Tag = 'Impurity'
FigureOfMerit = 0           # Peak with FoM of Zero are excluded from calculations
OverrideAnnotation = False  # If False it replaces the current annotation, if True it appends the Tag


##################################################################################################
#######################################  start of the code #######################################
##################################################################################################

for peak in current.peaks:
    if OverrideAnnotation:
        peak.annotation = Tag
    else:
        peak.annotation = '_'.join(filter(None, set([peak.annotation, Tag])))
    peak.figureOfMerit = FigureOfMerit
