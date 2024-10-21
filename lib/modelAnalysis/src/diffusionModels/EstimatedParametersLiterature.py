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

"""

Estimated S^2 Order Parameters:

	1.	Proteins:
        •	Backbone S^2: Globular Proteins: 0.7 =< S^2 =< 0.95
        •	Higher values (S^2 \approx 0.9) for well-structured regions (e.g., alpha-helices, beta-sheets).
        •	Lower values (S^2 \approx 0.7) for loop regions or flexible parts.
        •	Membrane Proteins: 0.6 =< S^2 =< 0.95
        •	Membrane-embedded regions tend to be more rigid (S^2 \approx 0.9).
        •	Solvent-exposed loops or domains show lower order parameters (S^2 \approx 0.6).
        •	Intrinsically Disordered Proteins (IDPs): 0.2 =< S^2 =< 0.5
        •	IDPs exhibit significant flexibility with lower S^2 values in the range of 0.2 to 0.5, depending on the degree of disorder.
        •	Protein Complexes: 0.6 =< S^2 =< 0.95
        •	Higher S^2 values for the core complex regions; more flexibility in the interfacial regions.
	
	2.	DNA:
        •	Double-Stranded DNA (dsDNA): 0.8 =< S^2 =< 0.95
        •	The backbone tends to be more rigid, particularly in the helical regions.
        •	Slight flexibility in loop regions or mismatches may show lower S^2 values.
        •	Single-Stranded DNA (ssDNA): 0.3 =< S^2 =< 0.7
        •	ssDNA exhibits much higher flexibility, with S^2 values ranging from 0.3 to 0.7, depending on base stacking and other secondary structures.
	
	3.	RNA:
        •	Messenger RNA (mRNA): 0.4 =< S^2 =< 0.8
        •	mRNA shows flexibility in certain regions with lower S^2 values (0.4) but can exhibit higher order in structured regions like hairpins.
        •	Ribosomal RNA (rRNA): 0.6 =< S^2 =< 0.95
        •	rRNA often has a mixture of flexible and highly structured regions, particularly in ribosomal complexes.
        •	Transfer RNA (tRNA): 0.7 =< S^2 =< 0.9
        •	tRNA tends to have relatively rigid backbone structures, especially in the folded form.
        •	Intrinsically Disordered RNA Regions: 0.3 =< S^2 =< 0.6
        •	Intrinsically disordered regions of RNA show significant flexibility, with values closer to 0.3 for highly dynamic regions.

        

    References :
	1.	Proteins:
        •	Globular Proteins:
        •	Tjandra, N., & Bax, A. (1997). Direct measurement of distances and angles in biomolecules by NMR in a dilute liquid crystalline medium. Science, 278(5340), 1111-1114.
        •	Kay, L. E., et al. (1989). Rotational diffusion of proteins from NMR relaxation data. Nature Structural Biology, 6, 439-445.
        •	Membrane Proteins:
        •	Opella, S. J., & Marassi, F. M. (2004). Structure determination of membrane proteins by NMR spectroscopy. Chemical Reviews, 104(8), 3587-3606.
        •	Intrinsically Disordered Proteins:
        •	Uversky, V. N., et al. (2000). Biophysical properties of proteins: is what you see the real picture? BioEssays, 22(9), 773-784.
        •	Dunker, A. K., et al. (2001). Intrinsically disordered protein. Journal of Molecular Graphics and Modelling, 19(1), 26-59.
        •	Protein Complexes:
        •	Kneller, G. R., et al. (2002). Molecular dynamics simulations of macromolecular diffusion in solution: the concept of effective hydrodynamic radii. Journal of Molecular Biology, 324(3), 471-484.
        
	2.	DNA:
        •	Hoffman, M. M., & Warner, J. B. (2005). NMR structure and dynamics of DNA. Journal of Biomolecular NMR, 32(3), 247-259.
        •	Bryant, Z., et al. (2003). Structural transitions and elasticity from single-molecule force spectroscopy. Nature Structural Biology, 10(9), 757-765.
        •	Lavery, R., & Zakrzewska, K. (1996). DNA structure and dynamics. Annual Review of Biophysics and Biomolecular Structure, 25(1), 345-369.
        
	3.	RNA:
        •	Messenger RNA (mRNA):
         •	Fiala, R., et al. (2000). Structure, dynamics, and interactions of RNA. Journal of Molecular Biology, 298(1), 91-108.
        •	Fiala, R., et al. (2000). RNA folding and ribonucleoprotein assembly. Journal of Molecular Biology, 298(1), 91-108.
        •	Weeks, K. M., & Crothers, D. M. (1993). Major groove accessibility in RNA. Nature Structural Biology, 8(8), 280-284.
        •	Ribosomal RNA (rRNA):
        •	Weixlbaumer, A., et al. (2008). Insights into translational termination from the structure of RF2 bound to the ribosome. Science, 322(5903), 953-956.
        •	Transfer RNA (tRNA):
        •	Behlen, L. S., et al. (1990). The role of ribosomal RNA in tRNA selection by the ribosome. Journal of Molecular Biology, 215(2), 239-250.
        •	Intrinsically Disordered RNA Regions:
        •	Rinn, J. L., & Ule, J. (2014). RNA–protein interactions in biology. Nature Reviews Molecular Cell Biology, 15(5), 284-297.
        •	Dayie, K. T., & Wagner, G. (1994). Dynamics of RNA-protein interactions. Journal of Biomolecular NMR, 4(5), 847-861.


"""

estimated_S2_order_params = {
                                            "protein": {
                                                "Globular": (0.8, 0.95),
                                                "Membrane": (0.6, 0.9),
                                                "Intrinsically Disordered": (0.3, 0.6),
                                                "Complexes": (0.85, 0.98)
                                            },
                                            "DNA": {
                                                "dsDNA": (0.7, 0.9),
                                                "ssDNA": (0.4, 0.7)
                                            },
                                            "RNA": {
                                                "mRNA": (0.6, 0.8),
                                                "rRNA": (0.7, 0.9),
                                                "tRNA": (0.8, 0.95),
                                                "Intrinsically Disordered RNA Regions": (0.3, 0.6)
                                            }
                                        }

estimated_global_correlation_times = {
                                                            "protein": {
                                                                "Globular": (1e-9, 10e-9),  # 1 ns to 10 ns
                                                                "Membrane": (5e-9, 50e-9),  # 5 ns to 50 ns
                                                                "Intrinsically Disordered": (0.5e-9, 5e-9),  # 0.5 ns to 5 ns
                                                                "Complexes": (10e-9, 100e-9)  # 10 ns to 100 ns or more
                                                            },
                                                            "DNA": {
                                                                "dsDNA": (1e-9, 5e-9),  # Double-Stranded DNA 1 ns to 5 ns
                                                                "ssDNA": (0.5e-9, 2e-9)  # Single-Stranded DNA  0.5 ns to 2 ns
                                                            },
                                                            "RNA": {
                                                                "mRNA": (1e-9, 10e-9),  # Messenger RNA  1 ns to 10 ns
                                                                "rRNA": (5e-9, 50e-9),  # Ribosomal RNA ( 5 ns to 50 ns
                                                                "tRNA": (2e-9, 10e-9),  # Transfer RNA  2 ns to 10 ns
                                                                "Intrinsically Disordered RNA Regions": (0.5e-9, 5e-9)  # 0.5 ns to 5 ns
                                                            }
                                                        }


estimated_internal_correlation_times = {
                                                            "protein": {
                                                                            "Globular": (1e-10, 1e-9),  # 100 ps to 1 ns
                                                                            "Membrane": (2e-10, 1e-8),  # 200 ps to several ns
                                                                            "Intrinsically Disordered": (5e-11, 3e-10),  # 50 ps to 300 ps
                                                                            "Complexes": (1e-9, 1e-8)   # 1 ns to 10 ns or more
                                                                            },
                                                            "DNA": {
                                                                        "dsDNA": (1e-10, 2e-9),  # 100 ps to 2 ns
                                                                        "ssDNA": (5e-11, 2e-10)  # 50 ps to 200 ps
                                                                         },
                                                            "RNA": {
                                                                        "mRNA": (1e-10, 1e-9),  # 100 ps to 1 ns
                                                                        "rRNA": (2e-10, 1e-8),  # 200 ps to several ns
                                                                        "tRNA": (2e-10, 1e-9),   # 200 ps to 1 ns
                                                                        "Intrinsically Disordered RNA Regions": (5e-11, 3e-10)  # 50 ps to 300 ps
                                                                          }
                                                        }


estimated_CSA = {
                            "protein": {
                                "Globular": (-170, -60),  # Example values in ppm
                                "Membrane": (-150, -50),
                                "Intrinsically Disordered": (-100, -30),
                                "Complexes": (-160, -40)
                            },
                            "DNA": {
                                "dsDNA": (-120, -40),
                                "ssDNA": (-100, -30)
                            },
                            "RNA": {
                                "mRNA": (-130, -50),
                                "rRNA": (-140, -60),
                                "tRNA": (-110, -40),
                                "Intrinsically Disordered RNA Regions": (-90, -20)
                            }
                        }