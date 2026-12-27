# p64_idr
IDR dynamics via Mpipi-recharged Molecular Dynamics.
The code used for the analysis is on IDRML_analysis.ipynb, the Machine Learning code is on IDRML_exML.ipynb and the associated log (output) file is on IDRML_exML.log


opt_conf folder contains the structures of the p64/ rev-p64 peptides.

the code with registration along with the peptide optimizer is on /registration_on


Please cite:
Electrostatic Gap Fields Guide the Design of Polyampholyte Peptides That Partition into and Promote Biomolecular Condensates

by

Ilias G. Karvounis and Vangelis Daskalakis *

J. Chem. Inf. Model. (2026); https://doi.org/10.1021/acs.jcim.6c02675

Abstract

Biomolecular condensates formed by proteins containing intrinsically disordered regions (IDRs) organize cellular processes and are implicated in disease, yet the rational design of molecules that partition into and modulate them remains difficult. We present a computational framework that derives condensate-partitioning peptides directly from coarse-grained simulations. From Langevin dynamics of seven IDR-containing proteins with RNA and free l-arginine we construct an electrostatic charge-density gap field, Δφ, defined as the difference between the averaged coarse-grained charge densities of condensed and noncondensed systems. Gradient-based optimization of a charge pattern whose induced field reproduces this target, followed by discretization to physical residues, returns a 64-residue net-neutral polyampholyte, p64, with intermediate charge patterning (κ = 0.615). Designs built from label-shuffled or spatially permuted fields resemble p64 less than the sequence the framework returns when given no field at all, indicating that the spatial information in Δφ is necessary rather than incidental. The sign pattern of Δφ governs where a peptide goes: p64 is enriched 26-fold in the dense phase, its charge-inverted counterpart is 2-fold less, and an Arg-free charge-inverted variant is excluded. Charge patterning also sets the size of the condensation effect; p64 extends the coexistence region of the FUS low-complexity domain from three of six temperature rungs to six and raises the dense-to-dilute density ratio 1.68-fold (95% CI, 1.57–1.79) over a degenerate block-polyampholyte control of matched composition. The approach offers a transferable framework from phase-behavior trajectories to sequences that target the condensed phase, especially where electrostatics drive liquid–liquid phase separation.

