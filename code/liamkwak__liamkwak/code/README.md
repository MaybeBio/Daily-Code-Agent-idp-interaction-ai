# About Me 👋
Hi, I'm Liam, a computational biophysicist working at the intersection of molecular simulation and machine learning. Specifically, I use **molecular dynamics (MD) simulations to understand the conformational ensembles of highly flexible and disordered proteins, and to apply this knowledge to develop new therapeutics that target them**. My research spans intrinsically disordered proteins (IDPs), G protein-coupled receptors (GPCRs), force field development for disordered proteins, and computer-aided drug design.

I'm a postbaccalaureate fellow in the Department of Chemistry at Pomona College, working with Dr. Roberto A. Garza-López. I'm also the CEO/CSO and founder of Atomix Labs, a nonprofit research organization that brings together undergraduate and high school students interested in using molecular simulations to understand human biology and disease. I'd love to connect if you share similar interests (liam.kwak@pomona.edu)!

See [CV here](https://github.com/liamkwak/liamkwak/blob/main/Liam_Kwak_CV.pdf) | See summary of research and projects below ⬇️.

# Research 🔬

## Conformational dynamics and disorder of HPV-16 E6
E6 is an oncoprotein from human papillomavirus type 16 (HPV-16), and a major driver of cervical and head-and-neck cancers. Crystal structures show E6 in one well-defined shape, usually bound to a partner protein. In solution, however, parts of E6 are flexible or disordered, and these regions are hard to see with experiments alone.

Using all-atom molecular dynamics and well-tempered metadynamics simulations, I found that E6's interdomain linker and C-terminus are intrinsically disordered regions that spontaneously unfold on the microsecond timescale. I then used Markov state modeling and BioEmu, a neural network–based model that predicts equilibrium protein structure ensembles, to describe the kinetics and dynamics behind these conformational transitions.

[Code](https://github.com/liamkwak/Kwak_Conformational_Dynamics_HPV16E6_2026) | [Paper](https://doi.org/10.1021/acs.jpcb.6c04908) | [Trajectories](https://doi.org/10.5281/zenodo.23779443)

## Structural dynamics of μ-opioid receptor allosteric modulation
The μ-opioid receptor (MOR) is the GPCR targeted by morphine and fentanyl. Positive and negative allosteric modulators bind away from the orthosteric site and tune how the receptor responds to its ligands. They are a promising route to safer analgesics, but how they change receptor signaling at the atomic level is not well understood.

I used all-atom MD and enhanced sampling simulations to study how allosteric modulators change the receptor's conformational dynamics and coupling to cytoplasmic G protein transducers. This work was my senior thesis, which received Distinction in the Senior Exercise, and I presented it at ACS Spring 2026.

[Preprint](https://doi.org/10.26434/chemrxiv.15010296/v1)

## Structural and kinetic basis of LRP1 and fibrinogen binding
Fibrinogen is a blood plasma protein that is essential for clotting, and its levels rise during systemic inflammation. Low-density lipoprotein receptor-related protein 1 (LRP1) is a cell-surface receptor that removes many proteins from circulation. Earlier work showed that LRP1 binds fibrinogen, which suggests that it may help control fibrinogen levels. However, the strength and structural basis of this interaction were not well defined.

Using molecular dynamics simulations, I found that LRP1 engages four distinct sites on fibrinogen through a combination of electrostatic, hydrophobic, and cation-π interactions. This multivalent interface extends the canonical pattern of LRP1-ligand recognition. Quartz crystal microbalance with dissipation monitoring (QCM-D) experiments, performed by a collaborator, showed that the binding is specific and moderately strong, with a dissociation constant on the order of 100 nM. Together, these results provide a mechanistic basis for how LRP1 could clear fibrinogen during inflammation.

[Paper](https://doi.org/10.1016/j.bpj.2026.01.008)

## Small molecule binding to intrinsically disordered proteins
Intrinsically disordered proteins (IDPs) do not fold into a single stable structure. Instead, they exist as ensembles of rapidly interconverting conformations. This flexibility lets them interact with many partners in signaling and gene regulation, and their dysregulation is linked to cancer and neurodegenerative disease. The same flexibility makes them difficult to drug. Structure-based drug design usually starts from a well-defined binding pocket, which IDPs generally lack. Small molecules often bind IDPs through weak, transient contacts spread across many conformations, and these interactions are hard to capture with experiments or conventional simulations.

NUPR1 is a small, stress-induced IDP that is overexpressed in pancreatic cancer and supports tumor growth. Small molecules that bind NUPR1 and slow tumor growth in mice have been reported, but because the protein has no fixed structure, it is difficult to see how they work at the atomic level. Using replica exchange with solute tempering (REST3) simulations, an enhanced sampling method suited to disordered proteins, I am elucidating the molecular mechanism of small molecule inhibition of NUPR1. The goal is to understand how these molecules engage a constantly changing target, and to use that knowledge to guide the design of drugs for other disordered proteins.

## Molecular basis of flavonoid binding to tyrosinase
Tyrosinase is a copper-containing enzyme that catalyzes the rate-limiting steps of melanin production, which makes it a therapeutic target for hyperpigmentation disorders. Flavonoids are natural polyphenols that inhibit tyrosinase, but the molecular basis of their binding is not fully understood.

In this collaborative study, we combined QCM-D experiments with all-atom molecular dynamics simulations to compare how three water-soluble flavonoids, epicatechin, taxifolin, and rutin, bind to tyrosinase. In the QCM-D measurements, epicatechin showed approximately 4-fold weaker apparent affinity than taxifolin and rutin. The simulations suggest why: taxifolin and rutin have a rigid, preorganized core that keeps them in persistent contact with the active site near the catalytic copper center, while the more flexible epicatechin holds these contacts less consistently. These findings offer a framework for designing better tyrosinase inhibitors.

[Paper](https://doi.org/10.1021/acs.langmuir.6c04466)

## Computer-aided drug design
Discovering a new drug is slow and expensive, in part because the number of possible drug-like molecules is far larger than any laboratory could make and test. Computer-aided drug design (CADD) uses computational models to predict which molecules are most likely to bind a disease target. In structure-based virtual screening, large libraries of compounds are docked into the three-dimensional structure of a target protein and ranked by how well they are predicted to bind. Researchers can then focus experiments on a small set of promising candidates instead of testing every compound, which can greatly accelerate the early stages of drug discovery. Molecular dynamics simulations add a further check by testing whether a predicted binding pose stays stable as the protein moves.

Using structure-based virtual screening and molecular dynamics simulations, my collaborators and I uncovered potential new inhibitors of diverse disease targets:
- A dihydrobenzo[h]quinazoline scaffold that targets HPV-16 E6. [Preprint](https://doi.org/10.26434/chemrxiv-2026-64n5z/v2)
- Inhibitors of cycloguanil-resistant *Plasmodium falciparum* dihydrofolate reductase (malaria). [Preprint](https://doi.org/10.26434/chemrxiv.15011956/v1)
- Copper(II) Schiff-base chelates that target the SARS-CoV-2 main protease. [Paper](https://doi.org/10.1002/ntls.70012)

# Projects

## DisoLig: ligand parameters for simulating small molecule binding to disordered proteins
In an MD simulation, a force field describes how atoms interact. Force fields for proteins are developed separately from those for small molecules, which usually assign parameters to a new ligand by analogy to known chemistry. Small molecules tend to bind IDPs through weak, transient contacts, so errors in the ligand parameters can affect which interactions a simulation predicts.

DisoLig is a Python tool that uses quantum mechanical (QM) calculations to refine the parameters of a small molecule for these simulations. The user provides a molecule and selects a protein force field, such as a99SB-disp or CHARMM36m. DisoLig then chooses a compatible ligand force field (GAFF2 or CGenFF) and water model. Starting from the standard parameters, it fits the partial charges, bonds, angles, and torsions to QM reference data, and keeps a bonded or torsion fit only if it agrees better with that data than the starting model. The output is a set of ligand parameters, with a record of each fit, for the user to review and test before running protein simulations.

[Code](https://github.com/liamkwak/DisoLig)

## GiWat: finding conserved internal water sites in G proteins
Water molecules buried inside a protein can form hydrogen bonds that help hold its structure together. Many experimental structures do not resolve these waters, so they can be missing from the starting model of an MD simulation.

GiWat is a Python tool that predicts where internal waters belong in a G protein structure. It takes the waters observed in experimental reference structures and transfers them into a target structure by superposing the protein backbone around each water. It keeps the sites that recur across references, then checks each one for polar contacts, steric clashes, and shielding from bulk solvent. The included reference set focuses on the Gαᵢ₁β₁γ₂ heterotrimer, and users can extend it with their own structures. The output is a set of water positions that can be opened in a molecular viewer, with a table of the evidence behind each site.

[Code](https://github.com/liamkwak/GiWat)

---

Last updated: December 2026
