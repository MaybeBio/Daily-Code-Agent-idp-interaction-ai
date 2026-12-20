Frustration in Coiled-Coil Binding Promotes Biomolecular Condensate Assembly

This repository contains the computational simulation code and associated input data for the manuscript entitled "Frustration in Coiled-Coil Binding Promotes Biomolecular Condensate Assembly", submitted to Cell Reports Physical Science.

Overview

The computational models investigate how sequence-dependent coiled-coil interactions and binding frustration influence molecular assembly, chain growth, dissociation, and spatial organization.

Repository Contents

File

Description

slide.R

Generation of coiled-coil dimer configurations through axial rotation, heptad sliding, and variation of interhelical separation.

potential.txt

GROMACS-calculated interaction energy dataset for different coiled-coil sequences and binding configurations.

Lattice_simulation.R

Two-dimensional lattice-based simulation of molecular assembly, dissociation, diffusion, and lattice expansion.

Chain_simulation.R

Simulation of chain formation, association, dissociation, and chain length distributions.

README.md

Documentation of the computational workflow, input data, and simulation procedures.

Sequence Nomenclature

The sequence-pair identifiers used in the simulation scripts and interaction energy dataset correspond to the coiled-coil constructs described in the manuscript.

Sequence ID

Coiled-coil construct

13_13

CC1CC2

31_31

CC2CC1

24_24

CC1′CC2′

42_42

CC2′CC1′

The repeated identifiers represent homotypic interactions between two identical coiled-coil constructs.

Binding Configurations

Three binding configurations are considered:

para: Parallel binding, in which one α-helix is displaced along its longitudinal axis relative to the other helix to generate different heptad shifts.

anti: Antiparallel binding, in which the forward-oriented α-helix remains fixed while the reverse-oriented α-helix is shifted to the right.

antian: Antiparallel binding, in which the forward-oriented α-helix remains fixed while the reverse-oriented α-helix is shifted to the left.

The left and right directions are defined according to the structural coordinate convention used for generating the initial dimer configurations.

Generation of Interaction Potentials

Initial coiled-coil dimer structures are constructed using CCBuilder.

The R script slide.R generates different structural configurations by systematically modifying the relative positions and orientations of the two α-helices. The structural transformations include:

Rotation about the longitudinal axes of the α-helices.

Axial displacement to generate different heptad-shifted configurations.

Transverse displacement to increase or decrease the interhelical separation.

The interaction energies of the resulting structures are calculated using GROMACS.

The interaction energy score is defined as the sum of the short-range Coulomb and Lennard-Jones interaction energies:

E_interaction = E_Coulomb_SR + E_LJ_SR

The calculated interaction energies are subsequently used to parameterize the chain assembly and lattice-based simulations.

Input Interaction Energy Dataset

The file potential.txt is a tab-delimited text file containing the following columns:

Column

Description

PDB

Identifier of the sampled structural configuration.

Coulomb_SR

Short-range Coulomb interaction energy (kJ/mol).

LJ_SR

Short-range Lennard-Jones interaction energy (kJ/mol).

sum

Sum of the short-range Coulomb and Lennard-Jones interaction energies (kJ/mol).

direction

Binding configuration (para, anti, or antian).

slide

Nominal axial displacement in heptad units.

seq

Sequence-pair identifier.

Multiple structural configurations are sampled for each sequence pair, binding orientation, and nominal heptad shift.

These interaction energy scores represent energetic inputs for the computational models rather than thermodynamic binding free energies.

Computational Workflow

Construction of initial coiled-coil dimers using CCBuilder.

Generation of structural configurations using slide.R.

Calculation of interaction energies using GROMACS.

Collection of interaction energies in potential.txt.

Energy-dependent chain assembly and dissociation simulations using Chain_simulation.R.

Spatial assembly and diffusion simulations using Lattice_simulation.R.

Simulation Models

Chain Assembly Model

The chain assembly model investigates how sequence-dependent interaction energies and heptad-shifted binding configurations influence chain growth, association, dissociation, and chain length distributions.

Two-Dimensional Lattice Model

The lattice model investigates the spatial organization of coiled-coil molecules through binding, dissociation, rotation, translation, and diffusion under periodic boundary conditions.

The simulation also includes a lattice expansion procedure to investigate molecular assembly and redistribution following a reduction in overall molecular density.

Model Limitations

Both computational models focus on molecular assembly mediated by coiled-coil interactions, with each molecule interacting with at most two other molecules. Additional intermolecular interactions that may contribute to higher-order assembly and micron-scale condensate formation are not explicitly included.

Requirements

The simulation scripts are implemented in R and require the following R packages:

data.table

dplyr

tibble

tidyr

rlang

ggplot2

RColorBrewer

The packages can be installed using:

install.packages(c(
  "data.table",
  "dplyr",
  "tibble",
  "tidyr",
  "rlang",
  "ggplot2",
  "RColorBrewer"
))

CCBuilder and GROMACS are additionally required for generating the initial structures and calculating interaction energies, respectively.

Usage

Download or clone this repository and set the R working directory to the repository root.

The interaction energy dataset potential.txt should be located in the same directory as the simulation scripts.

To run the lattice simulation:

source("Lattice_simulation.R")

To run the chain assembly simulation:

source("Chain_simulation.R")

Simulation parameters, sequence identifiers, and random seeds are specified within the corresponding scripts.

Data and Code Availability

The source code and associated input data are provided in this repository. The version associated with the publication will be archived on Zenodo to provide a permanent DOI and facilitate reproducibility.

Citation

Please cite the associated publication when using the code or data from this repository.

Full citation information and the permanent repository DOI will be updated upon publication.
