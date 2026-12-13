# Biomolecular flux
Data repository for "Non-equilibrium modeling of directed flux through biomolecular condensates" manuscript.

## Organization
* **Figures**<br>
  Directory containing all the data files required for reproducing the main manuscript figures -- Flux times, mean squared displacements, pore size distributions, radius of gyration, contact maps.

* **force-field**<br>
  Force field parameters compatibale with LAMMPS (version: stable_29Aug2024) for the flux simulations with native mpipi parameters `potential_60_particle_types.dat`, and reduced interactions `potential_60_particle_types_handoff_mech_weaker_G.dat`. Vanilla mpipi simulations (20 particle types) can be performed with the `potential.dat` force field file. 

* **template-configs**<br>
  Template configurations for all the host proteins with empty active sites. The active sites can be populated with any required guest molecules and used to perform the flux simulations.

* **tutorial**<br>
  A tutorial to conduct flux simulations for a given host condensate and guest molecules. README.md file inside the tutorial explains the protocol step-by-step.