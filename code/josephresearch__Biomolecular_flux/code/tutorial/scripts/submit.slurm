#!/bin/bash
#SBATCH --job-name=trace_flux
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=05:10:00
##SBATCH --account=YOUR_ACCOUNT          # EDIT ME (remove one '#' to activate)

# ---- EDIT ME: load the modules your LAMMPS build needs -----------------------
module purge
module load intel/2024.2
module load intel-mkl/2024.2
module load intel-mpi/gcc/2021.13
# -----------------------------------------------------------------------------
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# LAMMPS executable: set LMP in your environment or edit the default below
LMP=${LMP:-lmp}

# A fresh random seed for the velocities / Langevin noise of every segment
srun $LMP -in flux_run.lmp -var randomSeed $RANDOM
