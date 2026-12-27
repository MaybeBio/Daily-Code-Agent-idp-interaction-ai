#!/bin/bash
#SBATCH -c 40                                     # Number of Cores per Task
#SBATCH --mem=16GB                                # Requested Memory
#SBATCH -t 2-00:00:00
#SBATCH -p cpu-preempt,cpu                                    # Partition
#SBATCH -o slurm-ana-%j.out  # %j = job ID
#SBATCH --job-name=14_68dssp


python -u ../calc_dssp.py --top asyn_500um_init.psf --traj system_500um_noPEG_140_4to8us.dcd --stride 1 --start 50000 --stop -1 --hout helicity_6to8us.dat --bout beta_6to8us.dat
