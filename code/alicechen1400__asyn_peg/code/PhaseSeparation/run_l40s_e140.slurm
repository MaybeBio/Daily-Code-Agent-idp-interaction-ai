#!/bin/bash
#SBATCH -c 1                                      # Number of Cores per Task
#SBATCH --mem=16GB                                # Requested Memory
#SBATCH -t 14-00:00:00
#SBATCH -p gpupod-l40s                                       # Partition
#SBATCH -q gpu-quota-16
#SBATCH -G 1                                      # Number of GPUs
#SBATCH -o slurm-%j.out  # %j = job ID
#SBATCH --mail-type=FAIL
#SBATCH --job-name=140_500
  
python -u ../run4us.py -c asyn_500um_4us.pdb -p asyn_500um_init.psf -o system_500um_noPEG_130_4to8us -e NVT -b 69.0 -t 298.0 -s 150.0
