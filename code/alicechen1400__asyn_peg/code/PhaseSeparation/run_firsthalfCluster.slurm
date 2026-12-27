#!/bin/bash
#SBATCH -c 40                                     # Number of Cores per Task
#SBATCH --mem=16GB                                # Requested Memory
#SBATCH -t 2-00:00:00
#SBATCH -p cpu-preempt,cpu                                    # Partition
#SBATCH -o slurm-ana-%j.out  # %j = job ID
#SBATCH --job-name=140_clus


python -u ../cluster_centering_density_detail.py --top asyn_500um_init.psf --traj system_500um_noPEG_140_first4us.dcd --stride 1 --o_dat cluster_general_0to4us.dat --output-size-dist cluster_detail_0to4us.dat 
