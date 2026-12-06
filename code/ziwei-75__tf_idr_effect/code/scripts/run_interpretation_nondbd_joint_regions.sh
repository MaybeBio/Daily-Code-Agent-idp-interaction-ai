#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=128GB
#SBATCH --partition=akundaje,owners
module load cuda/11.2.0
module load cudnn/8.1.1.33
module load system pango
module load system cairo

python interpretation_nondbd_joint_regions.py  --tf $1 --fold_number $2