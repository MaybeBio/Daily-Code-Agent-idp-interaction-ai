#!/bin/bash
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=60GB
#SBATCH --partition=akundaje,owners
module load cuda/11.2.0 
module load cudnn/8.1.1.33
module load system pango
module load system cairo

python interpretation_differential_shap.py -lt $1 -tn $2 -et1 $3 -si1 $4 -et2 $5 -si2 $6 -fn $7
