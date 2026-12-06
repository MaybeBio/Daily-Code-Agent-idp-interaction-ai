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

python promoter_lib_model_shap_on_joint_regions.py -lt $1 -tn $2 -et $3 -si $4 -fn $5
