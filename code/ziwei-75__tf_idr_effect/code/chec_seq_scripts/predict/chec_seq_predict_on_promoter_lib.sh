#!/bin/bash
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH -G 1
#SBATCH --mem=256GB
#SBATCH --partition=akundaje,owners,gpu

module load cuda/11.2.0 
module load cudnn/8.1.1.33
module load system pango
module load system cairo

python run_chec_seq_prediction_on_promoter_lib.py $1 $2 $3

