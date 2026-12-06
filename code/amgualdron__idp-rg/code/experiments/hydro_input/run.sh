#!/bin/bash
# The released network with mean hydropathy in place of SHD as an input: seeds 42-46 on the validation, length and sticky
# splits, to compare with the `reference` rows of results/ablations.csv. Never scores the test split.
#     bash experiments/hydro_input/run.sh FRAMES.npy
cd "$(dirname "$0")/../.."
INPUTS=log_seq_length,scd_pos,scd_neg,mean_hydro,contact_energy,fcr,patch_neg,patch_neu,frac_sticky
for split in standard length sticky; do for seed in 42 43 44 45 46; do echo "$split $seed"; done; done |
  xargs -P 4 -L 1 bash -c \
  'python -m idprg train --split $0 --seed $1 --inputs '$INPUTS' --frames '"$1"' --out experiments/hydro_input/runs/$0_$1 > experiments/hydro_input/runs/$0_$1.log 2>&1'
