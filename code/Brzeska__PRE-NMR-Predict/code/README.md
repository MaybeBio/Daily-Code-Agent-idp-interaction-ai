# PRE-NMR Predict

Can a protein language model predict paramagnetic relaxation enhancement (PRE) NMR profiles of intrinsically disordered proteins (IDPs)?

This repo converts published PRE data for seven IDPs to $\langle r^{-6} \rangle$, extracts ESM-2 (650M) attention maps and residue embeddings, and fits regularized linear models under leave-one-protein-out cross-validation. The setup follows the attention-map contact prediction of Rao et al. (2020), with the PRE-derived $\ln\langle r^{-6} \rangle$ in place of a binary contact map. `positive_control_rao/` runs Rao et al.'s contact-prediction task through the same pipeline, to check it end to end.

## Layout

```
Data/
  sequences.fasta          constructs for OPN, FUS, Sic1, aSyn, A2, ACTR, drkN
  Tesei2021/               PRE data and metadata (OPN, FUS, Sic1, A2: Gamma2 rates; aSyn: Ipara/Idia)
  Robustelli2018/          Ipara/Idia ratios for aSyn, ACTR, drkN; raw/ holds the original .dat files
  Schnapka2025/            cross-check of the aSyn and ACTR values
  Converted/               <r^-6> long table, conversion parameters, site x residue matrices
  Homology/                pairwise Needleman-Wunsch alignments
  Features/                ESM-2 outputs (not tracked; regenerate below)
scripts/                   pipeline; each script's docstring documents its method and options
results/                   cross-validation outputs
positive_control_rao/      Rao et al. contact prediction through the same pipeline (see its README)
docs/PRE_conversion.html   methods record for the PRE -> <r^-6> conversion
Proteins.png               which proteins have PRE data in which source
```

## Setup

```
pip install numpy pandas scipy scikit-learn torch fair-esm biopython
```

The ESM-2 650M weights are downloaded to `~/.cache/torch/hub/checkpoints` on first use.

## Reproduce

Run from the repo root, in this order:

```
python scripts/convert_pre_to_r6.py          # PRE -> Data/Converted/pre_r6_long.csv, parameters.csv
python scripts/export_r6_matrices.py         # -> Data/Converted/matrices/{r6,ln_r6}/
python scripts/needleman_wunsch.py           # homology check -> Data/Homology/

python scripts/esm_features.py               # APC attention maps, final-layer embeddings -> Data/Features/esm2_650M/
python scripts/esm_attention_variants.py     # sym / dirapc / raw attention variants
python scripts/esm_layer_embeddings.py       # embeddings from every layer

python scripts/regression.py --min-sep 0                      # -> results/regression/
python scripts/regression.py                                  # -> results/regression_minsep6/
python scripts/regression.py --offset-level site --min-sep 0  # -> results/regression_site_offsets/
python scripts/regression_features.py --set primary           # -> results/regression_features_minsep6/
python scripts/regression_features.py --set identity          # -> results/regression_identity_minsep6/
python scripts/regression_features.py --set attention         # -> results/regression_attention_variants_minsep6/
python scripts/regression_features.py --set window            # -> results/regression_window_minsep6/
python scripts/noise_ceiling.py                               # -> results/noise_ceiling.csv
```

`regression_features.py` first checks that it reproduces `results/regression_minsep6/` and stops if it does not.

## Data sources

- Tesei et al. 2021, *PNAS*: PRE data and constructs for OPN, FUS, Sic1, aSyn, A2.
- Robustelli, Piana & Shaw 2018, *PNAS* (a99SB-disp): aSyn, ACTR and drkN ratios, from [paulrobustelli/Borthakur_MaxEnt_IDPs_2024](https://github.com/paulrobustelli/Borthakur_MaxEnt_IDPs_2024). The original experiments are cited in `Data/Robustelli2018/metadata.csv`.
- Schnapka, Morozova, Sen & Bonomi, "Atomic resolution ensembles of intrinsically disordered and multi-domain proteins with AlphaFold", bioRxiv [10.1101/2025.06.18.660298](https://doi.org/10.1101/2025.06.18.660298); *Nat. Commun.* 2026: ACTR and drkN constructs, and the cross-check values.

## References

- Tesei et al. 2021, *PLOS Comput. Biol.* (DEER-PREdict).
- Rao, Meier, Sercu, Ovchinnikov & Rives 2020, "Transformer protein language models are unsupervised structure learners".
- Lin et al. 2023, *Science* (ESM-2).
