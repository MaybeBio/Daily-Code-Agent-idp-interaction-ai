# ResponseNet

Code, trained models and data for the paper "Predicting and Explaining How Disordered Proteins Respond to Temperature with a Physics-Structured Sequence Model" (Taseef Rahman, ISMB/ECCB 2027 submission).

ResponseNet predicts how the size of an intrinsically disordered protein changes with temperature from its sequence alone. It outputs a temperature curve of chain size, whose slope is the fixed-solvent susceptibility, together with two solvation terms, so that every prediction splits into physically defined contributions that sum to the temperature response.

## Layout

Data and models keep the folder layout of the project, so setting `BENDER_MT_ROOT` to the root of this repository lets every script find its inputs without edits.

| Path | Contents |
|---|---|
| `code/ml_stage2/` | ResponseNet (`model.py`, `train.py`), dataset and split builders, baselines (`benchmarks.py`, `esm_baseline.py`), interpretation (`interpret.py`, `residue_attribution.py`), predictions for the measured constructs (`predict_constructs.py`), the experiment grid (`make_gaivi_ml.py`, `aggregate_gaivi.py`) and the figure scripts |
| `code/` | Descriptor baselines (`ml_stage1.py`), scoring against the measured series (`amend5_evaluate.py`, `amend5s_evaluate.py`, `amend5s_score.py`) and the figure font helper |
| `analysis/ml_stage2/` | Training labels (`labels.csv`, `labels_v2.csv` with Mpipi-GG), auxiliary targets, sequence descriptors, MMseqs2 clusters at 30% identity, summaries of every training setting, benchmark tables, attributions and the construct predictions |
| `analysis/ml_stage2/runs_gaivi/core_tie_s0` to `s4` | The five ResponseNet models trained without regions from Viruses, used for the held-out kingdom results |
| `analysis/ml_stage2/runs/main_viral_s0` to `s2` | The three models whose predictions for the measured constructs were recorded before any measured value was read (`construct_predictions.csv`, with its SHA-256 checksum) |
| `analysis/heldout_temperature/` | The list of measured temperature series from the literature census (`amendment5/series_list.csv`), the digitized measured values, the simulated slopes and the scores |
| `tools/build_release.py` | Rebuilds this release from the project folder |

## The measured series

The comparison with experiment uses every series in `analysis/heldout_temperature/amendment5/series_list.csv` that has a measured temperature series and is independent of the calibration. This list came from a census of 107 temperature series in 26 papers. It was fixed before any series was digitized or simulated, and it kept the elastin-like chains that were expected to fail. Eighteen of its 24 primary and secondary series enter the paper, because four p53 variants were measured at a single temperature, one prothymosin α series shares its protein and labels with a calibration construct, and one elastin-like series reflects self-association rather than a single chain. Measured values were read from tables or digitized from figures of the cited papers, and each row of `measured_series.csv` names its source.

## Running

Training and prediction need PyTorch, NumPy, pandas, SciPy and scikit-learn, and the figure scripts need matplotlib and mdtraj. Set the root and the CALVADOS-2 residue table, which is distributed with CALVADOS (https://github.com/KULL-Centre/CALVADOS), then train one setting, for example the held-out kingdom model.

```bash
export BENDER_MT_ROOT=$(pwd)
export ML2_RESIDUES=/path/to/residues_CALVADOS2.csv
cd code/ml_stage2
python train.py --tag my_viral --split viral --epochs 40
```

`python train.py --help` lists every option used in the paper, including the free-slope ablation (`--free-chi`), label budgets (`--frac`), held-out temperatures (`--train-temps`) and held-out force fields (`--split ffout`). The scoring scripts in `code/` import helper modules from the BENDER-MT pipeline, which are public at https://github.com/Sabian98/conformational-susceptibility.

## Sources

The training labels derive from the BENDER coarse-grained ensembles (https://github.com/Sabian98/BENDER) and their calibrated temperature response (https://github.com/Sabian98/conformational-susceptibility). Renders were made with UCSF ChimeraX.

## License

MIT, see `LICENSE`.
