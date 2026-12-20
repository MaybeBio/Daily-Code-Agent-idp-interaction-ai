# Results

Matched protocol: BENDER sequences ≤256 aa (9,931), cluster split 80/10/10 of the non-viral
sequences (7,441 / 737 / 738), seeds 42, 67 and 93, and an out-of-distribution test set of
1,015 viral sequences. Split names in the files are `bender_test` (in-distribution test) and
`ood_viruses` (viral test). Every number in the paper traces to a file here, and the scripts in
`../figures/` draw every figure from these files.

| Folder | Contents |
|---|---|
| `summary/all_results.csv` | R² per arm × seed × split, 15 arms × 3 seeds |
| `summary/es_ratios_vs_kestrel.csv` | ES = viral R² / KESTREL viral R² (ratio of seed means) |
| `summary/summary.txt` | readable summary: selected learning rates, mean ± s.e., paired comparisons |
| `paired_bootstrap/bootstrap_<b>_minus_<a>_ood.csv` | viral R²(b) − R²(a) with 95% intervals (2,000 paired resamples of the 1,015 viral sequences, resampling seed 0, per-seed differences averaged over the three seeds). Table J.1 |
| `arms/<arm>/results_<arm>_s<seed>.csv` | R² for that seed, both test splits |
| `arms/<arm>/preds_<arm>_s<seed>_<split>.csv` | per-sequence predictions: `sequence`, `kingdom`, `<target>_true`, `<target>_pred` |
| `lr_selection/lr_sweep*.csv` | seed-42 validation loss for each candidate learning rate (arms A, B, K) |
| `lr_selection/candidates/<arm>_lr<x>/` | the seed-42 run for each candidate (`val.json` = best smoothed validation loss) |
| `probe_analyses/logp_baseline.csv` | targets predicted from log p, length, both, or the frozen embedding (Appendix D, Figure 3a) |
| `probe_analyses/logp_per_sequence.csv` | strided pseudo-log-likelihood of every sequence under IDP-ESM2-8M |
| `probe_analyses/charge_decoding.csv` | FCR, NCPR, \|NCPR\|, κ, SCD and SHD decoded from the representations (Figure 3b, Appendix E) |
| `probe_analyses/charge_from_logp.csv` | the same descriptors predicted from log p and length (Figure 3a) |
| `probe_analyses/descriptor_baseline.csv` | targets from hand-crafted descriptors (composition and length, then FCR, NCPR, \|NCPR\| and hydropathy, then κ, SCD and SHD) with ridge and boosted trees (Table 1, Appendix D) |
| `probe_analyses/mi_estimates.csv`, `mi_summary.csv` | KSG and MINE estimates of I(T; Y \| log p) for IDP-ESM2-8M on the viral set, per MINE seed and summarised, with both chain-rule terms and the KSG value before clipping (`code/mi_estimates.py`). Table L.1 |
| `probe_analyses/integrated_gradients_per_sequence.csv` | integrated gradients of the ν output per viral sequence for KESTREL and the IDP-ESM2-8M shallow probe (`charged_attribution_ratio` = mean attribution of R, K, D, E over that of uncharged residues). From single seed-42 models that precede the matched protocol (KESTREL's original pipeline, our initial shallow probe). Appendix E |
| `network/` | contact-network targets (global efficiency, fragmentation index, average clustering, transitivity, degree assortativity) for arms K, N, O, G and H on the same data, split and seeds, in the same layout (`summary/`, `paired_bootstrap/`, `arms/<arm>/`). Table H.1 |

## Arms

| Arm | Configuration | Platform |
|---|---|---|
| `A_scratch` | ESM2-8M architecture, random init, trained end-to-end | CUDA GPU |
| `B_evo_ft` | IDP-ESM2-8M, fine-tuned end-to-end | CUDA GPU |
| `C_frozen_deep` | IDP-ESM2-8M frozen, deep probe | CUDA GPU |
| `D_frozen_random` | ESM2-8M random weights frozen, deep probe | Apple silicon |
| `E_frozen_shallow` | IDP-ESM2-8M frozen, shallow probe | Apple silicon |
| `F_random_shallow` | ESM2-8M random weights frozen, shallow probe | Apple silicon |
| `G_seqdance_deep` | SeqDance-35M frozen, deep probe | CUDA GPU |
| `H_seqdance_shallow` | SeqDance-35M frozen, shallow probe | CUDA GPU |
| `I_prott5_deep` | ProtT5-XL encoder frozen, deep probe | CUDA GPU |
| `J_prott5_shallow` | ProtT5-XL encoder frozen, shallow probe | CUDA GPU |
| `K_kestrel` | KESTREL, supervised reference (ES denominator) | CUDA GPU |
| `L_geograph_deep` | GeoGraph frozen, deep probe | Apple silicon |
| `M_geograph_shallow` | GeoGraph frozen, shallow probe | Apple silicon |
| `N_idp150_deep` | IDP-ESM2-150M frozen, deep probe | Apple silicon |
| `O_idp150_shallow` | IDP-ESM2-150M frozen, shallow probe | Apple silicon |

CUDA GPU = one NVIDIA GeForce GTX 1080 Ti (11 GB) per run with PyTorch 2.5.1 (CUDA 12.1) and
transformers 4.57.6. Apple silicon = MPS backend with PyTorch 2.14 and transformers 5.17.
The contact-network runs in `network/` were all run on the CUDA GPUs.
