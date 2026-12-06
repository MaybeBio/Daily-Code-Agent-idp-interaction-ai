

This page documents `experiments/starling/`, the repository's external baseline against **STARLING 2.0.2** — a generative diffusion model that produces residue–residue distance maps and, through them, full R_g distributions. Unlike the SAXS benchmark, which constrains only the mean, STARLING is the one external method that can be compared distribution-to-distribution against this repository's HPS1-trained network. The comparison is deliberately asymmetric in one respect: STARLING was trained on Mpipi-GG simulations, this repo's predictors on HPS1 MD, so force-field identity is a first-class variable throughout the analysis. All outputs land in `runs/starling/`, which is the one tracked directory under `runs/`.

Sources: [README.md](experiments/starling/README.md#L1-L6), [run_starling.py](experiments/starling/run_starling.py#L1-L8)

## Scope: A Distribution-Level, Force-Field-Aware Baseline

The experiment answers three questions. First, does STARLING reproduce its own training force field (Mpipi-GG) — a sanity check on the sampling configuration. Second, how far do the two force-field families (Mpipi-GG, HPS1) sit from SAXS experiment — establishing that *any* simulator-level discrepancy predates both predictors. Third, how well each predictor captures distribution **shape** (width, asymmetry) once size is normalized away, including whether the shape agreement is sequence-specific or simply the shared shape of disordered chains. The pipeline reads `data/benchmark.csv` for sequences and HPS1 trajectories, and `data/benchmark_methods.csv` for the Mpipi-GG reference means; it never touches `model/` training or `results/` regeneration.

| Reference | Type | What it provides | Trained on |
|---|---|---|---|
| SAXS experiment | measurement | mean R_g only | — |
| HPS1 MD | simulation trajectories | full R_g distributions | — |
| Mpipi-GG MD | simulation means | mean R_g per protein (`benchmark_methods.csv`) | — |
| STARLING 2.0.2 | generative model (this experiment) | 2000 independent R_g samples per protein | Mpipi-GG |
| This repo's network (`model/network.eqx`) | analytic distribution | exact quantile curves | HPS1 MD |

Sources: [README.md](experiments/starling/README.md#L1-L6), [run_starling.py](experiments/starling/run_starling.py#L109-L118), [benchmark_methods.csv](data/benchmark_methods.csv#L1-L2)

## Pipeline Architecture

Three scripts form a directed pipeline across **two conda environments**. `run_starling.py` runs in the dedicated `starling` environment (torch 2.6.0+cu124, `idptools-starling==2.0.2`, with `psutil` pinned because STARLING's CLI imports it undeclared). The scoring scripts then consume the samples: `plot_vs_hps1.py` works in the `starling` env, while `score_shape.py` runs in the repository's `idp-proteome` environment because it imports `idprg` and evaluates the released network's two-exponent quantiles.

```mermaid
flowchart LR
    subgraph inputs["Inputs (data/)"]
        BC["benchmark.csv<br/>sequences + SAXS + HPS1 means<br/>+ trajectories column"]
        BM["benchmark_methods.csv<br/>mpipi_gg_rg_nm"]
        TRJ["runs/adopt/traj/<br/>HPS1 pooled timeseries"]
    end
    subgraph starlingenv["conda env: starling"]
        RS["run_starling.py<br/>STARLING 2.0.2 sampling"]
        PV["plot_vs_hps1.py<br/>histogram overlays"]
    end
    subgraph run["runs/starling/benchmark/ (git-tracked)"]
        NPZ["samples/*.npz<br/>rg_nm, bad_frame, meta"]
        SUM["summary.csv / histograms.csv<br/>rg_samples.npz / run_config.json"]
    end
    subgraph idp["conda env: idp-proteome"]
        SS["score_shape.py<br/>network vs STARLING vs HPS1"]
    end
    OUT["shape_w1.png / .csv / .txt<br/>vs_hps1.png / .csv"]
    BC --> RS
    BM --> RS
    RS --> NPZ --> SUM
    NPZ --> PV
    TRJ --> PV
    BC --> SS
    TRJ --> SS
    SUM --> SS
    PV --> OUT
    SS --> OUT
```

The env separation is a correctness measure, not convenience: STARLING pulls in its own torch/numpy/metapredict versions that would conflict with the JAX-based `idprg` stack.

Sources: [environment.yml](experiments/starling/environment.yml#L1-L14), [run_starling.py](experiments/starling/run_starling.py#L254-L262), [score_shape.py](experiments/starling/score_shape.py#L28-L45), [plot_vs_hps1.py](experiments/starling/plot_vs_hps1.py#L61-L77)

## The Sampling Runner: Interface and Artifacts

`run_starling.py` exposes a defensive CLI. Defaults (2000 conformations, 45 DDIM steps, 150 mM, seed 2026, batch 25) encode the calibration work documented below. Input validation rejects non-standard residues before STARLING can *silently delete them*, rejects names unusable as filenames, and rejects duplicates.

| Flag | Default | Purpose |
|---|---|---|
| `--input` | `data/benchmark.csv` | protein table (columns `name`, `sequence`) |
| `--out` | `runs/starling/benchmark` | output directory; one settings-set per directory |
| `--conformations` | 2000 | independent samples per protein |
| `--steps` | 45 | DDIM denoising steps, hard-capped at 333 |
| `--sampler` | `ddim` | or `ddpm` (always full schedule) |
| `--batch-size` | 25 | halved automatically on GPU out-of-memory |
| `--ionic-strength` | 150 mM | only 20 / 150 / 300 accepted (STARLING's training grid) |
| `--plain` | off | disables float16 denoiser + `torch.compile` |
| `--names` / `--limit` | — | subset selection |
| `--save-ensembles` | off | keep distance maps (~6 GB, N² compression time) |
| `--dry-run` | off | validate input and print the plan without touching the GPU |

Every input protein gets exactly one row in `summary.csv` with status `ok`, `too_long` (never sampled: over STARLING's length limit), `failed`, or `pending` (unreached). Artifacts: per-protein `samples/<name>.npz` (`rg_nm`, `bad_frame`, JSON meta with seed/batch/seconds/GPU peak), aggregated `rg_samples.npz`, Freedman–Diaconis-binned `histograms.csv`, and `run_config.json` recording versions, GPU, and weight digests.

Sources: [run_starling.py](experiments/starling/run_starling.py#L60-L90), [run_starling.py](experiments/starling/run_starling.py#L14-L26), [run_starling.py](experiments/starling/run_starling.py#L227-L251)

## Reproducibility Engineering

The runner treats reproducibility as an architectural constraint rather than a hope. Each protein's seed is `SHA-256("--seed" : name)`, so results are **independent of processing order** — unlike Python's `hash()` — and rerunning in a new process yielded bit-identical R_g. Writes are atomic (temp file + `os.replace`), a run interrupted mid-protein resumes cleanly, and a run with *different* settings refuses to mix into an existing directory by diffing `SAME_RUN_KEYS` in `run_config.json`. Because checkpoints are pickles, the two STARLING release files are SHA-256-verified against the GitHub release digests **before** loading. A finished result whose stored sequence or conformation count disagrees with the current input is treated as an error, not silently redone. Finally, STARLING's own R_g is cross-checked against `sqrt(Σd²ᵢⱼ / 2N²)` recomputed in float64 from the distance maps, guarding against upstream unit or definition drift.

Sources: [run_starling.py](experiments/starling/run_starling.py#L121-L131), [run_starling.py](experiments/starling/run_starling.py#L142-L168), [run_starling.py](experiments/starling/run_starling.py#L176-L208), [README.md](experiments/starling/README.md#L218-L225)

## Guarding Against STARLING 2.0.2 Defects

Three upstream defects are fenced off in code. **First, the DDIM schedule breaks silently at ≥334 steps**: the schedule becomes `range(0, 999, 1000//steps) + 1` and starts including t = 999, where ᾱ = 2.4e-10 and the clean-sample estimate is amplified 64,000× — Tau_ht23's mean jumped from 6.7 to 9.2 nm with no error raised, and STARLING's impossible-distance check flagged only 2–6 of 500 conformations. The script hard-caps `--steps` at 333. **Second, STARLING 2.0.2 samples in training mode**, where `SequenceEncoder.forward` zeroes the ionic-strength embedding for a random 20% of calls — a fifth of batches would ignore the salt. The script calls `.eval()` on both models. **Third, decoding must stay in float32**: squared distances overflow float16, so autocast is disabled around `encoder.decode` while the denoiser keeps fp16.

> [!TIP]
> Any STARLING number produced with a plain `starling.generate()` on v2.0.2 away from 150 mM carries the training-mode salt bias — Tau_ht23 shifted 0.12 nm at 20 mM while the three test proteins at 150 mM stayed within sampling error. Treat third-party STARLING results at non-150 mM conditions with suspicion.

Sources: [run_starling.py](experiments/starling/run_starling.py#L49-L57), [run_starling.py](experiments/starling/run_starling.py#L88-L90), [run_starling.py](experiments/starling/run_starling.py#L306-L326), [README.md](experiments/starling/README.md#L201-L217)

## Calibrated Design Choices: 2000 Samples, 45 Steps

Both headline defaults were measured, not assumed. **Why 2000 conformations:** STARLING's samples are independent (each starts from its own noise), so the correct count to match is HPS1's *independent* sample count, not its frame count. Across the 122 benchmark trajectories, R_g has an integrated autocorrelation time of ~2 frames (Geyer initial-positive-sequence), leaving a median of 2065 independent samples per protein — so 2000 matches the median. At that count, the expected error of the mean is 0.45% for STARLING versus 0.44% for HPS1's 2065 independent samples: a comparison at equal statistical footing. **Why 45 steps:** SDs from step counts of 45 and up (except the anomalous 50) stay within HPS1's own sampling error (1.6%), and 45 is the cheapest such setting. Accuracy does not improve monotonically with steps because the schedule spacing is `1000 // steps`, so the requested count shifts where the schedule begins; a DDPM full-schedule cross-check confirmed consistency for every working step count from 30 up.

| Choice | Measured basis | Cost sensitivity |
|---|---|---|
| 2000 conformations | HPS1 n_eff median 2065 (τ ≈ 2 frames) | 1500 → +8% noise, 1.75 h; 1000 → +23% noise, 1.2 h |
| 45 DDIM steps | SD within HPS1's 1.6% sampling error of the 200-step reference | 2.7 h at 30 steps (too narrow) → 3.7 h at 45 → 14 h at 200 |
| Salt 150 mM | matches HPS1 simulations; STARLING trained at 20/150/300 only | off-grid values rejected |

Sources: [README.md](experiments/starling/README.md#L38-L65), [README.md](experiments/starling/README.md#L67-L93), [score_shape.py](experiments/starling/score_shape.py#L49-L61)

## Size Benchmark: STARLING Against Three References

The full run finished at the default settings: **121 proteins** (Tau_ht40 is over STARLING's 380-residue limit and recorded as `too_long`), 2000 conformations each, 2 h 15 min, no failures and no conformation flagged by STARLING's distance check.

| Mean R_g, 121 proteins | MAE (nm) | bias (nm) | MAE (%) | Pearson r |
|---|---:|---:|---:|---:|
| STARLING vs Mpipi-GG | 0.053 | −0.043 | 1.6 | 0.999 |
| STARLING vs SAXS | 0.327 | +0.173 | 9.7 | 0.940 |
| Mpipi-GG vs SAXS | 0.342 | +0.216 | 9.9 | 0.941 |
| HPS1 vs SAXS | 0.385 | +0.193 | 12.6 | 0.884 |

The reading is precise: STARLING reproduces its training force field to 6% worst-case per protein, and its SAXS error (9.7%) is *indistinguishable from Mpipi-GG's own* (9.9%) — the residual gap to experiment is force-field-level and predates both predictors. The six-protein `check_hps1` run makes the force-field separation concrete: STARLING's size **follows Mpipi-GG, not HPS1**, as it must for a Mpipi-GG-trained model (e.g., P1_100: +6.8% vs HPS1 but −0.3% vs Mpipi-GG; Tau_ht23: +14.0% vs HPS1, −2.2% vs Mpipi-GG). Those histograms are therefore properly used as Mpipi-GG-like distributions.

![STARLING vs HPS1 R_g histograms](https://github.com/amgualdron/idp-rg/blob/main/runs/starling/check_hps1_fast/vs_hps1.png?raw=true)

Sources: [README.md](experiments/starling/README.md#L8-L22), [README.md](experiments/starling/README.md#L137-L166), [README.md](experiments/starling/README.md#L201-L204), [summary.csv](runs/starling/benchmark/summary.csv#L1-L30)

## Shape Study: Methodology

`score_shape.py` answers the question the means cannot: given size is normalized away, does each predictor capture the *distribution*? Each R_g set is divided by its own mean and compared with **Wasserstein-1 on quantile functions**, scaled ×100 so W1 reads as a percentage of ⟨R_g⟩. Three methodological controls distinguish this from a naive distance table:

- **Noise floors by calibration.** The W1 that sampling alone produces when both distributions are identical is estimated by bootstrap drawing from the network's shape (2000 draws for STARLING, n_w1 for HPS1). n_eff from R_g autocorrelation *overstates* W1 noise, so it is calibrated once: n_w1 = n_eff / c², with c = 0.74 the median split-half ratio over all proteins.
- **Equal-noise comparison.** The network is an exact curve while STARLING is 2000 samples, so raw W1 to HPS1 flatters the network. `w1_net2000_hps1` averages W1 over 20 draws of 2000 samples from the network for a like-for-like comparison.
- **Shared-shape baseline.** One reference shape per protein — the mean quantile function of the *other families'* HPS1 shapes — measures whether a predictor carries sequence-specific shape information or merely reproduces the generic disordered-chain profile. Uncertainty comes from a family-level bootstrap (resampling whole protein families, 5000×), since variants of one protein are not independent.

Sources: [score_shape.py](experiments/starling/score_shape.py#L1-L27), [score_shape.py](experiments/starling/score_shape.py#L49-L114), [score_shape.py](experiments/starling/score_shape.py#L227-L245)

## Shape Results: What the Comparison Shows

| 121 proteins, shape W1 (% of ⟨R_g⟩) | median | 95% family-bootstrap CI | 90th pct | noise floor |
|---|---:|---:|---:|---:|
| network vs HPS1 (exact curve) | 0.51 | 0.49–0.55 | 1.11 | 0.31 |
| network as 2000 samples vs HPS1 | 0.66 | | 1.16 | 0.53 |
| network vs STARLING | 0.92 | 0.70–1.06 | 1.61 | 0.42 |
| STARLING vs HPS1 | 1.05 | 0.74–1.27 | 1.80 | 0.53 |
| one shared shape vs HPS1 | 0.56 | 0.48–1.02 | 1.92 | 0.31 |

Four findings structure the interpretation. **(1) Compare at equal noise**: as 2000 samples, the network is closer to HPS1 on 82/121 proteins; the exact curve's 101/121 overstates the gap. **(2) Most benchmark proteins share nearly one shape**: the pooled cross-family shape matches the network at the median — this is why shape agreement here is explicitly called *weak evidence* of sequence-specific accuracy. Among the 66 proteins measurably away from the shared shape, the network wins on 53 (51 at equal noise) and STARLING on 42. **(3) STARLING tracks protein-to-protein shape variation less well**: Spearman correlation with HPS1 for N ≥ 30 is 0.74 (network) vs 0.38 (STARLING) for coefficient of variation, 0.63 vs 0.21 for skewness. **(4) The force field is part of the gap**: STARLING-vs-HPS1 W1 grows from 0.72 to 1.43 as the size offset between force fields grows past 20%, while the network stays near 0.5 — separating force field from model error would require Mpipi-GG distributions. Genuine misses exist on both sides: p27_v78 and p27_v56 have stationary, unusually narrow HPS1 trajectories that both predictors overshoot.

![Shape W1 four-panel comparison](https://github.com/amgualdron/idp-rg/blob/main/runs/starling/benchmark/shape_w1.png?raw=true)

> [!TIP]
> The equal-noise control is the analytic core of this study: any comparison of a sample-based generative model against an exact analytic curve without resampling the curve inherits a systematic bias of roughly the network-vs-STARLING floor (0.92% vs the calibrated 0.42% floor).

Sources: [README.md](experiments/starling/README.md#L168-L198), [score_shape.py](experiments/starling/score_shape.py#L117-L166)

## Performance and Resource Profile

The denoiser is 92% of sampling time; decoding is 8 ms per conformation and everything else under 1 ms. Two GPU optimizations are on by default — float16 denoiser autocast and `torch.compile` in `mode="default"` (not `reduce-overhead`, whose CUDA graphs leave the whole process unusable after an OOM error, defeating the retry logic). Neither shifts distributions meaningfully: with identical noise, the fast pipeline matches plain 45-step sampling to W1 ≈ 0.002 nm on Tau_ht23.

| 45 steps, 2000 conformations | ms/conformation (N = 120–352) | full set |
|---|---|---|
| plain | 54–64 | 3.7 h |
| float16 denoiser | 40–52 | 2.8 h |
| float16 + `torch.compile` | 34–42 | **2.3 h** |

Rejected alternatives were measured too: PLMS (20–50 steps) moved means up to 5.5% and SDs up to 13%; batch 50 gained ~6% with less GPU headroom; the DDPM sampler cost 1.1–1.4 s per conformation and OOM'd at batch 25. Total footprint on the RTX 3060 Ti (8 GB): 5.5 GB GPU memory, one CPU core, 5.1 GiB peak RAM, ~0.4 kWh, sampling cost `27.5 + 0.043·N` ms per conformation.

Sources: [README.md](experiments/starling/README.md#L95-L121), [README.md](experiments/starling/README.md#L123-L135), [run_starling.py](experiments/starling/run_starling.py#L310-L326)

## Operating the Experiment

The operational sequence is linear, resumable at each stage, and designed so partial progress is always valid on disk:

```mermaid
flowchart TD
    A["mamba env create -f experiments/starling/environment.yml"] --> B["--dry-run:<br/>validate input, print plan, no GPU"]
    B --> C["run_starling.py --out runs/starling/benchmark<br/>(first run: 1.9 GB weights, SHA-256 verified)"]
    C --> D{"interrupted?"}
    D -- yes --> C2["rerun same command:<br/>skips finished proteins"] --> E
    D -- no --> E["summary.csv / histograms.csv / rg_samples.npz"]
    E --> F["plot_vs_hps1.py <run-dir><br/>per-protein histograms vs HPS1"]
    E --> G["score_shape.py <run-dir><br/>(idp-proteome env) network vs STARLING vs HPS1"]
    F --> H["vs_hps1.png / .csv"]
    G --> I["shape_w1.png / .csv / .txt"]
```

Different settings require a different `--out`; the runner refuses to merge them. An OOM halves the batch size automatically and records the effective size per protein in `summary.csv`, so the on-disk record always reflects what actually ran.

Sources: [README.md](experiments/starling/README.md#L23-L36), [run_starling.py](experiments/starling/run_starling.py#L329-L355), [plot_vs_hps1.py](experiments/starling/plot_vs_hps1.py#L1-L14), [score_shape.py](experiments/starling/score_shape.py#L4-L5)

## Interpretation Limits

Five boundaries delimit what these numbers can claim. SAXS provides only a mean, so it cannot test the histograms — distribution claims rest on HPS1. Salt is fixed at 150 mM for every protein rather than each experiment's own condition, a deliberate match to the HPS1 simulations. stath_NTD (N = 15) sits below the network's stated minimum of 20 and is drawn open in the figure. The 15-residue proteins are STARLING's least certain territory despite running without complaint. And since the run read an older copy of `benchmark.csv` with identical names, sequences, and reference values, its results apply unchanged to the current table — but any future edit to benchmark sequences invalidates the stored per-protein results by design (`finished()` refuses mismatches rather than overwriting).

Sources: [README.md](experiments/starling/README.md#L211-L227), [score_shape.py](experiments/starling/score_shape.py#L45), [run_starling.py](experiments/starling/run_starling.py#L176-L186)

## Related Pages

- For how the experimental means and HPS1 trajectories were assembled: [SAXS Experimental Benchmark](22-saxs-experimental-benchmark)
- For how the other external predictors (ALBATROSS, IDPGAN, AFRC, CALVADOCS) are compared on means only: [Alternative Predictor Landscape](24-alternative-predictor-landscape)
- For the quantile machinery `score_shape.py` imports from `idprg.distribution`: [Quadrature, Moments and Quantile Computation](7-quadrature-moments-and-quantile-computation)
- For the network being scored: [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law)
- For the W1 and moment conventions used throughout: [Evaluation Metrics Reference](17-evaluation-metrics-reference)
- For why `runs/starling/` is tracked while the rest of `runs/` is not: [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics)