

The released network is not fitted to summary statistics — it is fitted directly to molecular-dynamics *frames*. This page documents the training machinery in `idprg/network.py` and the `idprg train` command: the per-frame likelihood objective, the AdamW optimization loop, the initialization inherited from per-protein maximum-likelihood fits, the stochastic frame-subsampling scheme, and the artifacts that make retraining bit-for-bit reproducible. The architecture itself (MLP layout, amplitude law) is covered in [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law); the per-protein fits that seed training are detailed in [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits).

The defining design choice is the loss. Training uses **only** the mean negative log-likelihood per MD frame — "No other terms" — so the network learns the calibrated shape of P(R_g) rather than matching moments. This is why distributional metrics like W₁ and skewness come out well without ever appearing in the objective.

Sources: [MODEL.md](MODEL.md#L56-L62), [network.py](idprg/network.py#L87-L126)

## The Objective: Per-Frame Likelihood of the Two-Exponent Density

The training loss evaluates the differentiable density at logged frame values. For a batch of proteins with sampled frames x = ln R_g, the loss is `−mean(jax_logpdf(x, lnA, lnSm, u))`, where the three distribution parameters come from the network's forward pass and the mean runs over every sampled frame of every protein in the batch. Because the density is normalized inside the loss — the normalizer ln Z is computed by trapezoid quadrature over t = ln s on a 4,001-point grid spanning [−3, 2] — each frame's log-density is a proper density value in nm⁻¹, and the objective integrates to 1 within 2·10⁻¹³. Float64 arithmetic is enabled at import time in `distribution.py`, since the optimizer gradients of exp/log-dominated expressions are numerically demanding.

Sources: [network.py](idprg/network.py#L105-L111), [distribution.py](idprg/distribution.py#L95-L118), [distribution.py](idprg/distribution.py#L16-L22), [MODEL.md](MODEL.md#L24-L25)

What makes this a *frame* likelihood is the data: each of the 3,223 fit proteins has 30,000 stored HPS1 R_g values, and the loss sees 1,024 of them per protein per batch, redrawn every step. The expected value of this Monte Carlo objective equals the full-data likelihood, so training converges on the same optimum as an exact fit while touching only ~3.4% of the frames per step.

> [!TIP]
> Moment-based training targets ⟨R_g⟩ and σ, which underdetermines the density — a Gaussian and a skewed two-exponent can share the same first two moments. Per-frame NLL is strictly stronger: it penalizes any density misshape at every observed R_g value, which is why the model card can afford "No other terms" in the loss.

## Anatomy of the Training Loop

`network.train()` orchestrates everything. The optimizer is an `optax.chain` of global-norm gradient clipping at 1.0 followed by AdamW with weight decay 10⁻⁴ on a cosine-decayed learning rate (10⁻³ decaying to 0 over `epochs × nb` steps, where `nb = ceil(3223/64) = 51` batches per epoch — 2,040 optimizer steps in total). The step function is JIT-compiled with `eqx.filter_jit`, and `eqx.filter_value_and_grad` differentiates the loss with respect to array leaves only, correctly excluding the static `(b_S, u_0)` offset field from gradients. Each epoch reshuffles the fit proteins with a seeded NumPy generator, slices batches of 64, and logs the running training NLL.

Sources: [network.py](idprg/network.py#L99-L122)

The following diagram traces the complete data flow from raw inputs to artifacts, with the frozen initialization block kept conceptually separate from the trained parameters:

```mermaid
flowchart TB
    subgraph IN["Training inputs"]
        PT["data/proteins.csv<br/>4,609 proteins: descriptors, split, frame_row"]
        MF["data/md_fits.csv<br/>free + law-constrained per-protein ML fits"]
        FS["MD frame store, mmap float32<br/>4743 rows x 30000 frames"]
    end
    subgraph INIT["Frozen at initialization, never trained"]
        STD["input mean / sd over fit rows"]
        OFF["b_S, u_0 = means of law-constrained fits"]
        LAW0["law c = least squares of per-protein ln A"]
        ZL["last MLP layer set to zero"]
    end
    subgraph STEP["JIT-compiled step, float64"]
        SAMP["draw 1,024 frames per protein,<br/>fresh every batch"]
        NL["ln Rg under net params via jax_logpdf"]
        LOSS["loss = mean negative log-likelihood"]
        GRAD["filter_value_and_grad"]
        ADAM["clip norm 1 + AdamW,<br/>cosine lr 1e-3 to 0, wd 1e-4"]
    end
    IN --> INIT
    INIT --> NET0["net_0 predicts exactly the<br/>population-average distribution"]
    FS --> SAMP
    NET0 --> NL
    SAMP --> NL --> LOSS --> GRAD --> ADAM
    ADAM --"2,040 steps = 51 batches x 40 epochs"--> OUT["network.eqx + network.json<br/>per_protein.csv + summary.json"]
```

Sources: [network.py](idprg/network.py#L87-L126), [cli.py](idprg/cli.py#L94-L106)

Module-level, the training path spans five files: the CLI entry point resolves tables, splits and the frame store; `network.train` owns the loop; `distribution` supplies the differentiable density; `optax` and `equinox` supply the update mechanics and JIT/grad plumbing; and `metrics` scores the evaluation split after the final epoch:

```mermaid
flowchart LR
    CLI["cli.cmd_train"] --> DATA["data.py: proteins, md_fits, frames, split"]
    CLI --> NET["network.train: Net, law_start"]
    CLI --> MET["metrics.score + summary"]
    NET --> DIST["distribution.jax_logpdf"]
    NET --> EQX["equinox: filter_jit, filter_value_and_grad"]
    EQX --> DIST
    NET --> OPT["optax: clip + AdamW + cosine decay"]
    MET --> DIST
    MET --> OUT["runs directory: eqx, json, CSVs"]
    NET --> OUT
```

Sources: [cli.py](idprg/cli.py#L94-L106), [network.py](idprg/network.py#L21-L22)

## Initialization: Frozen Constants Versus Trained Parameters

Training starts from quantities derived from the per-protein maximum-likelihood fits stored in `data/md_fits.csv`, and most of them are **frozen for life**. Input standardization uses the mean and standard deviation of the nine descriptors computed over the fit rows only, and is baked into the spec. The two offsets are means over fit proteins of the law-constrained per-protein fits: `b_S = mean(lnSm_standard − ν_F · ln N)` and `u_0 = mean(u_standard)`. The amplitude law starts from `law_start()`, a least-squares regression of the free-fit per-protein ln A on the covariates [1, ν, ν², 1/N, ⟨λ⟩, s₊]. Crucially, the MLP's last layer is zero-initialized, so at step 0 the network predicts exactly the population-average distribution (`ln S_m = b_S + ν_F ln N`, `u = u_0`, `ln A` on the law) — training then only has to learn deviations from that mean.

Sources: [network.py](idprg/network.py#L28-L48), [network.py](idprg/network.py#L77-L96), [data/md_fits.csv](data/md_fits.csv#L1), [MODEL.md](MODEL.md#L31-L38)

| Component | Origin | Frozen or trained | Stored in |
|---|---|---|---|
| Input mean/sd (9×2) | fit-row statistics of descriptors | frozen | `network.json` `input_mean`, `input_sd` |
| `b_S`, `u_0` | means of law-constrained per-protein fits | frozen (static field) | `network.json` `b_S`, `u_0` |
| `ν_F = 0.57874` | Flory fit `ln⟨R_g⟩ = −1.56603 + ν_F ln N` of training proteins | frozen | `network.json` `nu_F` |
| Law coefficients `c` (6) | least squares start, then learned with the MLP | trained | `network.json` `law` |
| MLP (268,802 params) | random init except zeroed last layer | trained | `network.eqx` |

Sources: [network.py](idprg/network.py#L25-L38), [data.py](data.py#L23), [model/network.json](model/network.json#L1-L60)

> [!TIP]
> The `law_split` argument of `network.train()` selects which `md_fits.csv` columns set the offsets: training with `--split length` seeds `b_S`/`u_0` from the `lnSm_length`/`u_length` fits, not the standard ones. `idprg fit-md` pre-computes all three columns per split (`cli.py` line 146), so every split variant trains from offsets consistent with its own fit population.

## Stochastic Frame Subsampling: 1,024 of 30,000, Redrawn Every Batch

The frame store is a memory-mapped float32 array of shape (4,743, 30,000); training loads only the fit rows (3,223 × 30,000 × 4 B ≈ 387 MB) once, indexed through the protein table's `frame_row` column. Inside the batch loop, `rng.integers(0, 30000, size=(64, 1024))` samples column indices **with replacement**, `np.take_along_axis` gathers the corresponding frames, and `np.log` converts them to the x the density expects. Over a full run each protein contributes 1,024 × 2,040 ≈ 2.09M sampled frames — about 70× its 30,000 stored values — so the Monte Carlo estimator revisits every frame many times without ever materializing a 30,000-point likelihood in a single step (a full step would evaluate 64 × 30,000 = 1.92M points instead of the sampled 65,536). Stored frames are float32 and are cast to float64 only after the log transform.

Sources: [data.py](data.py#L62-L71), [network.py](idprg/network.py#L97), [network.py](idprg/network.py#L113-L121)

## Hyperparameters, Artifacts and the CLI Contract

The exact released run is recorded twice: as the default CLI arguments and as a `training` block inside `model/network.json`, alongside the SHA-256 of the serialized weights.

| Hyperparameter | Released value | Code location |
|---|---|---|
| Batch size | 64 | `cli.py` default, `network.py` loop stride |
| Epochs | 40 | `cli.py --epochs`, spec `epochs` |
| Optimizer | AdamW | `network.py` `optax.adamw` |
| Learning rate | 10⁻³, cosine decay to 0 over all 2,040 steps | `network.py` `cosine_decay_schedule` |
| Weight decay | 10⁻⁴ | `network.py` `adamw(...)` |
| Gradient clip | global norm 1.0 | `network.py` `clip_by_global_norm` |
| Precision | float64 | `distribution.py` x64 config |
| Seed | 42 (NumPy RNG + JAX PRNGKey) | `network.py` |
| MLP | 9 → 512 → 512 → 2, GELU, zero-init last layer | `cli.py --width/--depth` defaults |
| Frames per protein per batch | 1,024, redrawn | `network.py` |
| Checkpoint policy | last epoch, no selection | `network.py` return |

Sources: [cli.py](idprg/cli.py#L180-L190), [network.py](idprg/network.py#L99-L103), [model/network.json](model/network.json#L60-L75), [MODEL.md](MODEL.md#L56-L62)

Running `idprg train` writes four artifacts to `--out`: the serialized weights (`network.eqx`), the JSON spec (inputs, standardization, offsets, law, architecture, seed, SHA-256 of the weights, and a self-describing `training` block), plus `per_protein.csv` and `summary.json` from scoring the evaluation split with the freshly trained network.

| Option | Default | Effect |
|---|---|---|
| `--split` | `standard` | `standard`, `length` (fit N ≤ 200) or `sticky` (fit low contact energy); also selects the `md_fits` offset columns |
| `--fold` | −1 | with `standard`, 0–2 train on 2 of 3 cluster-grouped folds of the training split (validation otherwise) |
| `--inputs` | released 9 | comma-separated descriptor subset — the hook used by the ablation grid |
| `--width`, `--depth` | 512, 2 | MLP hidden size and depth |
| `--epochs`, `--seed` | 40, 42 | schedule length and determinism seed |
| `--frames` | `$IDPRG_FRAMES` | path to the MD frame store `.npy` |
| `--out` | required | output directory for all artifacts |

Sources: [cli.py](idprg/cli.py#L101-L106), [cli.py](idprg/cli.py#L180-L190), [network.py](idprg/network.py#L64-L68), [data.py](data.py#L38-L59)

## Bit-for-Bit Reproducibility and Cost

Training is fully deterministic: the MLP starts from `jax.random.PRNGKey(seed)`, epoch shuffles and frame draws from `np.random.default_rng(seed)`, and the schedule has no warmup or stochastic components. The project's guarantee is stronger than "close": retraining with `idprg train --split standard --seed 42 --out runs/net` reproduces the released `model/network.eqx` **bit for bit**, verified by the SHA-256 recorded in `model/network.json` and asserted in the frame-free test suite, which additionally checks that released-model validation parameters match `results/network_val.csv` to 10⁻¹⁰. The entire run takes about one minute on a CPU — a consequence of the small dataset (3,223 proteins), the 1,024-frame subsampling, and float64 JIT compilation.

Sources: [network.py](idprg/network.py#L99), [network.py](idprg/network.py#L113), [MODEL.md](MODEL.md#L58-L62), [README.md](README.md#L82-L99), [tests/test_reproduce.py](tests/test_reproduce.py#L19-L21), [tests/test_reproduce.py](tests/test_reproduce.py#L47-L52)

## Where This Fits

To go deeper on the pieces this page treats as inputs or outputs: the MLP and amplitude law structure are unpacked in [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law); the L-BFGS-B/Nelder-Mead per-protein fits that supply `b_S`, `u_0` and the law start are the subject of [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits); the closed form is fitted by the same frame likelihood with a ridge penalty, described in [21-Parameter Closed Form](13-21-parameter-closed-form); how `standard`/`length`/`sticky` and CV folds are constructed is [Cluster-Based Split Discipline](16-cluster-based-split-discipline); the `--inputs` ablation hook drives [Ablation Study Grid](19-ablation-study-grid); and the metrics written to `per_protein.csv` are defined in [Evaluation Metrics Reference](17-evaluation-metrics-reference).