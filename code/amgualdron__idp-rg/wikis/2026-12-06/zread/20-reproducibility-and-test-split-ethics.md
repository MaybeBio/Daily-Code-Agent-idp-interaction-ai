

This page documents the two systems that make `idp-rg` trustworthy as a scientific artifact: the **reproducibility machinery** that lets anyone recompute every published number from committed files, and the **split-usage discipline** that governs when the held-out test proteins were allowed to influence decisions. The two are linked by design — the same tests that verify numerical claims also verify that no result was hand-edited after the fact. This page covers the frame-free test suite, deterministic retraining, the generated-numbers pipeline, artifact hashing, and the test-split opening log. The mechanics of *how* splits are constructed (MMseqs2 clustering, stratification) belong to [Cluster-Based Split Discipline](16-cluster-based-split-discipline); metric definitions belong to [Evaluation Metrics Reference](17-evaluation-metrics-reference).

## The Reproducibility Contract, End to End

The repository is organized so that every quantitative claim sits at the end of a verifiable chain: released model binaries → per-protein score tables → generated write-up tables → tests that check all three simultaneously. Verification operates at two independent layers. The first is **byte identity**: `model/network.eqx` carries its own SHA-256 inside `model/network.json`, so any mutation of the weights is detectable. The second is **numerical recomputation**: descriptors, distribution parameters, and benchmark predictions are re-derived from sequences and compared against committed CSVs at tolerances between 1e-12 and 1e-6. The diagram below shows how committed artifacts, deterministic pipelines, and frame-free checks form a closed loop — a claim in `MODEL.md` can be traced backward to `results/`, and `results/` forward to the model that produced it.

```mermaid
flowchart LR
    subgraph A["Committed artifacts"]
        direction TB
        A1["model/network.eqx + network.json<br/>(SHA-256 embedded in spec)"]
        A2["model/closed_form.json"]
        A3["results/*_val/test/length/<br/>sticky/benchmark.csv + metrics.json"]
        A4["data/proteins.csv + md_fits.csv<br/>(split, cluster, frames)"]
    end
    subgraph B["Deterministic pipelines"]
        direction TB
        B1["idprg train --seed 42"]
        B2["idprg fit-closed-form"]
        B3["paper/make_numbers.py"]
    end
    subgraph C["tests/test_reproduce.py — frame-free"]
        direction TB
        C1["byte identity (SHA-256)"]
        C2["score recomputation<br/>(tolerances 1e-12 to 1e-6)"]
        C3["generated-file staleness<br/>(exact text equality)"]
    end
    A4 --> B1
    A4 --> B2
    B1 --> A1
    B2 --> A2
    A3 --> B3
    B3 --> C3
    A1 --> C1
    A3 --> C2
    A4 --> C2
```

The design principle is that *nothing in the documentation is authoritative* — `results/` is authoritative, the write-ups are projections of it, and the tests enforce that projection. README states this explicitly: "Every number in the write-ups comes from `results/`. After rerunning anything there, run `python paper/make_numbers.py`; the tests fail while a generated file is out of date."

Sources: [tests/test_reproduce.py](tests/test_reproduce.py#L19-L92), [model/network.json](model/network.json#L76-L78), [README.md](README.md#L78-L94), [paper/make_numbers.py](paper/make_numbers.py#L1-L23)

## The Frame-Free Test Suite

The reproduction suite (`tests/test_reproduce.py`, runnable as `python -m pytest tests/` or standalone) is deliberately constructed so that **no MD frames are needed** — it verifies everything checkable without the 543 MiB external frame store (`idp_rg_frames.npy`), making full verification possible on any clone of the repository. This is what allows CI or a reviewer to confirm the model card's claims without touching simulation data. Eight checks pin progressively deeper layers of the stack:

| Test | What it pins | Tolerance / scope |
|---|---|---|
| `test_network_file_is_the_released_one` | SHA-256 of `network.eqx` equals the hash recorded in `network.json` | exact byte identity |
| `test_descriptors_reproduce_the_protein_table` | 9 descriptors + `log_seq_length`, `N` recomputed from sequence | max abs diff < 1e-12, 300 proteins (`random_state=0`) |
| `test_nonstandard_residues_are_rejected` | input validation rejects non-20-residue sequences | `ValueError` required |
| `test_validation_parameters` | network + closed-form outputs (`lnA`, `lnSm`, `nu`) on the validation split, re-derived via `data.split(P, "standard")[1]` | < 1e-10 against `results/{network,closed_form}_val.csv` |
| `test_benchmark_from_sequences` | full end-to-end `idprg.predict` on the 122-protein benchmark | < 1e-9 (`mean_rg`), < 1e-10 (`nu`) |
| `test_distribution_numerics` | PDF integrates to 1; moments match quadrature; `cdf(quantiles(x)) = x`; mode = `exp(lnSm)` | 1e-6 (mode 1e-3) |
| `test_paper_numbers_are_current` | `numbers.tex`, `MODEL.md`, `README.md` tables match `make_numbers.outputs()` | exact text equality |
| `test_closed_form_tex_coefficients` | every coefficient printed in `paper/closed_form.tex` exists in `closed_form.json` | 6 significant figures, string-present check |

Note the split-consistency subtlety in `test_validation_parameters`: it does not read a saved list of validation proteins — it re-derives the split from the committed `split` column of `data/proteins.csv`. If anyone reassigned a protein between splits, the released score tables would no longer line up and the test would fail. The split assignment itself is thus under test, not just the model.

Sources: [tests/test_reproduce.py](tests/test_reproduce.py#L1-L14), [tests/test_reproduce.py](tests/test_reproduce.py#L19-L52), [tests/test_reproduce.py](tests/test_reproduce.py#L55-L92), [data/README.md](data/README.md#L118-L125)

> [!TIP]
> The frame-free constraint is an architectural choice, not an accident: the only operations requiring `idp_rg_frames.npy` are training, fitting, evaluation, and figure generation. Byte-level and statistical verification of *released* artifacts was decoupled from access to the (external, hashed) raw data — so the reproducibility contract holds even for users who never obtain the frame store.

## Bit-Identical Retraining

`MODEL.md` claims that retraining "reproduces `model/network.eqx` bit for bit," and the mechanism is fully deterministic by construction rather than by hope. Every potential source of run-to-run variation is pinned to the recorded seed:

| Source of nondeterminism | Pinning mechanism |
|---|---|
| Network initialization | `eqx.nn.MLP(..., key=jax.random.PRNGKey(seed))` — JAX PRNG, seed 42 |
| Batch ordering & frame redraws | single `np.random.default_rng(seed)` drives both the epoch permutation and the 1,024-frame column draws per batch |
| Input standardization | means/sds computed from the fit rows of the committed table — same inputs, same constants |
| Offset & amplitude-law initialization | derived from committed `data/md_fits.csv` via `law_start` least squares — no randomness |
| Optimizer schedule | fixed AdamW + cosine decay configuration; last epoch kept, **no checkpoint selection** |

The released spec doubles as a self-describing certificate: `model/network.json` records `seed: 42`, `epochs: 40`, `n_fit: 3223`, and a full `training` block including the exact command (`idprg train --split standard --seed 42`), loss, dtype (`float64`), and optimizer settings. Anyone can therefore diff a fresh training run's spec against the released one and locate any configuration drift. Training costs about one minute on a CPU, which keeps the reproduce loop inside a realistic feedback window; the closed-form refit takes about 10 minutes.

Sources: [idprg/network.py](idprg/network.py#L87-L126), [model/network.json](model/network.json#L57-L78), [MODEL.md](MODEL.md#L56-L62), [README.md](README.md#L96-L99)

## Generated Numbers, Not Hand-Edited Numbers

A subtle failure mode of scientific repos is silent drift between results files and the prose that quotes them. This repository eliminates it structurally: `paper/make_numbers.py` computes every quoted number from `results/`, `model/`, and `data/`, then rewrites `paper/numbers.tex` and all tables sitting between `<!-- numbers:NAME -->` and `<!-- /numbers -->` markers in `MODEL.md` and `README.md`. `MODEL.md` warns: "do not edit them by hand." The enforcement is the test `test_paper_numbers_are_current`, which regenerates the file contents in memory and requires exact text equality — an undocumented manual tweak to any table breaks the suite. The same pipeline handles partially-complete states gracefully: ablation rows not yet computed render as `pending`, and `idprg ablations` resumes the grid where it stopped, so an interrupted long-running computation never produces inconsistent documentation.

Sources: [paper/make_numbers.py](paper/make_numbers.py#L461-L485), [paper/make_numbers.py](paper/make_numbers.py#L452-L458), [MODEL.md](MODEL.md#L97-L100), [tests/test_reproduce.py](tests/test_reproduce.py#L76-L82), [MODEL.md](MODEL.md#L200-L202)

## Data Provenance and Integrity Anchors

Reproducibility extends to data identity. The frame store is not in the repository, but it is pinned: `data/README.md` records its exact shape (`float32 (4743, 30000)`), size (543 MiB), and SHA-256, and `data.frames()` rejects any file that does not match the expected shape and dtype. The cleaning pipeline that produced the 4,609-protein table is specified as three checkable rules (coefficient of variation ≤ 0.5, relative standard error of ⟨R_g⟩ ≤ 3% with a stated `n_eff` formula, N ≥ 20) plus one named dropped protein (6029, corrupt frames) — so the filtering is auditable rather than folklore. Two further integrity checks live in the test suite and the pipeline: descriptor recomputation from stored sequences agrees to 1e-15, and every coefficient typed into `paper/closed_form.tex` is string-matched at 6 significant figures against `model/closed_form.json`, so the paper's formula and the released parameters cannot diverge.

Sources: [data/README.md](data/README.md#L17-L30), [data/README.md](data/README.md#L118-L125), [idprg/data.py](idprg/data.py#L62-L71), [tests/test_reproduce.py](tests/test_reproduce.py#L85-L92), [data/README.md](data/README.md#L52-L66)

## Split Ethics: Who Sees What, and When

The ethical core of the project is an explicit decision hierarchy recorded in `data/README.md`, which partitions *kinds of decisions* across data subsets so that no decision was made on data reserved for final scoring:

| Subset | Allowed uses | Explicitly forbidden uses |
|---|---|---|
| Training split (3,223) | all fitting; hyperparameter/model choices via 3-fold cluster-grouped CV inside the training split; extrapolation probes (`length`, `sticky` sub-splits) | — |
| Validation split (695) | comparing **final candidates** only | fitting, feature selection, architecture search |
| Test split (691) | one final scoring pass per released model, **after the model was frozen** | any fitting; any iterative use |
| SAXS benchmark (122) | none — "not used for any fitting or selection" | any model development |

This hierarchy is what the `data.split()` API enforces mechanically: `--set test` evaluation and `--set val` evaluation are distinct CLI operations, and cross-validation folds (`cv0`–`cv2`) are deterministic (cluster permutation under `rng(0)`), so even exploratory decisions were reproducible and confined to training-derived data. The extrapolation sub-splits add a second layer of hygiene: when fitting on `length` or `sticky` subsets, any training protein sharing a sequence cluster with an evaluation protein is removed from the fit set, preserving cluster integrity even in exploratory settings (the clustering mechanics are detailed in [Cluster-Based Split Discipline](16-cluster-based-split-discipline)).

Sources: [data/README.md](data/README.md#L44-L50), [idprg/data.py](idprg/data.py#L38-L59), [idprg/cli.py](idprg/cli.py#L15-L16), [data/README.md](data/README.md#L99)

## The Test-Split Opening Log

The most unusual artifact in the repository is the **test-split log**: a dated, hash-annotated record of every time the test split was evaluated. Five openings occurred in total; the last two concern released models.

| Date | Model scored | Note |
|---|---|---|
| 2026-10-21 | an earlier network | development version |
| 2026-10-24 | an earlier 8-input network + its 30-parameter closed form | development versions |
| 2026-10-25 | an earlier 24-parameter closed form | development version |
| 2026-10-27 | **released network** (`bd757251…`) + the 24-parameter closed form (`f1ea4ca1…`) | scored once, `idprg evaluate --set test` |
| 2026-10-31 | **released 21-parameter closed form** (`3f7f7061…`) | frozen beforehand, scored once; network **not** rescored |

The log's credibility comes from its honesty about contamination, not from claiming purity. Two disclosures matter. First, because the test split was opened for earlier model versions, "it is not entirely unseen" — and the released closed form was *revised* after the 2026-10-27 opening revealed its 24-parameter predecessor's score, so `MODEL.md` states plainly that its test scores "are not a blind estimate" (the 21-parameter form was chosen on cross-validation and extrapolation splits *after* that score was known). Second, the network's headline test number is effectively blind: one opening, after freeze, with the fingerprint recorded. The log closes with a binding policy: "Nothing was fitted or selected after the last opening, and the test split is not to be scored again." As an external validity check, the released models' test scores sit close to their validation scores (e.g., network NLL 1.1379 test vs 1.1525 validation), with the same weak regimes identified on both — consistent with a split that did not selectively favor the released configuration.

Sources: [data/README.md](data/README.md#L127-L144), [MODEL.md](MODEL.md#L129-L133), [MODEL.md](MODEL.md#L158-L159), [README.md](README.md#L61-L70)

> [!TIP]
> The log's auditability comes from fingerprints rather than prose: each opening names the SHA-256 prefix of the exact artifact scored. Combined with the hash test in the suite, "which model was evaluated on the test split, and when" is independently verifiable — a reader can confirm that `bd757251…` is the file in `model/network.eqx` today, closing the loop between the ethics record and the code.

## The Reproduction Workflow

Putting the pieces together, the repository supports a complete reproduction ladder with a clear cost/access profile. Steps below the line require the frame store (`--frames PATH` or `IDPRG_FRAMES`); the test suite never does.

| Step | Command | Needs frames? | Cost (CPU) |
|---|---|---|---|
| Verify released artifacts | `python -m pytest tests/` | no | seconds |
| Retrain released network | `idprg train --split standard --seed 42 --out runs/net` | yes | ~1 min |
| Refit closed form | `idprg fit-closed-form --split standard --out runs/cf` | yes | ~10 min |
| Per-protein MD fits | `idprg fit-md --out runs/md_fits.csv` | yes | parallel jobs |
| Score any set | `idprg evaluate --model network --set val` | yes | minutes |
| Ablation grid (resumable) | `idprg ablations` | yes | ~1.5 h |
| Regenerate all quoted numbers | `python paper/make_numbers.py` | no | seconds |

The intended loop after *any* rerun that touches `results/` is: regenerate numbers, let the tests confirm no stale tables remain. Full command semantics and flags are covered in [CLI Command Reference](21-cli-command-reference); the ablation grid's design is covered in [Ablation Study Grid](19-ablation-study-grid).

Sources: [README.md](README.md#L78-L99), [idprg/cli.py](idprg/cli.py#L158-L200), [paper/make_numbers.py](paper/make_numbers.py#L471-L485)

## Where to Go Next

From here, natural continuations are the operational and evaluative follow-ups: the [CLI Command Reference](21-cli-command-reference) for every flag used above, [SAXS Experimental Benchmark](22-saxs-experimental-benchmark) for how the untouched 122-protein benchmark is scored, [STARLING Comparison Study](23-starling-comparison-study) and [Alternative Predictor Landscape](24-alternative-predictor-landscape) for how external methods are compared under the same discipline, and [Paper and Figure Generation](27-paper-and-figure-generation) for the figure half of the generated-content pipeline. If you want the statistical machinery behind the numbers verified in `test_distribution_numerics`, see [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory) and [Quadrature, Moments and Quantile Computation](7-quadrature-moments-and-quantile-computation).
