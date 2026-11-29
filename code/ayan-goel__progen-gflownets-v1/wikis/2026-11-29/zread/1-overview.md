

This page orients you to **progen-gflownets-v1**: what the project is trying to do, how its method works at a high level, how the repository is organized, and where you should read next. It is deliberately an orientation page — deeper material lives in the [Architecture Overview](5-architecture-overview) and the specialized Deep Dive pages linked from [Research Status and Key Findings](3-research-status-and-key-findings).

## What This Project Is

This repository trains a **GFlowNet** — a generative model that learns to sample objects with probability proportional to a reward — to guide a pretrained protein language model, **ProGen2**, toward desired properties of **intrinsically disordered regions (IDRs)**: protein segments that do not fold into a fixed 3D structure. The working method jointly adapts ProGen's final transformer block and a small guidance head, while the original ProGen model stays completely frozen and serves as the reward reference [README.md](README.md#L1-L6).

The package is named `stability-gfn` and requires Python ≥ 3.10 with pinned scientific dependencies (`torch==2.6.0`, `transformers==4.27.4`, `numpy==1.26.4`), plus an optional `idr` extra for disorder prediction (`metapredict`) and FASTA handling [pyproject.toml](pyproject.toml#L6-L15). This is a research codebase first: every experiment has a dated written protocol, a recorded decision, and captured verification evidence [docs/decisions.md](docs/decisions.md#L1-L7).

Sources: [README.md](README.md#L1-L6), [pyproject.toml](pyproject.toml#L6-L15), [docs/decisions.md](docs/decisions.md#L1-L7)

## The Research Story: From Stability to IDR Guidance

The project began as a **protein folding stability** effort: guide ProGen2 toward variants with better predicted folding stability, using the published Mega-scale dataset (Tsuboyama et al.) as the training and evaluation substrate, with strict SHA-256-verified downloads and audited filtering rules [docs/data.md](docs/data.md#L10-L22), [docs/data.md](docs/data.md#L24-L40).

On 12 November 2026 the project **pivoted** to IDP/IDR property guidance. The stability experiments were completed and are preserved as groundwork — their historical specification and results remain in the repository, but they are explicitly *not* instructions to launch more stability experiments [spec.md](spec.md#L13-L16). The pivot rationale is recorded in the decision log, and both tracks still share the same core infrastructure [README.md](README.md#L22-L27).

Sources: [docs/data.md](docs/data.md#L10-L22), [spec.md](spec.md#L13-L16), [README.md](README.md#L22-L27)

## Where the Research Stands Today

The most recent completed experiment (19 November 2026) compared GFlowNet training against **reward-weighted supervised fine-tuning** — a strong baseline that trains the same adaptable layers on the same scored examples. The headline finding is honest and important for newcomers: **the matched supervised baseline currently has higher raw success on the charge task**, and all three paired repeats failed the pre-declared "substantial GFN advantage" screen [README.md](README.md#L8-L15).

| Pooled over 3,072 outputs per method | GFN | Weighted supervised |
|---|---:|---:|
| Joint charge/predicted-disorder success | 38.87% | 44.43% |
| Success excluding exact training copies | 38.87% | 38.83% |
| Distinct successful noncopy tails | 1,194 | 1,193 |
| Predicted-disorder pass | 93.16% | 89.16% |
| Unique-tail fraction | 98.96% | 94.60% |

Both methods remain far above plain ProGen (~2% success), and GFN retains more predicted disorder and overall uniqueness — useful tradeoffs, but no demonstrated GFN advantage yet. New-prompt/property generalization and experimental biology remain untested [docs/status.md](docs/status.md#L15-L36). The full findings and their interpretation belong to [Research Status and Key Findings](3-research-status-and-key-findings).

Sources: [README.md](README.md#L8-L15), [docs/status.md](docs/status.md#L15-L36)

## How the Method Works at a Glance

A **GFlowNet** learns a sampling policy whose probability of producing a complete sequence `x` should match a target distribution built from a reward. Here the target keeps the **prior-times-property formulation**: the frozen ProGen probability `p₀` is multiplied by an exponential transform of a property score `S` [spec.md](spec.md#L87-L111):

R(x|c) = p₀(x|c) · exp{β·S(x,c)},  p\*(x|c) = R(x|c)/Z(c),  q_θ(x|c) ≈ p\*(x|c)

| Symbol | Meaning |
|---|---|
| `x` | Complete generated IDR tail, following a supplied prefix |
| `c` | Fixed design context: prompt, length, allowed sequence space, requested property profile |
| `p₀(x\|c)` | Frozen-ProGen baseline probability |
| `S(x,c)` | Dimensionless property score (higher is better) |
| `β` | Guidance strength, fixed per run |
| `R(x\|c)` | Positive, unnormalized combined sequence weight |
| `Z(c)` | Sum of weights over the allowed completed sequences |
| `p\*(x\|c)` | Desired normalized sampling distribution |
| `q_θ(x\|c)` | Learned distribution: ProGen plus guidance head (and the copied final block in the adapted arm) |

The first target property is a **local charge profile** computed directly from the completed sequence under explicit residue-charge and window conventions (a coarse two-block profile with charged fraction 0.25), and the current reward contract additionally includes **predicted disorder** in the success criterion [spec.md](spec.md#L55-L74). An alternative credit-assignment scheme (SubTB) was also implemented and studied as a comparator [docs/architecture.md](docs/architecture.md#L47-L55).

To read the architecture diagram, note the split between **frozen** components (which define the reward and provide features) and **trainable** components (θ), and follow how the training signal flows back from the log reward through the Trajectory Balance (TB) loss into the trainable layers [spec.md](spec.md#L76-L85):

```mermaid
flowchart TD
    subgraph frozen["Frozen — never receives gradients"]
        P0["ProGen2 backbone<br/>prior p0, prefix features, base logits"]
    end
    subgraph learned["Trainable policy theta"]
        HEAD["Residual guidance head<br/>(zero-initialized output layer)"]
        BLK["Copied final transformer block<br/>(adapted arm)"]
        POL["Constrained policy q_theta<br/>= frozen logits + head corrections"]
    end
    GEN["Autoregressive sampling<br/>of a complete IDR tail x"]
    SCORE["Property score S(x,c)<br/>charge profile + predicted disorder"]
    LR["Log reward<br/>log R = log p0 + beta * S"]
    TB["Trajectory Balance loss<br/>match policy log-probs to log R"]
    P0 -->|"cached once per finite support"| POL
    HEAD --> POL
    BLK --> POL
    POL --> GEN
    GEN --> SCORE
    P0 -->|"prior log-probability"| LR
    SCORE -->|"exp(beta * S) factor"| LR
    LR --> TB
    TB -.->|"gradient step"| HEAD
    TB -.->|"gradient step"| BLK
```

> [!TIP]
> Because the first experiments use explicitly enumerated finite supports (e.g., 256 synthetic completions), the project compiles a **prefix tree** and caches every distinct prefix's frozen ProGen features once. Head training and saved-run evaluation therefore never execute ProGen at all — which is also why evaluation can be recovered on CPU after a failed scoring step. This speedup is specific to enumerable supports and must not be presented as unrestricted-generation speed [docs/architecture.md](docs/architecture.md#L110-L123).

Sources: [spec.md](spec.md#L87-L111), [spec.md](spec.md#L55-L74), [spec.md](spec.md#L76-L85), [docs/architecture.md](docs/architecture.md#L47-L55), [docs/architecture.md](docs/architecture.md#L110-L123)

## Repository Layout

The tree below is annotated with each area's role. The single Python entry point is `python -m stability_gfn`, wrapped by `scripts/run.sh`, which preserves your `CUDA_VISIBLE_DEVICES` selection and sets deterministic environment flags [scripts/run.sh](scripts/run.sh#L1-L10), [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L1-L10).

```text
progen-gflownets-v1/
├── README.md                 # Entry point: method summary + latest headline result
├── spec.md                   # Scientific specification: objective, reward contract
├── configs/                  # 33 JSON experiment configurations (exact*.json, idr-*.json, ...)
├── docs/                     # Research documentation
│   ├── status.md             # Current decision state and latest results
│   ├── architecture.md       # Implementation architecture and invariants
│   ├── runbook.md            # Experiment commands (reproduction and recovery)
│   ├── decisions.md          # Chronological decision record (1,700+ lines)
│   ├── experiments/          # 40+ dated protocol and result records
│   ├── verification/         # Captured test/preflight evidence files
│   └── presentations/        # Weekly stability briefing (PDF + LaTeX source)
├── scripts/                  # Launchers and CPU audit/diagnostic tools
│   ├── run.sh                # python -m stability_gfn wrapper
│   └── test_cpu.sh           # CPU-only development test suite
├── src/stability_gfn/        # The Python package (src-layout)
│   ├── backbone.py           # Frozen ProGen2 loading, token checks, causal features
│   ├── guidance.py           # Residual head, constrained sampling, TB loss
│   ├── training.py           # On-policy TB and supervised-baseline training
│   ├── scorer.py             # Ridge/MLP scorer and frozen reward transform
│   ├── pipeline.py           # Stage gates, immutable outputs, provenance
│   ├── idr/                  # Active IDR research track (~55 modules)
│   └── vendor/progen/        # Unmodified upstream ProGen2 source + license
└── tests/                    # 60+ focused, CPU-only correctness tests
```

The core-module responsibility table (what each file guarantees) is documented in the architecture record and detailed further in [Architecture Overview](5-architecture-overview) [docs/architecture.md](docs/architecture.md#L73-L92).

> [!TIP]
> Do not let the name mislead you: the package and many configs say "stability" because that was the original task, but the **active research track is IDR property guidance** under `src/stability_gfn/idr/`. The stability code is retained, verified infrastructure — knowing which track a file belongs to is the single most useful navigation skill in this repository [docs/architecture.md](docs/architecture.md#L23-L30).

Sources: [scripts/run.sh](scripts/run.sh#L1-L10), [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L1-L10), [docs/architecture.md](docs/architecture.md#L73-L92), [docs/architecture.md](docs/architecture.md#L23-L30)

## Two Research Tracks, One Codebase

| | Stability track (completed groundwork) | IDR track (active) |
|---|---|---|
| Goal | Guide ProGen2 toward predicted folding stability | Guide ProGen2 toward IDR charge-profile + disorder properties |
| Data substrate | Mega-scale `dG_ML` labels, filtered and split by identity | Prepared IDR reference panel with fixed prompts and lengths |
| Property score | Frozen ridge/MLP scorer over pooled sequence features | Direct charge-profile computation + `metapredict` disorder scores |
| Core modules | `backbone.py`, `guidance.py`, `scorer.py`, `training.py`, `pipeline.py`, `evaluation.py` | `idr/*.py` (e.g., `charge.py`, `success_bonus_*.py`, `subtb.py`, `lastblock_*.py`) |
| Representative configs | `exact.json`, `biological.json`, `multiprotein.json` | `idr-baseline.json`, `idr-charge.json`, `idr-success-bonus.json` |
| Status | Completed; preserved as foundation | Active; latest comparison completed 19 Nov 2026 |

The IDR baseline is implemented separately in `stability_gfn.idr`, while the retained stability implementation is described by the architecture record; experiment protocols own the exact budgets, seeds and decision rules for each study [docs/architecture.md](docs/architecture.md#L23-L30). Each experiment config pins its inputs with SHA-256 hashes and per-replicate seeds, as seen in the latest comparison's configuration [configs/idr-success-bonus.json](configs/idr-success-bonus.json#L1-L27).

Sources: [docs/architecture.md](docs/architecture.md#L23-L30), [configs/idr-success-bonus.json](configs/idr-success-bonus.json#L1-L27)

## Engineering Culture: Provenance, Verification, CPU-First Development

Three working rules shape everything you will read in this repository. First, **all real GPU experiments and biological runs are user-initiated** — development only executes small CPU correctness checks via `scripts/test_cpu.sh` [README.md](README.md#L50-L56). Second, **runs are immutable artifacts**: every run gets its own directory (reuse raises an error) and saves configuration, package versions, hashes, source snapshots, checkpoints, samples and metrics; interrupted runs preserve what was written, and there is no automatic restart or overwrite [docs/architecture.md](docs/architecture.md#L136-L147). Third, **claims are separated from evidence**: verification records state exactly which CPU tests and preflights passed, and explicitly note that passing correctness checks is not evidence that a method improves generation [docs/verification.md](docs/verification.md#L1-L23).

Additional invariants keep the math sound: the guidance head's zero-initialized output projection reproduces the constrained prior exactly, frozen tensors are detached from optimizers, and TB losses are computed in log space (`log prior + β·score`) to avoid numerical underflow [docs/architecture.md](docs/architecture.md#L94-L108). The CLI's deterministic environment setup is enforced before Torch is even imported [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L1-L9).

Sources: [README.md](README.md#L50-L56), [docs/architecture.md](docs/architecture.md#L136-L147), [docs/verification.md](docs/verification.md#L1-L23), [docs/architecture.md](docs/architecture.md#L94-L108), [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L1-L9)

## Where to Go Next

For a beginner-friendly progression through this codebase, the recommended order follows the catalog:

1. **[Quick Start](2-quick-start)** — get the environment working and run the CPU-only development checks (`scripts/test_cpu.sh`) before touching anything GPU-related.
2. **[Research Status and Key Findings](3-research-status-and-key-findings)** — understand what has been established, what failed, and what the current decision state is.
3. **[Command-Line Interface Reference](4-command-line-interface-reference)** — the `prepare`, `run`, `evaluate`, `doctor` and study/diagnostic subcommands you will actually type [src/stability_gfn/__main__.py](src/stability_gfn/__main__.py#L17-L36).
4. **[Architecture Overview](5-architecture-overview)** — the retained implementation's data flow, module contracts and probability invariants in depth.
5. Then specialize: [Prior-Times-Property Reward Formulation](11-prior-times-property-reward-formulation) for the target math, [Trajectory Balance Training Objective](7-trajectory-balance-training-objective) for the learning rule, [IDR Reward Contract Evolution](13-idr-reward-contract-evolution) for how the current reward came to be, and [Experiment Protocol Discipline](16-experiment-protocol-discipline) for how results are trusted.

The repository's own documentation index mirrors this structure and answers "what happened / what next / how do I run it" questions directly [docs/README.md](docs/README.md#L3-L19).
