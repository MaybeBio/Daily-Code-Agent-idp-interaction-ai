

This page documents `topo.optimize` — the canonical optimizer of the package, exposed as the `topo-optimize` console script — which automatically calibrates the per-domain and per-interface `nscale` values of a TOPO coarse-grained model. The optimizer searches for the **smallest** sidechain–sidechain scaling factor on a fixed discrete ladder that keeps every structural unit folded across `ntraj` independent trajectories. We cover the energy-channel semantics, the ladder data structure, the round-loop driver architecture, the Q-gated stability criterion, the minimal `optimize.ini` contract, and the artifact layout, then close with verified design invariants and known limits.

![stability trajectory at a candidate nscale](https://github.com/vuqv/topo/blob/main/tutorials/A5_opt_nscal/img/process.gif?raw=true)

*One stability trajectory: each round runs 10 of these; whether they stay folded (per-unit Q) decides if the current `nscale` passes or climbs.*

Sources: [optimize.py](topo/optimize/optimize.py#L1-L17), [__init__.py](topo/optimize/__init__.py#L1-L8), [spec.md](openspec/specs/nscale-optimization/spec.md#L1-L18)

## What `nscale` Actually Modifies

The optimizer never rewrites the force field wholesale. Each native contact's 12-10-6 well depth decomposes as `eps_ij = HB + BS + nscale × SS`, where `HB` (hydrogen-bond, STRIDE-derived) and `BS` (backbone–sidechain, distance-based) channels are **independent** of `nscale`; the multiplier acts on the sidechain–sidechain (SS) term only. The well *position* remains the measured native Cα–Cα distance regardless of scaling — a contact formed purely through hydrogen bonds is therefore invisible to the optimizer. This narrow channel is what makes `nscale` the single calibrated knob per system: it deepens the fold without perturbing secondary-structure encoding.

Sources: [spec.md](openspec/specs/nscale-optimization/spec.md#L20-L39), [stability_optimization.rst](docs/usage/stability_optimization.rst#L10-L21)

## Scoping: Units, Interfaces, and Domain X

Each declared domain carries its own intra-domain `nscale` applied to all native pairs internal to it; each domain–domain interface carries its own `nscale` applied to pairs spanning the two domains. Domains and interfaces are optimized as **independent scoring units** — for a declaration with domains D1 and D2, the optimizer maintains three units: `D1`, `D2`, and the `D1-D2` interface. Residues belonging to no declared domain and not marked disordered are collected by the *energy model* into a synthetic domain `X` fixed at `nscale = 1.0`; `X` is deliberately **not** a scoring unit — it is never scored, never climbs, and never appears in any written `domain.yaml`, and its presence surfaces as a warning. This is intentional: unassigned regions are meant for flexible linkers, and since 1.0 lies below every ladder's level 1, the optimizer cannot rescue a genuinely folded domain accidentally left undeclared.

Sources: [spec.md](openspec/specs/nscale-optimization/spec.md#L41-L73), [optimize.py](topo/optimize/optimize.py#L308-L319)

## The Per-Class Ladder

Candidate values are drawn from a fixed discrete ladder keyed by structural class, each with five ordered levels plus a median fallback (`FALLBACK_INDEX = 5`). A domain's class comes from its `class` field in `domain.yaml` (`alpha`/`beta`/`alpha-beta`, with aliases `a`/`b`/`c` plus `alpha/beta` and `alphabeta` spellings); every interface always uses the `interface` class. The ladders were calibrated on a training set of 19 small single-domain proteins (Leininger et al., *PNAS* 116, 5523–5532, 2019). A requested level at or beyond index 5 resolves to the class's fallback — the median of the five levels, not the top of the ladder.

| Structural Class | Level 1 | Level 2 | Level 3 | Level 4 | Level 5 | Fallback (median) |
|---|---|---|---|---|---|---|
| `alpha` | 1.1954 | 1.4704 | 1.7453 | 2.0322 | 2.5044 | 1.7453 |
| `beta` | 1.4732 | 1.8120 | 2.1508 | 2.5044 | 2.5044 | 2.1508 |
| `alpha_beta` | 1.1556 | 1.4213 | 1.6871 | 1.9644 | 2.5044 | 1.6871 |
| `interface` | 1.2747 | 1.5679 | 1.8611 | 2.1670 | 2.5044 | 1.8611 |

Sources: [optimize.py](topo/optimize/optimize.py#L72-L105), [README.md](tutorials/A5_opt_nscal/README.md#L88-L104), [spec.md](openspec/specs/nscale-optimization/spec.md#L88-L106)

## Architecture: One Owner, Delegated Sub-steps

The design principle is a strict separation of concerns: the optimizer **owns the search logic** and drives the package tools as sub-steps, one round at a time. The per-round MD runs as a fresh subprocess (`python -m topo.mdrun`) with its working directory pinned to the round dir — this isolates each OpenMM/GPU context and confines any stray relative outputs, while all paths in the generated `md.ini` are absolute. Chain splitting (`topo.utils.multichain.split_chains`) runs in-process with memory-bounded streaming, and Q scoring is delegated to `topo.analysis.native_contacts`.

The **`Scorer` class** is the reuse anchor: it builds the per-domain and per-interface native-contact lists (pair indices + reference Cα distances) **once** from the all-atom reference — heavy-atom contacts within 4.5 Å, sequence separation `|i − j| > 3`, Cα tolerance factor 1.2 for "formed" — and scores every round against that identical reference, so Q never drifts between rounds. IDR-involving contacts are masked out so Q measures only the foldable core, matching the energy path's mask.

```mermaid
flowchart TB
    subgraph driver["run_optimizer / _optimize_loop (search owner)"]
        INI["read_optimize_config<br/>optimize.ini → controls + sim_options"]
        LAD["LADDER + level[]<br/>per-unit ladder index"]
        WY["write_domain_yaml<br/>round_N/domain.yaml"]
        WI["write_round_ini<br/>round_N/md.ini (IMPLICIT_DEFAULTS + overrides)"]
        DEC["decision: freeze stable / climb unstable"]
        FIN["domain_optimized.yaml + optimization.log"]
    end
    subgraph package["package tools (delegated)"]
        MD["topo.mdrun subprocess<br/>n_copies = ntraj → traj.dcd"]
        SPLIT["split_chains<br/>traj_k.dcd per copy"]
        SC["Scorer<br/>native contacts built once"]
        NC["native_contacts.fraction_native_contacts<br/>Q per frame"]
    end
    STRIDE["run_stride — once, into out_root"]
    CSV["Q_k.csv per trajectory"]
    INI --> LAD --> WY --> WI --> MD --> SPLIT --> SC --> NC --> CSV --> DEC
    DEC -->|unstable climb, loop| LAD
    DEC -->|all stable / fallback / max_rounds| FIN
    STRIDE -.->|stride_output_file| WI
```

Sources: [optimize.py](topo/optimize/optimize.py#L276-L393), [optimize.py](topo/optimize/optimize.py#L396-L406), [spec.md](openspec/specs/nscale-optimization/spec.md#L140-L157), [spec.md](openspec/specs/nscale-optimization/spec.md#L159-L172), [__init__.py](topo/optimize/__init__.py#L10-L34)

## The Greedy Climb Round Loop

Every non-frozen unit starts at ladder level 1. Each round: write the current per-unit nscales into `round_N/domain.yaml`, run one multi-copy MD producing `ntraj` independent trajectories, score per-frame Q for every unit, then **freeze every stable unit** at its current level and **advance every unstable unit by one ladder level**. The stability gate is a conjunction across all trajectories: a unit is stable only if its fraction of formed native contacts Q exceeds `q_threshold` for at least `frame_fraction` of frames in **every** one of the `ntraj` trajectories — nine of ten trajectories folded is still a climb.

The loop has exactly three exits:

1. **Convergence** — every non-frozen unit stable in a round; the optimizer reports `Converged at round N`.
2. **Fallback exhaustion** — every remaining unstable unit is already at the median fallback (no unit can climb further, `progressed = False`); those units are accepted as-is.
3. **`max_rounds` ceiling** — the Python `for/else` fires after `max_rounds` rounds with units still unstable; a boxed WARNING names them, and the calibrated model is written anyway.

> [!TIP]
> The stability test is a **worst-case conjunction**: `stable = all(folded_fraction_k ≥ frame_fraction for k in all ntraj trajectories)`. One unfolding trajectory out of ten forces the climb — this is the spec-mandated behavior, and it is why `ntraj = 10` with production-length trajectories is the recommended protocol for a robust gate.

```mermaid
flowchart TD
    S["All units at ladder level 1"] --> R["Round N: write domain.yaml at current levels"]
    R --> MD["Multi-copy MD (ntraj trajectories)"]
    MD --> Q["Score Q per unit per frame → folded fraction"]
    Q --> G{"Every unit stable in<br/>ALL ntraj trajectories?"}
    G -->|yes| C["Converged — freeze everything"]
    G -->|no| F{"Any unstable unit below fallback index?"}
    F -->|yes| CL["Unstable units climb one level<br/>stable units stay frozen"] --> R
    F -->|no| FB["Accept remaining units at median fallback"]
    CL -.->|max_rounds exhausted| W["WARNING — model written anyway"]
```

Sources: [optimize.py](topo/optimize/optimize.py#L565-L659), [spec.md](openspec/specs/nscale-optimization/spec.md#L108-L138), [README.md](tutorials/A5_opt_nscal/README.md#L106-L127)

## Configuring the Search: `optimize.ini`

The config is deliberately **minimal** — one flat `key = value` list, no sections. The optimizer pops the six control keys it consumes itself (`CONTROL_TYPES`); **every other key is a simulation parameter passed through** to each round's generated `md.ini`, merged over the optimizer's `IMPLICIT_DEFAULTS`. Parsing uses the same `read_ini` helper as the package's simulation reader, so semantics match exactly. Required keys are `pdb_file` and `domain_def`; paths are resolved relative to the INI file itself, making it self-contained. There is no serializer back to file (the typed `SimulationConfig` has none), so `write_round_ini` re-emits the flat text directly — notably bypassing configparser, whose interpolation would reject a legitimate `%` in a value.

| Control Key | Type | Default | Meaning |
|---|---|---|---|
| `ntraj` | int | 10 | Independent trajectories per round (becomes `n_copies`) |
| `q_threshold` | float | 0.6688 | A frame is "folded" for a unit when Q > this |
| `frame_fraction` | float | 0.98 | A trajectory passes when ≥ this fraction of frames are folded |
| `max_rounds` | int | 6 | 5 ladder levels + fallback; a heuristic, not a bound |
| `min_contacts` | int | 0 | Units with fewer native contacts are pinned at level 1 (0 = off) |
| `outdir` | str | *(none)* | Optimization root, resolved against the INI file |

Notable implicit protocol defaults (file values override): `device = GPU` and `minimize = no` — both deliberately different from the dataclass defaults (CPU/yes), since the native structure is already the model's energy minimum — plus `dt = 0.015` ps, `ref_t = 300` K, `restart = no`, and the smoke-test length `md_steps = 10000` with `nstxout = 5000` (the frames that feed Q; scale both together for production, ~1 µs ≈ `md_steps = 66700000`).

> [!TIP]
> `outdir` precedence is `-o/--outdir` **>** INI `outdir` **>** CWD-relative `opt_out`. The INI value is resolved against the file (self-contained layout), the CLI/API value against the current directory, and the sentinel default `None` exists precisely so "unset in the file" stays distinguishable from an explicit choice. Also note `outdir` here is the optimization *root* of `round_N/` subdirs — setting the md.ini key `output_dir` in `optimize.ini` has no effect (it is overwritten per round).

Sources: [optimize.py](topo/optimize/optimize.py#L108-L171), [optimize.py](topo/optimize/optimize.py#L173-L249), [README.md](tutorials/A5_opt_nscal/README.md#L140-L186)

## Invocation Surfaces

The CLI contract is four flags: `-f/--config` (required, the `optimize.ini`), `-o/--outdir` (overrides the INI's `outdir`), `--device CPU|GPU` (per-round override), and `--md-steps N` (quick test runs); a bare `topo-optimize` prints help. Programmatic use goes through `run_optimizer(config, outdir=None, device=None, md_steps=None, python_exe=None) -> (final_yaml: Path, converged: bool)`, and the reusable building blocks (`Scorer`, `LADDER`, `nscale_for`, `normalize_class`, the defaults dicts) are re-exported from `topo.optimize` for composition into custom search strategies.

```bash
topo-optimize -f optimize.ini -o opt_out                # console script
python -m topo.optimize -f optimize.ini -o opt_out      # module form
tail -f opt_out/optimization.log                        # live report (line-buffered)
```

Sources: [optimize.py](topo/optimize/optimize.py#L706-L741), [__init__.py](topo/optimize/__init__.py#L10-L34), [README.md](tutorials/A5_opt_nscal/README.md#L129-L138)

## Output Artifacts

Every round is fully reproducible from disk: the exact `round_N/domain.yaml` and `round_N/md.ini` inputs, the MD outputs including per-copy `traj_<k>.dcd`, and — the audit trail for every stability decision — one `Q_<k>.csv` per trajectory (columns `frame, Q_<domain>..., Q_<d1>-<d2>...`) written next to its DCD. The terminal artifact is `domain_optimized.yaml` under the root: a ready-to-use domain definition that preserves each domain's residues and class and records the final per-unit nscales — point a production run's `domain_def` straight at it.

| Path | Contents |
|---|---|
| `optimization.log` | Contact census, per-round nscale levels + folded fractions per trajectory, final nscales (or WARNING) |
| `round_N/domain.yaml`, `round_N/md.ini` | Exact inputs used that round |
| `round_N/traj/traj_<k>.dcd` + `Q_<k>.csv` | Per-copy trajectory and its per-frame Q time series |
| `round_N/traj/traj.psf`, `traj.dcd` | Topology and combined multi-copy trajectory |
| `domain_optimized.yaml` | The calibrated model (the result) |

Sources: [optimize.py](topo/optimize/optimize.py#L598-L620), [optimize.py](topo/optimize/optimize.py#L662-L676), [spec.md](openspec/specs/nscale-optimization/spec.md#L246-L255), [README.md](tutorials/A5_opt_nscal/README.md#L190-L205)

## Guard Rails: Short-circuits and Freezes

Three mechanisms prevent wasted compute and false results. **Fully-disordered inputs short-circuit**: when total native contacts across all scoring units is zero, there is no SS energy to scale — the optimizer exits cleanly, returns the unchanged input domain definition, and logs that nothing was optimized rather than reporting a vacuous convergence. **Weakly structured units freeze**: a unit with fewer than `min_contacts` native contacts is pinned at level 1 and excluded from both the climb and the convergence check (useful for barely-touching interfaces; `min_contacts = 25` is a reasonable heuristic). **STRIDE runs once**: since hydrogen-bond assignment depends only on the fixed reference, it executes once into the optimization root and every round's `md.ini` points at that single file — unless the user supplies `stride_output_file` themselves, which is resolved to an absolute path because each round's INI lives in a different directory.

Sources: [optimize.py](topo/optimize/optimize.py#L515-L545), [spec.md](openspec/specs/nscale-optimization/spec.md#L174-L200), [README.md](tutorials/A5_opt_nscal/README.md#L165-L183)

## Verified Limits and Design Trade-offs

The search is a **greedy per-unit climb that treats units as independent** — it assumes raising a unit's `nscale` only ever stabilizes it. Coupled destabilization is real (domains and interfaces share the contact map): a unit that folds late at a high level can knock a previously stable neighbor back down its ladder, so worst-case rounds grow roughly as *units × ladder levels*, not the ladder height. `max_rounds = 6` covers the common weak-coupling case exactly; strongly coupled multidomain systems legitimately need more, and units still unstable at the ceiling are flagged by WARNING for manual inspection or exclusion — handled by reporting, never by re-search. Two further limits are explicit in the code: the optimization is **not resumable** (each invocation starts fresh; checkpointing `level[]` is a documented TODO), and the whole scheme is inapplicable to fully-disordered proteins, whose residues are governed by `idr_scale` on the IDR path instead.

| Limitation | Handling |
|---|---|
| Coupled re-destabilization across units | Reported, not re-searched; raise `max_rounds` |
| No restart/resume of an interrupted run | Fresh start every invocation (documented TODO) |
| Fully-IDP input (zero foldable contacts) | Clean short-circuit, input returned unchanged |
| Unassigned residues (domain `X`) | Fixed at `nscale = 1.0`, never scored, warning emitted |
| Sub-threshold units (`min_contacts`) | Pinned at level 1, excluded from convergence |

Sources: [spec.md](openspec/specs/nscale-optimization/spec.md#L1-L18), [README.md](tutorials/A5_opt_nscal/README.md#L108-L127), [optimize.py](topo/optimize/optimize.py#L15-L17)

## Where to Go Next

The Q computation behind every stability decision — contact definitions, per-frame scoring, and the standalone CLI — is detailed in [Q-Based Stability Scoring](18), and the energy channels `nscale` acts upon in [Gō-like Energy Function](8). The multi-copy runs each round delegates to are covered in [Multi-copy Parallelism](13), the generated per-round INI keys in [md.ini Configuration Reference](11), and the restart machinery the optimizer does not yet hook into in [Restart & Checkpointing](12). For the hands-on walkthrough with a two-domain protein, follow the tutorial sequence starting from [Tutorial Roadmap](4) (A.5 is the optimizer tutorial).
