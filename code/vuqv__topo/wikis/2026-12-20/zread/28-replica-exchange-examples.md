

This page documents the three enhanced-sampling exemplars in `examples/` — a from-scratch parallel tempering (REMD) driver, a managed REMD run via `openmmtools`, and a single-walker simulated tempering script. Together they demonstrate the central compositional promise of TOPO: `topo.engine.build_system` yields a plain `openmm.System`, which drops unchanged into any OpenMM-compatible sampler. Each folder is self-contained (its own inputs, `domain.yaml`, and `md.ini`) and is intended as a *copy-and-edit starting point*, not a black-box command.

## Positioning: Examples vs. Tutorials

The `examples/` directory is deliberately distinct from `tutorials/`. The tutorials teach the `.ini`-driven console commands (`topo-mdrun`, `topo-csp`) step by step; these scripts instead open up the *composition* those commands hide, so you can insert your own logic — custom forces, temperature schedules, on-the-fly analysis — between the building blocks. Every script uses only TOPO's public API (`topo`, `topo.engine`); nothing reaches into private internals. The usage contract is simple: copy the script, edit the marked sections, and run it against a control file exactly like the console command (`python my_run.py -f md.ini`).

Sources: [examples/README.md](examples/README.md#L3-L44)

## The Three Enhanced-Sampling Exemplars at a Glance

All three folders share an identical demo system (P0CX28, a 106-residue protein, calibrated `nscale = 2.5044`) and an identical `md.ini` — the only difference is which sampler consumes the built system.

| Aspect | `parallel_tempering_scratch/` | `parallel_tempering_openmmtools/` | `simulated_tempering/` |
| --- | --- | --- | --- |
| Method | Temperature REMD, hand-written | Temperature REMD, managed | Simulated tempering (**not** REMD) |
| Extra dependency | None (OpenMM + TOPO only) | `openmmtools` (conda-forge) | None (OpenMM built-in) |
| Walkers | N replicas, N `Context`s | N replicas (cloned states) | 1 walker, temperature hops |
| Exchange scheme | Nearest-neighbour, alternating even/odd pairs | Gibbs all-pairs replica mixing | Single-walker Metropolis jumps |
| Restart / checkpoint | Intentionally omitted | NetCDF checkpoint + restart | Standard TOPO checkpoint |
| Recommended for | Learning how REMD works; full loop control | Production REMD runs | GPU/memory-limited single-trajectory runs |

Sources: [examples/README.md](examples/README.md#L11-L19), [parallel_tempering_scratch/README.md](examples/parallel_tempering_scratch/README.md#L3-L11), [parallel_tempering_openmmtools/README.md](examples/parallel_tempering_openmmtools/README.md#L3-L8), [simulated_tempering/README.md](examples/simulated_tempering/README.md#L3-L14)

## Shared Composition Pattern

The architectural insight unifying all three examples is a clean handoff at exactly one boundary. `read_simulation_config` parses the `md.ini` (system files, timestep, friction, output cadence, device), and `engine.build_system` returns a `BuiltSystem` carrying the `openmm.System`, OpenMM topology, positions, and the coarse-grain model — including the PSF topology dump and the CA-only native reference (`P0CX28_clean_CA.pdb`). Everything temperature-related is *deliberately absent* from this boundary: `ref_t` in the `md.ini` is ignored by all three scripts, because the ladder passed on the command line is the authority.

```mermaid
flowchart LR
    subgraph TOPO["topo.engine (public API)"]
        CFG["read_simulation_config(md.ini)"] --> BS["build_system(cfg)"]
        BS --> SYS["BuiltSystem:<br/>openmm.System + topology<br/>+ positions"]
    end
    SYS -->|"raw Context API"| S1["scratch REMD<br/>remd.py — hand-written<br/>swap loop"]
    SYS -->|"openmm.System handoff"| S2["openmmtools<br/>ParallelTemperingSampler"]
    SYS -->|"Simulation wrapper"| S3["OpenMM built-in<br/>SimulatedTempering"]
```

The demo `domain.yaml` is itself instructive: even for a single domain, `nscale` is a meaningful calibration parameter — the global scale on sidechain–sidechain native-contact energies. The value 2.5044 is the calibrated value for P0CX28; the unscaled 1.0 would leave the protein under-stabilized and only marginally folded at 300 K, which would corrupt the temperature-ladder physics these experiments probe.

Sources: [topo/engine.py](topo/engine.py#L57-L102), [parallel_tempering_scratch/md.ini](examples/parallel_tempering_scratch/md.ini#L13-L16), [domain.yaml](examples/parallel_tempering_scratch/domain.yaml#L1-L18)

## From-Scratch REMD: The Readable Reference

`parallel_tempering_scratch/remd.py` implements Sugita–Okamoto parallel tempering directly on OpenMM `Context`s with zero external sampling libraries. Its three load-bearing design decisions: (1) the coarse-grained system is built **once** and shared across all N `Simulation` objects — the force field is identical between replicas, only the thermostat temperature differs, so each replica gets its own `LangevinIntegrator` and `Context` at its ladder temperature; (2) the ladder is **geometric** (`ratio = (tmax/tmin)^(1/(n−1))`), which gives roughly uniform exchange acceptance when heat capacity is roughly constant; (3) execution is **serial on one device** — each cycle steps every replica for `--exchange-interval` steps, then attempts nearest-neighbour swaps on alternating even/odd pair sets so no replica appears in two pairs per cycle.

Sources: [remd.py](examples/parallel_tempering_scratch/remd.py#L2-L43), [remd.py](examples/parallel_tempering_scratch/remd.py#L63-L81), [parallel_tempering_scratch/README.md](examples/parallel_tempering_scratch/README.md#L15-L20)

### The Exchange Loop

The core Metropolis logic is nine lines. Potential energies are read in kJ/mol and paired with the molar Boltzmann constant (`KB_NA = kB·N_A`) so that `β` is in mol/kJ; the swap acceptance criterion is `Δ = (β_i − β_j)(U_i − U_j)`, accepted when `Δ ≥ 0` or when a seeded RNG draw falls below `exp(Δ)`.

```mermaid
flowchart TD
    A["Build system once<br/>engine.build_system(cfg)"] --> B["Geometric ladder<br/>--tmin … --tmax, --nreplicas rungs"]
    B --> C["N Simulations:<br/>shared System, own Integrator/Context"]
    C --> D["Propagate every replica<br/>--exchange-interval steps"]
    D --> E["Pair set alternates:<br/>offset = cycle % 2"]
    E --> F["Per pair (i, i+1):<br/>Δ = (β_i − β_j)(U_i − U_j)"]
    F --> G{"Δ ≥ 0 or<br/>rng < exp(Δ)?"}
    G -- "accept" --> H["Swap coordinates;<br/>rescale velocities ×√(T_new/T_old)"]
    G -- "reject" --> I["Continue"]
    H --> J["Append to remd_remd.log:<br/>cycle, pair, ΔU, accepted"]
    I --> J
    J --> D
```

> [!TIP]
> On acceptance the driver swaps **coordinates** and rescales velocities by `√(T_new/T_old)` — each `Context` therefore stays at a *fixed* temperature for its entire lifetime. Consequently `out/remd_rep00.dcd` *is* the coldest canonical ensemble, `_rep01` the next rung, and so on: the per-temperature trajectories are analysis-ready **without demultiplexing**.

Sources: [remd.py](examples/parallel_tempering_scratch/remd.py#L109-L126), [remd.py](examples/parallel_tempering_scratch/remd.py#L213-L259)

### Interface and Outputs

The `--cycles` default derives from the `md.ini`: total steps per replica = `cycles × exchange-interval`, with `cycles = md_steps // exchange-interval` when omitted. One subtlety handled defensively: if `tcoupl = no` in the config, `tau_t` is `None` and the script falls back to `0.05 ps⁻¹` Langevin friction, since REMD always needs a thermostat. Restart/checkpointing and multi-GPU/MPI are intentionally omitted to keep the loop legible — raise `--cycles` for production and copy the file to add what you need.

| CLI option | Meaning | Default |
| --- | --- | --- |
| `-f md.ini` | Base config: system, dt, friction, device | required |
| `--tmin` / `--tmax` / `--nreplicas` | Geometric ladder endpoints and rung count (K) | required |
| `--exchange-interval` | MD steps between exchange attempts | 1000 |
| `--cycles` | Exchange cycles | `md_steps // exchange-interval` |
| `--seed` | RNG seed for the Metropolis stream | unseeded |

| Output (under `out/`) | Contents |
| --- | --- |
| `remd_repNN.dcd` / `.log` | One fixed-temperature trajectory + aligned log per rung |
| `remd_remd.log` | Per-cycle attempts and per-pair acceptance summary |
| `remd_repNN_final.pdb` | Last frame of each replica (seed for follow-up runs) |
| `remd.psf`, `P0CX28_clean_CA.pdb` | Topology / CG reference from the build step |

Sources: [remd.py](examples/parallel_tempering_scratch/remd.py#L129-L176), [remd.py](examples/parallel_tempering_scratch/remd.py#L163-L165), [parallel_tempering_scratch/README.md](examples/parallel_tempering_scratch/README.md#L42-L63)

## Managed REMD with openmmtools: The Recommended Path

`remd_openmmtools.py` is the "batteries-included" variant: it builds the system identically via `engine.build_system`, then delegates replica management, the Gibbs all-pairs exchange scheme, online free-energy estimation, and NetCDF storage/checkpointing/restart to `openmmtools.multistate.ParallelTemperingSampler`. Five integration points are worth studying, because they generalize to *any* third-party sampler:

1. **Device pinning** — openmmtools creates/destroys contexts through a global `ContextCache` with no per-move platform argument, so the `md.ini` device is honoured by setting `cache.global_context_cache.platform = platform`.
2. **State objects** — a reference `ThermodynamicState` carries the shared `System` at `tmin`; `ParallelTempering` clones it across the ladder, changing only the temperature. All replicas start from the same built coordinates (`SamplerState`).
3. **The MCMC move** — `LangevinDynamicsMove(timestep=cfg.dt, collision_rate=tau_t, n_steps=--exchange-interval, reassign_velocities=False)` is the per-iteration dynamics; this is where the `md.ini` integration parameters re-enter.
4. **Ladder creation** — `sampler.create(thermodynamic_state=…, sampler_states=…, storage=…, min_temperature, max_temperature, n_temperatures)`; `sampler.minimize()` honours the config's `minimize` flag across all replicas.
5. **Log routing** — openmmtools reports iteration progress through the stdlib `logging` module, which the script redirects to `<output_dir>/<outname>.log` so a readable log sits alongside the NetCDF.

Sources: [remd_openmmtools.py](examples/parallel_tempering_openmmtools/remd_openmmtools.py#L2-L35), [remd_openmmtools.py](examples/parallel_tempering_openmmtools/remd_openmmtools.py#L85-L143)

### Outputs and Analysis

Storage lands in a single `MultiStateReporter` NetCDF (`out/remd_remd.nc`) with a checkpoint file (`checkpoint_interval = max(1, cycles // 10)`). The companion `analyze.ipynb` walks the standard REMD diagnostic sequence: run summary → exchange mixing (full state-transition matrix plus per-pair neighbour acceptance) → walker diffusion through temperature space (round trips, occupancy flatness) → potential-energy overlap distributions → MBAR relative free energies of the temperature states → structural exploration by demultiplexing the 300 K ensemble and examining Rg. The programmatic essentials:

```python
from openmmtools.multistate import MultiStateReporter, ParallelTemperingAnalyzer
r = MultiStateReporter("out/remd_remd.nc", open_mode="r")
a = ParallelTemperingAnalyzer(r)
dF, dF_err = a.get_free_energy()                            # MBAR free energies (kT)
mixing, eigenvalues, tau = a.generate_mixing_statistics()   # exchange mixing
```

> Coordinates are stored only every `checkpoint_interval` iterations, so the structural ensemble is coarser than the energy/state records — the notebook handles this asymmetry.

Sources: [parallel_tempering_openmmtools/README.md](examples/parallel_tempering_openmmtools/README.md#L58-L79), [remd_openmmtools.py](examples/parallel_tempering_openmmtools/remd_openmmtools.py#L125-L128), [analyze.ipynb](examples/parallel_tempering_openmmtools/analyze.ipynb#L1-L45)

## Ladder Tuning and Troubleshooting

The tuning protocol is identical for both REMD variants and should be run as a short pilot before committing to production. Target **neighbour exchange acceptance ≈ 0.2–0.4** across the whole ladder, and verify that replicas make several full **round trips** (bottom → top → bottom) — a round trip carries a low-temperature structure up to unfolding temperature and back down to refold, which is the entire point of parallel tempering.

| Symptom | Diagnosis | Remedy |
| --- | --- | --- |
| A pair's acceptance < ~0.2 (typically near a melting transition) | Energy distributions of neighbouring rungs don't overlap | Add replicas there, or narrow `--tmin`/`--tmax` |
| Acceptance uniformly ≫ 0.4 | Ladder spacing finer than needed | Reduce `--nreplicas`; you're wasting replicas |
| No full round trips in `analyze.ipynb` walker traces | Bottleneck somewhere on the ladder | Locate the weak pair via the transition matrix; densify locally |
| Walker stuck at one rung in scratch REMD | Pair set too sparse for the cycle count | Confirm even/odd alternation; increase `--cycles` |

Sources: [parallel_tempering_scratch/README.md](examples/parallel_tempering_scratch/README.md#L61-L63), [parallel_tempering_openmmtools/README.md](examples/parallel_tempering_openmmtools/README.md#L82-L88), [analyze.ipynb](examples/parallel_tempering_openmmtools/analyze.ipynb#L73-L92)

## Simulated Tempering: The Single-Walker Alternative

`simulated_tempering.py` is explicitly documented as **not** replica exchange. It runs *one* copy of the system whose temperature is a dynamical variable: every `--temp-change-interval` steps the walker attempts to hop up/down a geometric ladder, accepting with a Metropolis rule that includes per-temperature free-energy weights, `p_acc = min(1, exp[−(β_n − β_m)U + (g_n − g_m)])`. Unlike the two REMD scripts, this one rides the *full* standard TOPO flow — `build_system` → `setup_simulation` → `attach_reporters` → run → `finalize_simulation` — and then wraps the resulting `Simulation` in `openmm.app.SimulatedTempering` unchanged.

The methodological caveat is the weights `g_k`, which are unknown a priori. Passing `weights=None` (the default here) makes OpenMM learn them adaptively, Wang–Landau style — convenient, but early sampling is not yet canonical while the weights are still moving. For production, learn the weights first (a short run, or a parallel-tempering pass) and then supply them fixed. The end-of-run report prints the visit histogram and learned weight per rung; flat-ish occupancy signals convergence, and a canonical ensemble at one temperature is recovered by filtering trajectory frames against the temperature column of `remd_st.log`.

| | Simulated tempering | Parallel tempering |
| --- | --- | --- |
| Copies | 1 walker | N replicas |
| Weights needed | **Yes** (learned/estimated) | No |
| Device | Single, cheap | N replicas; scales to multi-GPU |
| Output | 1 trajectory, temperature varies | N fixed-temperature ensembles |

> [!TIP]
> Choose simulated tempering when GPU/memory-limited or when a lightweight single-trajectory run suffices; otherwise prefer parallel tempering. And never treat early frames of a `weights=None` run as canonical samples — filter by the temperature column in `remd_st.log` first.

Sources: [simulated_tempering/README.md](examples/simulated_tempering/README.md#L13-L44), [simulated_tempering.py](examples/simulated_tempering/simulated_tempering.py#L75-L98), [simulated_tempering.py](examples/simulated_tempering/simulated_tempering.py#L107-L118)

## Where to Go Next

The compositional handoff these examples exploit — a standard `openmm.System` crossing an API boundary unchanged — is the same mechanism behind the rest of the advanced workflows. To extend the sampler itself with new force terms before handing the system off, study [Custom Force Fields](29-custom-force-fields); for the full documented surface of `build_system`/`setup_simulation`/`attach_reporters`/`finalize_simulation`, see [Python API Usage](30-python-api-usage); to scale the *system* rather than the sampling (non-interacting chain copies), see [Multi-copy Parallelism](13-multi-copy-parallelism); to analyze the resulting fixed-temperature ensembles, continue with [Native Contact Q Analysis](25-native-contact-q-analysis); and for every `md.ini` key these scripts consume (`ref_t`, `tau_t`, `nstxout`, `device`), consult the [md.ini Configuration Reference](11-md-ini-configuration-reference).
