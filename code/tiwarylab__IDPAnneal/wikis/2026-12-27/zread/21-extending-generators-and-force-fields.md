

IDPAnneal is engineered so that its two scientific cores — **where conformations come from** (module 1 pool generators) and **what physics the training simulations use** (module 3 force fields, water models, and MD engines) — are swappable without touching the pipeline contract. This page documents the exact extension seams: the dispatch points, the helper functions every new generator must call, the `.ff` directory convention every new force field must satisfy, and the validation gate for the GPU-accelerated `cupotential` engine. Everything here is verified against the orchestration scripts themselves, not assumed.

Sources: [schema.md](shared/schema.md#L27-L35), [multitemp_aamd/README.md](multitemp_aamd/README.md#L74-L76)

## Where the Extension Points Live

The framework has exactly two plug-in surfaces, one per module boundary. In **module 1**, the per-sequence run file carries a `cgmd` key whose value is matched by a `case` statement in `run_pool.sh`; each match dispatches to a shell function that wraps one coarse-grained engine. In **module 3**, a single `forcefield:` key names a self-contained GROMACS force-field directory, and an `engine:` key selects between OpenMM backends. Neither surface requires changes to downstream modules — clustering, MD, and learning only consume the documented output artifacts.

```mermaid
flowchart TB
    subgraph M1["Module 1: conformation pool generators"]
        RY["run.yaml (cgmd key)"] --> DP["run_cgmd() case dispatch"]
        DP --> G1["run_calvados()"]
        DP --> G2["run_hpsss()"]
        DP --> G3["run_yourgen()  <- yours"]
        G1 --> OUT["generator sub-dir:<br/>traj_AA.dcd + top_AA.pdb"]
        G2 --> OUT
        G3 --> OUT
        OUT --> CL["clustering consumes the pool"]
    end
    subgraph M3["Module 3: force fields + engines"]
        SY["sim.yaml keys:<br/>forcefield / water_select / engine"] --> SU["setup_system.sh<br/>(pdb2gmx, solvate, ions)"]
        FF["forcefields/name.ff/"] --> SU
        SU --> GRO["system.gro + system.top"]
        GRO --> ENG["OpenMM engine:<br/>stock or cupotential"]
    end
    CL --> M3
```

The `cgmd` value in the run file is the single registration point for a generator: `run.template.yaml` documents the accepted values inline (`calvados | hps-ss | empty to skip`), and `run_cgmd()` routes each value to its wrapper function, erroring out on anything unknown. Adding a generator therefore means adding one YAML value plus one `case` branch — nothing else in the module knows about generator identity.

Sources: [run.template.yaml](conformation_pool_generation/run.template.yaml#L20), [run_pool.sh](conformation_pool_generation/run_pool.sh#L184-L194)

On the force-field side, the `forcefield` key is explicitly documented as a *folder name* under `forcefields/`, which makes the plug-in protocol trivial: drop in a directory, point the key at it. The `engine` key sits beside it in the same config and selects the OpenMM backend (`stock` by default, `cupotential` as an opt-in NVIDIA-plugin path).

Sources: [sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L4-L8), [sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L20-L23)

## The Generator Contract

Every generator — whether it emits all-atom structures directly (ColabFold) or produces coarse-grained trajectories that must be backmapped (CALVADOS, HPS*SS) — lands on the same deliverable: a per-generator subdirectory under `conformation_pool/` containing `traj_AA.dcd` + `top_AA.pdb`. The AF2 branch is the one exception in *naming* only, writing `AF2sample.dcd` + `AF2sample_top.pdb` per MSA depth. This uniformity is what lets clustering treat all sources as one pool.

Sources: [schema.md](shared/schema.md#L27-L35), [run_pool.sh](conformation_pool_generation/run_pool.sh#L10-L15)

The lifecycle every generator wrapper must follow is fixed. The steps are not suggestions: `check-collision` enforces the repo-wide no-overwrite policy, `finalize-cg2all` is the post-backmap validation, and `warn-downstream` is what keeps staged re-runs honest.

```mermaid
flowchart TD
    A["check-collision (stage dir, --force)"] -->|ok| B["prepare engine inputs from run FASTA"]
    A -->|stop| Z["abort: outputs already exist"]
    B --> C["run CG engine with per-run config YAML"]
    C --> D["convert_cg2all --cg CalphaBasedModel"]
    D --> E["finalize-cg2all: verify traj_AA.dcd + top_AA.pdb"]
    E --> F{"STANDARDIZE=1 ?"}
    F -->|yes| G["amber-standardize (amber14 addH, canonical order)"]
    F -->|no| H["warn-downstream staleness check"]
    G --> H
```

Each step maps to a helper subcommand invoked through the shared `helper.py` CLI (the shell dispatches into Python via subcommands rather than importing it). The three you must never skip:

| Contract call | Purpose | Failure mode if skipped |
|---|---|---|
| `check-collision <dir> [--force]` | Returns `ok`/`stop`; `--force` clears the stage dir first | Overwrites prior results silently, breaking run reproducibility |
| `finalize-cg2all <dir>` | Loads `traj_AA.dcd` + `top_AA.pdb`, reports frames/atoms, raises if missing | Downstream clustering hits a corrupt or absent ensemble with no early signal |
| `warn-downstream <run_root> <module>` | Prints stale-module warning if later outputs exist | Silent staleness: old MD results appear to correspond to the new pool |

Sources: [helper.py](conformation_pool_generation/helper.py#L41-L55), [helper.py](conformation_pool_generation/helper.py#L58-L70), [helper.py](conformation_pool_generation/helper.py#L382-L391)

The collision policy is module-wide, not generator-specific: an absent output directory is created and run; an existing non-empty one stops the stage with a warning unless `--force` is passed, and `--force` replaces only the selected stage's outputs. Record-keeping rides along automatically — each generator wrapper snapshots its config YAML via `record_config` (e.g., `hpsss.used.yaml`, `calvados.used.yaml`) before running, and the run file itself is copied to `run.used.yaml`.

Sources: [schema.md](shared/schema.md#L70-L76), [run_pool.sh](conformation_pool_generation/run_pool.sh#L64-L81)

## Adding a New Coarse-Grained Generator: Step by Step

The best template is HPS*SS, because it is the most recently added engine and exercises every contract step: a separate micromamba environment, a config-driven Python driver, HOOMD-blue simulation, cg2all backmapping, and the full finalize/standardize/warn chain. Its driver script is deliberately thin — all parameters arrive via `--config` YAML with `cfg.get(...)` defaults, and the physics library (`hpsss_lib.py`) is separated from the orchestration, which is the layout you should copy.

Sources: [run_hpsss.py](conformation_pool_generation/hps_ss/run_hpsss.py#L1-L14), [run_hpsss.py](conformation_pool_generation/hps_ss/run_hpsss.py#L26-L40)

Follow the flow below; each node corresponds to a concrete file edit described after it.

```mermaid
flowchart TD
    S1["1. envs/yourgen.yml<br/>install.sh builds tools/yourgen/env"] --> S2["2. config/yourgen.default.yaml<br/>(init_run.sh copies it into each run)"]
    S2 --> S3["3. run_cgmd(): add case branch"]
    S3 --> S4["4. run_yourgen() wrapper:<br/>check-collision, record_config, engine, backmap"]
    S4 --> S5["5. finalize-cg2all + amber-standardize + warn-downstream"]
    S5 --> S6["6. run.template.yaml: document new cgmd value"]
```

**Step 1 — Environment.** Every generator owns a micromamba environment built under `tools/<name>/env` by `install.sh`; the wrapper locates them by path (`HPSSS_ENV="$TOOLS/hpsss/env"`). Add `envs/yourgen.yml` and a build step, mirroring how `hpsss.yml` and the HOOMD v2 environment are wired.

Sources: [run_pool.sh](conformation_pool_generation/run_pool.sh#L27-L45)

**Step 2 — Config default.** Per-run config lives at `$RUN_ROOT/config/<name>.yaml`, created from `config/<name>.default.yaml` when the run is initialized. `run_pool.sh` hard-checks all three existing YAMLs before doing any work — your new generator's YAML must be added to that list or every run will abort with `missing config`. This config-form is also documented in the configuration reference: working copies are gitignored, defaults are tracked.

Sources: [run_pool.sh](conformation_pool_generation/run_pool.sh#L64-L81), [CONFIG.md](CONFIG.md#L10-L24)

**Step 3 — Dispatch.** Extend the `case` statement. The unknown-value branch currently errors with a hint listing both shipped engines, so update that message too:

| Before (dispatch) | After (dispatch) |
|---|---|
| `"" )  … SKIP`<br>`calvados ) run_calvados ;;`<br>`hps-ss ) run_hpsss ;;`<br>`* ) ERROR: unknown cgmd '...'` | `"" )  … SKIP`<br>`calvados ) run_calvados ;;`<br>`hps-ss ) run_hpsss ;;`<br>`yourgen ) run_yourgen ;;`<br>`* ) ERROR: unknown cgmd (use calvados, hps-ss, yourgen)` |

Sources: [run_pool.sh](conformation_pool_generation/run_pool.sh#L184-L194)

**Step 4 — The wrapper function.** Copy the `run_hpsss` skeleton: check collision on `$BASE/<yourgen>`, materialize whatever input format your engine needs from the run FASTA (HPS*SS writes a one-letter `sequence.dat`), invoke the engine under its environment with the per-run YAML, then `record_config` and backmap. The CALVADOS wrapper shows the minimal backmap call: `convert_cg2all --cg CalphaBasedModel` writing `traj_AA.dcd`/`top_AA.pdb` directly into the stage dir.

Sources: [run_pool.sh](conformation_pool_generation/run_pool.sh#L149-L183), [run_pool.sh](conformation_pool_generation/run_pool.sh#L195-L219)

**Step 5 — Close the contract.** `finalize-cg2all` validates the deliverable pair, the optional `amber-standardize` runs under `STANDARDIZE=1`, and `warn-downstream` closes the wrapper. The stage-level `case "$STAGE"` at the bottom of `run_pool.sh` needs no changes — your function is reached through `run_cgmd` regardless of whether users invoke stage `cgmd` or `all`.

Sources: [run_pool.sh](conformation_pool_generation/run_pool.sh#L195-L219), [run_pool.sh](conformation_pool_generation/run_pool.sh#L221-L228)

**Step 6 — SLURM path comes free.** `submit.sbatch` forwards all arguments to `run_pool.sh` and passes `STANDARDIZE`/`MINIMIZE` through the environment, and it GPU-probes nodes before committing hours of compute (because CALVADOS runs on OpenMM/CUDA). As long as your wrapper is invoked through the same argument convention, cluster submission works without any edit — but if your engine needs a different GPU resource profile, adjust the `#SBATCH` header rather than the wrapper.

Sources: [submit.sbatch](conformation_pool_generation/submit.sbatch#L1-L17), [submit.sbatch](conformation_pool_generation/submit.sbatch#L35-L46)

> [!TIP]
> The backmap step is the real portability boundary, not the CG engine. cg2all reconstructs all-atom structure from a *Cα-based* coarse-grained model, so your generator must emit per-residue bead trajectories (one bead per residue, CA-named) before `convert_cg2all` will accept them — this is exactly what `calvados-pre` (unwrap, center, rename beads to CA) does for CALVADOS and `backmap_hpsss.py` does for HPS*SS. Budget a preprocessing function like these for your engine.

## The Standardization Gate: Why All Branches End Up Amber14

With `STANDARDIZE=1`, every generator's output is re-topologized under **amber14** (`amber14-all.xml`): each frame passes through PDBFixer (missing heavy atoms incl. terminal OXT, hydrogens at pH 7.0) and OpenMM Modeller semantics, producing the identical atom set, names, and order across the AF2 branch and every CG-backmapped branch. The canonical order is enforced by sorting on `(residue index, atom name)` after addH — so the pool is atom-for-atom comparable, which is what makes pooled clustering across generators valid. `MINIMIZE=1` additionally energy-minimizes each frame; it is off by default so sampled geometry is preserved and only protonation is standardized.

Sources: [helper.py](conformation_pool_generation/helper.py#L235-L247), [helper.py](conformation_pool_generation/helper.py#L299-L311), [schema.md](shared/schema.md#L33-L35)

A new generator should not try to reproduce this logic — call `amber-standardize` through the helper and let the shared gate do the work. Note the asymmetry this creates in your own testing: your raw engine output may have arbitrary atom naming, and that is fine, because standardization is the last writer of the deliverable.

Sources: [helper.py](conformation_pool_generation/helper.py#L235-L247)

## Adding a Force Field

Module 3 consumes force fields through a deliberately boring convention: `forcefields/<name>.ff/` is a **self-contained GROMACS force-field directory** (the standard `.itp`/`.rtp`/`.hdb`/`.atp`/`.tdb` anatomy, plus every water model it supports as its own `.itp` and a `watermodels.dat` index). Six IDP-optimized force fields ship in-tree; the README's extension instruction is one line: *add more here and point `forcefield:` at them*.

Sources: [multitemp_aamd/README.md](multitemp_aamd/README.md#L21-L26), [multitemp_aamd/README.md](multitemp_aamd/README.md#L74-L76)

The shipped set, for orientation on what "IDP-optimized" means in practice (water scaling, side-chain scaling, low-complexity corrections):

| Directory | Physics |
|---|---|
| `amber03ws` | Amber03w with protein-water interactions scaled (Best et al. 2014); the validated default; includes Luo & Roux (2010) K⁺ parameters |
| `amber03w-sc` | Amber03w with side-chain-water scaling (Phan et al. 2025) |
| `amber99sbws-STQp` | Water-scaled ff99SB variant (Phan et al. 2025) |
| `amber99sbws` | ff99SBws, water-scaled ff99SB (Best et al. 2014) |
| `amber99sbws-stq` | ff99SBws + polar-residue (STQ) corrections for low-complexity IDPs (Tang et al. 2020) |
| `a99SBdisp` | a99SB-disp (Robustelli et al. 2018) with its own TIP4P-D-based water |

Sources: [multitemp_aamd/README.md](multitemp_aamd/README.md#L28-L35)

**Procedure.** (1) Place your force field at `multitemp_aamd/forcefields/<name>.ff/`. (2) Set `forcefield: <name>` in `config/sim.yaml` — the key's contract is literally "folder name under forcefields/". (3) Choose its water with `water_select` by name and set `water_gmx` to the matching solvent box coordinate file for `gmx solvate`. (4) Leave `ff_select: 1`, which selects the *local* `.ff` passed to the setup script. `setup_system.sh` makes the directory visible to GROMACS by symlinking it into the working directory (`ln -sf "$FFDIR/${FF}.ff" "./${FF}.ff"`) because `pdb2gmx` searches the CWD, then pipes the force-field and water menu selections into `pdb2gmx`.

Sources: [sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L4-L8), [sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L10-L17), [setup_system.sh](multitemp_aamd/gmx/setup_system.sh#L12-L13), [setup_system.sh](multitemp_aamd/gmx/setup_system.sh#L37-L41)

**The water-model trap this design exists to prevent.** Water models are selected by *name*, and the pdb2gmx menu number is derived at runtime from your force field's own `watermodels.dat` via awk. This matters because menu positions differ per force field — `tip4p2005s` is entry #5 in `amber03ws` but #8 in the `amber99sbws-*` family — so a hardcoded number silently solvates with the wrong water when you switch force fields. A numeric `water_select` still works (backward compatibility), but treat it as a footgun. Adding a water model to your force field means adding its `.itp` and one line to that force field's `watermodels.dat` (first whitespace-delimited token = the selection name); see `amber03ws.ff/watermodels.dat` for the format — eight water models from TIP3P through TIP4P/2005s.

Sources: [setup_system.sh](multitemp_aamd/gmx/setup_system.sh#L17-L35), [watermodels.dat](multitemp_aamd/forcefields/amber03ws.ff/watermodels.dat#L1-L9), [CONFIG.md](CONFIG.md#L120-L124)

> [!TIP]
> Before trusting a newly dropped-in force field end to end, run one center through GROMACS prep and inspect the `pdb2gmx` interactive echo in the log (`[setup] water '<name>' -> menu #N for <name>.ff`) — it prints the resolved menu number, which is your cheapest verification that `watermodels.dat` and `water_select` agree.

## Extending the MD Engine: The cupotential Path

The `engine` key selects how production dynamics run: `stock` (standard OpenMM, default) or `cupotential` (NVIDIA cuPotential plugin, roughly 2× on GPU). Engine selection is a *first-run commitment*: `setup.sh` bakes the engine into each cell's SLURM script and locks it in an `.engine` file, and stock/cupotential checkpoints are **not interchangeable** — a run keeps its engine across all resumes. For campaigns started before this key existed, add `engine: stock` to `sim.yaml` before re-running `setup.sh`.

Sources: [sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L20-L23), [multitemp_aamd/README.md](multitemp_aamd/README.md#L62-L68)

The reason cupotential is not transparently applicable to every force field is topology encoding. Water-scaled force fields like `amber03ws` carry NBFIX-style pairwise corrections (`nonbond_params` in the GROMACS topology), which OpenMM loads as a **tabulated** `CustomNonbondedForce` (acoef/bcoef tables) — something the plugin cannot accelerate. `cupotential_convert.py` rebuilds that interaction analytically and fuses it with Coulomb into one `nv.NonbondedForce`:

| Concern | How the converter handles it |
|---|---|
| Uniform hub scaling (protein–water λ) | Detected automatically as the median hub ratio; encoded as one multiplicative lambda in the analytic expression |
| Non-uniform overrides (e.g., ion pairs where C6 and C12 scale differently) | Emitted as explicit per-pair A/B correction terms |
| Lorentz–Berthelot baseline | All remaining pairs stay LB; deviations are detected against `rtol=1e-6` |
| NPT | Pass `box_safety` (e.g. 1.15) so the fused force stays valid under an active barostat |

Sources: [cupotential_convert.py](multitemp_aamd/openmm/cupotential_convert.py#L1-L12), [cupotential_convert.py](multitemp_aamd/openmm/cupotential_convert.py#L32-L77), [cupotential_convert.py](multitemp_aamd/openmm/cupotential_convert.py#L80-L100)

This machinery is validated for `amber03ws` only. For any other force field you must run the built-in equivalence check — `run_production_cupotential.py -f system --check` — which compares total potential energy of the tabulated (reference) system against the rebuilt analytic system on identical coordinates and prints the relative error. The adoption rule: use cupotential only if relative error is ≲1e-6; otherwise stay on `engine: stock`.

Sources: [multitemp_aamd/README.md](multitemp_aamd/README.md#L70-L72), [cupotential_convert.py](multitemp_aamd/openmm/cupotential_convert.py#L103-L130)

> [!TIP]
> The `check_lj` gate is per-force-field, not per-run: passing it once for a given `.ff` validates the *conversion math*, but the `.engine` lock still binds it to whichever runs adopt cupotential. If you enable cupotential for a new force field, validate before launching any production array — a mid-campaign engine switch is impossible without invalidating checkpoints.

## Extension Checklist and Pitfalls

| Symptom | Cause | Fix |
|---|---|---|
| `ERROR: unknown cgmd '...'` at dispatch | Run-file value has no `case` branch | Add branch + wrapper; update the error hint |
| `ERROR: missing config/yourgen.yaml` | Generator YAML not among the checked configs | Ship `config/yourgen.default.yaml` and add it to the check list |
| `ERROR: water model '...' not in watermodels.dat` | `water_select` names a water your `.ff` doesn't ship | Add the water `.itp` + `watermodels.dat` line, or pick a shipped water |
| Wrong solvent after force-field switch | Numeric `water_select` (position-dependent) | Always select water by name |
| `[collision] ... already has outputs` | Stage dir non-empty | Use `--force` or a different `--run-id` |
| `[stale] downstream outputs ...` | Re-ran an upstream stage | Expected warning; downstream dirs are *not* deleted — re-run them deliberately |
| cupotential rel error > 1e-6 | Non-`amber03ws` FF with NBFIX the converter can't reproduce | Stay on `engine: stock` for that force field |
| `engine` missing on a legacy run | Key added after the run was created | Add `engine: stock` to its `sim.yaml`, then re-run `setup.sh` |

Sources: [run_pool.sh](conformation_pool_generation/run_pool.sh#L184-L194), [run_pool.sh](conformation_pool_generation/run_pool.sh#L64-L81), [setup_system.sh](multitemp_aamd/gmx/setup_system.sh#L17-L35), [helper.py](conformation_pool_generation/helper.py#L41-L55), [helper.py](conformation_pool_generation/helper.py#L58-L70), [multitemp_aamd/README.md](multitemp_aamd/README.md#L70-L72)

One design note to internalize before you extend anything: the framework's philosophy is that **logic lives in the helper, orchestration lives in the shell, and nothing is hardcoded in wrappers**. Generator wrappers are sequencers; force fields are data. If you find yourself writing engine-specific physics in `run_pool.sh` or hand-editing generated config files (the way `write-calvados-config` edits CALVADOS's generated YAML line-by-line to inject AUTO simulation lengths), push that logic into `helper.py` as a subcommand instead, so the next extension inherits it.

Sources: [helper.py](conformation_pool_generation/helper.py#L1-L15), [helper.py](conformation_pool_generation/helper.py#L135-L159), [helper.py](conformation_pool_generation/helper.py#L411-L516)

## Where to Go Next

- Understand how the outputs your new generator produces flow through the rest of the system: [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow)
- The shipped generators in depth: [Conformational Pool Generators](7-conformational-pool-generators) and [Coarse-Grained MD and Backmapping](8-coarse-grained-md-and-backmapping)
- The physics rationale behind the shipped `.ff` set: [IDP Force Fields and Water Models](11-idp-force-fields-and-water-models)
- Restart semantics your engine choice interacts with: [Restart-Safe Production and MD Engines](12-restart-safe-production-and-md-engines)
- Every config key your extension touches: [Configuration Reference](18-configuration-reference)