

This page documents the physics layer of the multi-temperature all-atom MD module: the six IDP-ready GROMACS force fields shipped under `multitemp_aamd/forcefields/`, the water models each one carries, how the protein–water scaling is actually encoded in the parameter files, and how a force field choice propagates through GROMACS preparation into the OpenMM production engines. It sits between [MD Campaign Orchestration](10-md-campaign-orchestration) (which launches the campaign) and [Restart-Safe Production and MD Engines](12-restart-safe-production-and-md-engines) (which covers the engines themselves).

## Why IDPs Need Specialized Force Fields

Fixed-charge biomolecular force fields were parameterized against folded proteins, and they systematically over-stabilize intramolecular contacts, causing IDPs to collapse into compact globules. The *water-scaled* family solves this by strengthening protein–water Lennard-Jones attraction (≈1.1×) so that the solvent competes more effectively with intramolecular contacts, while a99SB-disp takes the alternative route of re-parameterizing dispersion against both folded and disordered ensembles. IDPAnneal therefore ships a portfolio of these parameterizations rather than a single "correct" one, because the right choice depends on the sequence and the observables you need to reproduce.

Sources: [README.md](multitemp_aamd/README.md#L18-L25)

## The Six Shipped Force Fields

Each entry under `multitemp_aamd/forcefields/<name>.ff/` is a **self-contained GROMACS force field**: it carries its own `forcefield.itp`, `ffnonbonded.itp`, `ffbonded.itp`, residue topology (`aminoacids.rtp`), build/terminate databases, `watermodels.dat`, one topology file per supported water model, and ion definitions. Nothing is imported from the GROMACS installation, so versions are frozen and reproducible per run. The shipped portfolio covers both scaling strategies on two Amber base fields:

| Force field | Base | Modification | Water shipped | Ions |
|---|---|---|---|---|
| `amber03ws` | Amber03w | protein–water ×1.1 (Best et al. 2014) — **the default, used for validated runs** | TIP4P/2005 + scaled **TIP4P/2005s** (recommended) + 6 more | Luo & Roux 2010 Na/Cl/**K** |
| `amber03w-sc` | Amber03w | side-chain–water scaled +10% (Phan et al. 2025) | TIP4P/2005 + TIP4P/2005s + 6 more | Luo & Roux Na/Cl |
| `amber99sbws` | ff99SB | protein–water ×1.1 (Best et al. 2014) | TIP4P/2005 + TIP4P/2005s + 4-point set | stock Amber Na/Cl |
| `amber99sbws-stq` | ff99SBws | polar-residue (S/T/Q) corrections for low-complexity IDPs (Tang et al. 2020) | TIP4P/2005 + TIP4P/2005s + 6 more | stock Amber Na/Cl |
| `amber99sbws-STQp` | ff99SBws | newer STQ variant (Phan et al. 2025) | TIP4P/2005 + TIP4P/2005s + 6 more | Luo & Roux Na/Cl |
| `a99SBdisp` | ff99SB | fully re-parameterized dispersion (Robustelli et al. 2018) | **only** its own TIP4P-D-based `a99SBdisp_water` | — |

Every directory embeds a citation in its `forcefield.doc`, so provenance travels with the parameters: the amber variants trace back to the ffamber ports (Sorin & Pande 2005) with the specific modification named in the header line, and a99SBdisp cites the Robustelli/Piana/Shaw PNAS paper directly.

Sources: [README.md](multitemp_aamd/README.md#L27-L34), [forcefield.doc](multitemp_aamd/forcefields/amber03ws.ff/forcefield.doc#L1-L14), [forcefield.doc](multitemp_aamd/forcefields/a99SBdisp.ff/forcefield.doc#L1-L10)

The lineage of the portfolio:

```mermaid
graph TD
    A99SB["ff99SB<br/>(Hornak et al. 2006)"] -->|"Best & Hummer 2009<br/>water-scaled"| WS["amber99sbws"]
    WS -->|"STQ polar corrections<br/>Tang et al. 2020"| STQ["amber99sbws-stq"]
    WS -->|"newer STQ variant +<br/>Luo & Roux ions"| STQP["amber99sbws-STQp<br/>(Phan et al. 2025)"]
    A99SB -->|"dispersion re-parameterized<br/>Robustelli et al. 2018"| DISP["a99SBdisp<br/>TIP4P-D-based water"]
    A03["Amber03w"] -->|"protein–water ×1.1<br/>Best et al. 2014"| WS3["amber03ws<br/>(default)"]
    WS3 -->|"side-chain–water ×1.1<br/>duplicate atom types"| SC["amber03w-sc<br/>(Phan et al. 2025)"]
```

Sources: [forcefield.doc](multitemp_aamd/forcefields/amber99sbws.ff/forcefield.doc#L1-L2), [forcefield.doc](multitemp_aamd/forcefields/amber99sbws-stq.ff/forcefield.doc#L1-L2), [forcefield.doc](multitemp_aamd/forcefields/amber99sbws-STQp.ff/forcefield.doc#L1-L2), [forcefield.doc](multitemp_aamd/forcefields/amber03w-sc.ff/forcefield.doc#L1)

## Anatomy of a Water-Scaled Parameterization

The 1.1× protein–water scaling is encoded with a two-trick pattern in `ffnonbonded.itp` that is worth understanding before you touch anything. GROMACS combines atom types with Lorentz–Berthelot mixing (ε<sub>ij</sub> = √(ε<sub>i</sub>ε<sub>j</sub>)), so defining a dedicated water oxygen type `OW_tip4p2005s` with ε = 9.3762658e-01 instead of the plain TIP4P/2005 value 7.74898e-01 multiplies every protein–water pair's ε by √1.21 = **1.1**. A `[ nonbond_params ]` block then explicitly overrides the pairs that must *not* be scaled — restoring the unscaled value for water–water, and supplying explicit water–ion and ion–ion pairs (amber03ws even annotates this invariant in plain text: *"water-water and water-ion interactions are unscaled"*).

Sources: [ffnonbonded.itp](multitemp_aamd/forcefields/amber03ws.ff/ffnonbonded.itp#L70-L71), [ffnonbonded.itp](multitemp_aamd/forcefields/amber03ws.ff/ffnonbonded.itp#L85-L100), [ffnonbonded.itp](multitemp_aamd/forcefields/amber99sbws-stq.ff/ffnonbonded.itp#L68-L69)

The variants differ in how far they push this machinery. `amber03w-sc` cannot express side-chain-only scaling with one water type, so it adds **duplicate atom types** (13 types suffixed `x`: `Nx`, `CTx`, `CAx`, `HCx`, … with identical Lennard-Jones to their bases) that the residue topology then assigns to backbone/side-chain atoms; each duplicate gets its own explicit scaled pair with `OW_tip4p2005s`. The `stq` variants instead modify polar-residue parameters, and differ in ion handling: `-stq` keeps the stock Amber Na/Cl Lennard-Jones, while `-STQp` swaps in the Luo & Roux (2010) Na/Cl parameters and pairs. `a99SBdisp` needs none of this — its water was re-optimized (TIP4P-D with increased C6) to work with the corrected dispersion, hence the single-entry water menu.

Sources: [ffnonbonded.itp](multitemp_aamd/forcefields/amber03w-sc.ff/ffnonbonded.itp#L59-L72), [ffnonbonded.itp](multitemp_aamd/forcefields/amber03w-sc.ff/ffnonbonded.itp#L103-L122), [ffnonbonded.itp](multitemp_aamd/forcefields/amber99sbws-STQp.ff/ffnonbonded.itp#L82-L92), [ffnonbonded.itp](multitemp_aamd/forcefields/amber99sbws-stq.ff/ffnonbonded.itp#L80-L87), [watermodels.dat](multitemp_aamd/forcefields/a99SBdisp.ff/watermodels.dat#L1-L2)

**Ion parameterization is a real physical choice, not a detail.** The `amber03ws` line replaces the stock parm99 Na, Cl, *and K* Lennard-Jones values (left in place but commented out) with Luo & Roux 2010 parameters — the README specifically calls out its Luo & Roux potassium — and defines explicit `OW_tip4p2005s`–Na/Cl/K plus Na–Cl/K–Cl cross terms. Since IDP salt concentration (`salt_conc`) drives ion placement during prep, changing force fields can silently change your ion physics. Note also that `amber99sbws.ff` ships water *topology* files only for the 4-point family (`tip4p2005`, `tip4p2005s`, `tip4pew`, `tip5p`) even though its `watermodels.dat` advertises eight models — its practical pairing is the TIP4P set.

Sources: [ffnonbonded.itp](multitemp_aamd/forcefields/amber03ws.ff/ffnonbonded.itp#L33-L36), [ffnonbonded.itp](multitemp_aamd/forcefields/amber03ws.ff/ffnonbonded.itp#L56-L57), [ions.itp](multitemp_aamd/forcefields/amber03ws.ff/ions.itp#L1-L89), [watermodels.dat](multitemp_aamd/forcefields/amber99sbws.ff/watermodels.dat#L1-L9)

**TIP4P/2005s itself is a 4-site rigid model**: `tip4p2005s.itp` defines the SOL moleculetype with a zero-mass virtual site (MW) carrying −1.1128 e, SETTLE geometry constraints, and the virtual-site construction comment documenting how TIP4P/2005's dummy position differs from plain TIP4P — only the oxygen ε differs between the 2005 and 2005s flavors.

Sources: [tip4p2005s.itp](multitemp_aamd/forcefields/amber03ws.ff/tip4p2005s.itp#L1-L14)

## Selecting a Force Field and Water Model

Selection is pure configuration — five keys in `config/sim.yaml` (created from `sim.default.yaml`), read by `setup.sh` and baked into the prep artifacts:

| Key | Meaning | Default example |
|---|---|---|
| `forcefield` | Directory name under `forcefields/` | `amber03ws` |
| `water` | Water model written into the topology | `tip4p2005s` |
| `water_gmx` | `-cs` solvent box coordinate file for `gmx solvate` | `tip4p` |
| `ff_select` | pdb2gmx force-field menu number (1 = the local `.ff`) | `1` |
| `water_select` | Water-model **name**; menu number derived automatically (a bare number is accepted for backward compatibility) | `tip4p2005s` |
| `salt_conc` / `box_dist` | NaCl molarity (M) / octahedron `-d` padding (nm) | `0.15` / `1.2` |

Sources: [sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L1-L19), [CONFIG.md](CONFIG.md#L110-L128), [README.md](multitemp_aamd/README.md#L36-L39)

> [!TIP]
> The pdb2gmx water menu numbers are **not stable across force fields**: `tip4p2005s` is entry **#5** in the amber03 family's `watermodels.dat` but entry **#8** in the amber99sbws family. Always select by name via `water_select`; `setup_system.sh` resolves the number with an awk lookup against the chosen field's `watermodels.dat` and fails fast with `ERROR: water model 'X' not in ...` if the name doesn't exist there.

Sources: [watermodels.dat](multitemp_aamd/forcefields/amber03ws.ff/watermodels.dat#L1-L9), [watermodels.dat](multitemp_aamd/forcefields/amber99sbws.ff/watermodels.dat#L1-L9), [setup_system.sh](multitemp_aamd/gmx/setup_system.sh#L40-L46)

Water menu layout per family:

| Menu # | `amber03ws` / `amber03w-sc` | `amber99sbws` / `-stq` / `-STQp` | `a99SBdisp` |
|---|---|---|---|
| 1 | tip3p | tip3p | **a99SBdisp_water** |
| 2 | tip4p | tip4p | — |
| 3 | tip4pew | tip4pew | — |
| 4 | tip4p2005 | tip5p | — |
| 5 | **tip4p2005s** | spc | — |
| 6 | tip5p | spce | — |
| 7 | spc | tip4p2005 | — |
| 8 | spce | **tip4p2005s** | — |

Sources: [watermodels.dat](multitemp_aamd/forcefields/amber03ws.ff/watermodels.dat#L1-L9), [watermodels.dat](multitemp_aamd/forcefields/amber99sbws-stq.ff/watermodels.dat#L1-L9)

The selection → topology flow, end to end:

```mermaid
flowchart TD
    A["config/sim.yaml<br/>forcefield / water / water_select / ff_select"] --> B["setup.sh reads keys via ycfg<br/>and records sim.used.yaml"]
    B --> C["prep_array.sl templated with<br/>__FF__ __WATER__ __WATSEL__"]
    C --> D["setup_system.sh, one cluster center"]
    D --> E["ln -sf forcefields/&lt;ff&gt;.ff ./&lt;ff&gt;.ff<br/>(visible to pdb2gmx in CWD)"]
    E --> F["awk: water_select name → menu #<br/>in &lt;ff&gt;.ff/watermodels.dat"]
    F --> G["gmx pdb2gmx<br/>(echo ff_select; echo water_menu#)"]
    G --> H["editconf (octahedron, box_dist) →<br/>solvate (water_gmx box) → genion (salt_conc)"]
    H --> I["system.gro + system.top<br/>force field now frozen in the topology"]
    I --> J["OpenMM production dirs T_&lt;temp&gt;/<br/>receive their own .ff symlink"]
```

Sources: [setup.sh](multitemp_aamd/setup.sh#L77-L81), [setup.sh](multitemp_aamd/setup.sh#L107-L113), [setup.sh](multitemp_aamd/setup.sh#L120-L124), [setup_system.sh](multitemp_aamd/gmx/setup_system.sh#L25-L26), [setup_system.sh](multitemp_aamd/gmx/setup_system.sh#L48-L53)

Two naming details worth knowing when debugging prep output: the intermediate files embed both choices (`fileroot="${proot}_${FF}_${WATER}"`), and the pipeline distinguishes the pdb2gmx topology water (`water`, e.g. `tip4p2005s`, resolved through the `.ff`'s `tip4p2005s.itp`) from the solvate box coordinates (`water_gmx`, e.g. GROMACS's `tip4p.gro`) — they are related but not the same file.

Sources: [setup_system.sh](multitemp_aamd/gmx/setup_system.sh#L23-L24), [setup_system.sh](multitemp_aamd/gmx/setup_system.sh#L58-L61), [sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L4-L6)

## Force Field ↔ OpenMM Engine Interplay

Prep runs **once per center** and all temperatures share its output: `system.gro` + `system.top`, in which the force field is already baked in. OpenMM never re-reads the `.ff` directory to *build* the system — but it does need it to *parse* the topology, because `app.GromacsTopFile` resolves `#include "amber03ws.ff/forcefield.itp"` relative to `includeDir='.'`. That is precisely why `setup.sh` symlinks the chosen `.ff` into every per-temperature production directory; delete that symlink and the run cannot load its own topology.

Sources: [README.md](multitemp_aamd/README.md#L117-L120), [setup.sh](multitemp_aamd/setup.sh#L107-L113), [run_production_cupotential.py](multitemp_aamd/openmm/run_production_cupotential.py#L53-L56)

The scaling machinery has one more consequence on the GPU side. A topology containing `[ nonbond_params ]` (pair-specific Lennard-Jones) loads in OpenMM as a *tabulated* `CustomNonbondedForce` — which the optional **cuPotential** engine cannot accelerate. `cupotential_convert.py` therefore rebuilds the interaction analytically: it detects the uniform hub (water→protein) scaling factor λ from the pair table, encodes it as a multiplicative term, and adds explicit per-pair corrections for the remaining overrides (ion pairs, whose C6 and C12 scale differently). The rebuild reproduces the tabulated LJ to single-precision roundoff — but only if validated.

Sources: [cupotential_convert.py](multitemp_aamd/openmm/cupotential_convert.py#L1-L19), [cupotential_convert.py](multitemp_aamd/openmm/cupotential_convert.py#L14-L17)

> [!TIP]
> cuPotential is **tested with `amber03ws` only**. For any other force field, run `run_production_cupotential.py -f system --check` first and adopt the `cupotential` engine only if the relative error is ~1e-6 or less — otherwise keep `engine: stock`. Since stock and cupotential checkpoints are not interchangeable, the engine is locked per run on first setup.

Sources: [README.md](multitemp_aamd/README.md#L57-L66), [run_production_cupotential.py](multitemp_aamd/openmm/run_production_cupotential.py#L83-L85)

The engine-facing comparison in one view:

| Aspect | `amber03ws`-type scaled fields | `a99SBdisp` |
|---|---|---|
| Pair-specific LJ in topology | Yes (`[ nonbond_params ]`) | No |
| OpenMM load path | Tabulated CustomNonbondedForce | Standard NonbondedForce |
| cupotential conversion | Required (`convert_to_cupotential`) | Not needed |
| Water menu | 8 entries, `tip4p2005s` recommended | 1 entry (its own water) |

Sources: [cupotential_convert.py](multitemp_aamd/openmm/cupotential_convert.py#L1-L6), [watermodels.dat](multitemp_aamd/forcefields/a99SBdisp.ff/watermodels.dat#L1-L2)

## Adding Your Own Force Field

The directory is designed as a drop-in extension point: place a complete GROMACS `<name>.ff/` under `forcefields/` and point `forcefield:` at it — the orchestrators require nothing else, because both the prep pipeline (`ln -sf`, menu resolution) and the engine plumbing operate on whatever directory the key names. A valid addition needs at minimum: `forcefield.itp`, `ffnonbonded.itp`, `ffbonded.itp`, `aminoacids.rtp` (+ `.hdb`/`.tdb`/`.arn`/`.r2b`/`.vsd`), `atomtypes.atp`, a `watermodels.dat` consistent with the water `.itp` files you ship, and ion definitions. Each per-run config is snapshotted (`sim.used.yaml`) at setup time, so a force-field change is auditable per run.

Sources: [README.md](multitemp_aamd/README.md#L68-L70), [setup.sh](multitemp_aamd/setup.sh#L74-L75)

For the broader generator/force-field extension workflow — including validation expectations — see [Extending Generators and Force Fields](21-extending-generators-and-force-fields); for the exhaustive key semantics see [Configuration Reference](18-configuration-reference).

## Where to Go Next

- **Upstream**: the centers these force fields solvate come from [Clustering and Seed Structure Selection](9-clustering-and-seed-structure-selection); the run-directory contract they write into is [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow).
- **Downstream**: how the campaign submits and resumes these systems is [MD Campaign Orchestration](10-md-campaign-orchestration); the checkpoint/restart mechanics of the `stock` and `cupotential` engines are [Restart-Safe Production and MD Engines](12-restart-safe-production-and-md-engines).
- **Reference**: every prep/production key cross-validated here is tabulated in [Configuration Reference](18-configuration-reference), and the extension procedure in [Extending Generators and Force Fields](21-extending-generators-and-force-fields).