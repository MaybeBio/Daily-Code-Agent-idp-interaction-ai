

This page is the front door to **TOPO** (`vuqv/topo`): what the project is, what problem it solves, how the codebase is organized, and where a newcomer should go next. No prior experience with molecular dynamics is assumed — only that TOPO is a Python toolkit and everything here points at verifiable source files in the repository.

Sources: [README.md](/README.md#L1-L11), [docs/index.rst](/docs/index.rst#L1-L10)

## What is TOPO?

TOPO is a **unified coarse-grained model for globular and disordered proteins, built on OpenMM** — delivered as both a Python library (`import topo`) and a set of command-line tools. Given nothing but a protein structure (PDB or CIF file), it automatically builds a **one-bead-per-residue** (alpha-carbon) structure-based model and runs Langevin dynamics on your CPU or GPU. Because the input structure *is* the energy minimum by construction, TOPO is purpose-built for studying folding and unfolding, thermal and mechanical stability, and multidomain motions.

The word *unified* carries real weight here: a single force field spans the entire protein spectrum — folded globular proteins, multi-domain proteins with intrinsically disordered regions (IDRs), and fully disordered proteins (IDPs). You declare a region disordered and it simply drops its native contacts in favor of a transferable, sequence-dependent potential, so ordered and disordered parts coexist in one chain.

Scientifically, TOPO is not a novelty act — it implements established models from the O'Brien lab: the coarse-grained structure-based model of O'Brien *et al.* (2012) and the per-codon co-translational synthesis (CSP) protocol of Jiang *et al.* (2023), with physics and elongation kinetics that reproduce that work.

Sources: [README.md](/README.md#L1-L34), [docs/modules/introduction.rst](/docs/modules/introduction.rst#L1-L36), [docs/index.rst](/docs/index.rst#L23-L28)

## Two workflows, one force field

Everything TOPO does falls into two complementary workflows that share the same underlying model:

| | **Workflow A · Folded & disordered simulation** | **Workflow B · Protein synthesis** |
|---|---|---|
| **Question answered** | How does a *complete* structure move, unfold, come apart? | How does a protein fold *as it is being made*? |
| **Input** | PDB/CIF + optional `domain.yaml` | Same model, plus mRNA codon timing |
| **Chain growth** | Starts fully built | Grows N→C, one residue at a time |
| **Key mechanism** | Per-domain/per-interface contact scaling; `disordered:` regions | Codon-resolved kinetics; ribosome exit tunnel |
| **Runner** | `topo-mdrun`, `topo-optimize` | `topo-csp` (explicit CG ribosome), `topo-cylinder` (analytic tunnel) |
| **Representative use** | Folding/unfolding, thermal & mechanical stability, multidomain motions, IDR-flexible tails | Co-translational folding as the chain emerges from the exit tunnel |

Workflow B builds directly on the Workflow A model — if you are new here, start with A and move to B afterwards.

Sources: [README.md](/README.md#L27-L34), [docs/overview.rst](/docs/overview.rst#L12-L19), [docs/overview.rst](/docs/overview.rst#L66-L80)

To make both workflows concrete, here is a folded single-domain simulation in progress (from Tutorial A1) and a co-translational synthesis run inside the cylindrical tunnel (from Tutorial B1):

![Single-domain simulation in progress](https://github.com/vuqv/topo/blob/main/tutorials/A1_single_domain_quickstart/img/process.gif?raw=true)

![Co-translational synthesis through the analytic tunnel](https://github.com/vuqv/topo/blob/main/tutorials/B1_translation_cylinder/img/process.gif?raw=true)

Sources: [tutorials/A1_single_domain_quickstart/img](/tutorials/A1_single_domain_quickstart/img), [tutorials/B1_translation_cylinder/img](/tutorials/B1_translation_cylinder/img)

## The model in one paragraph

TOPO keeps **only the alpha-carbon of each residue** and builds a potential with two families of terms. *Bonded terms*: rigid or harmonic Cα–Cα bonds, a bimodal Gaussian backbone angle, and four-periodicity sequence-dependent torsions. *Non-bonded terms*: Debye–Hückel screened electrostatics between charged residues, and a 12-10-6 structure-based contact potential — native contacts (pairs in contact in your input structure, detected via backbone hydrogen bonds from STRIDE plus heavy-atom proximity) get attractive wells at their native distances, while all other pairs get a soft excluded-volume repulsion. The full functional forms and constants live on the theory page; the constants themselves are in `topo/parameters/`.

Sources: [docs/modules/introduction.rst](/docs/modules/introduction.rst#L38-L47), [topo/core/models.py](/topo/core/models.py#L23-L44)

> [!TIP]
> The contact map is *structure-derived*, not sequence-predicted: STRIDE reads your input PDB's backbone hydrogen bonds, so the quality of your starting structure directly determines the potential's quality. Supplying a precomputed STRIDE file (`stride_output_file=...`) skips the external binary entirely.

## Architecture at a glance

The codebase follows a strict layering principle, summarized by the project's own interactive diagram as: **"four runners · one MD engine · one force field."** Runners handle control-file parsing and temperature protocols but contain no MD logic; the shared engine handles build/setup/finalize; the model layer assembles forces; OpenMM executes the physics.

```mermaid
flowchart TB
    subgraph CONTROL["Control layer — INI files"]
        MDINI["md.ini<br/>(equilibrium / anneal)"]
        OPTINI["optimize.ini"]
        CSPINI["csp.ini / cylinder.ini"]
    end

    subgraph RUNNERS["Runner layer — console commands"]
        MDRUN["topo.mdrun<br/>topo-mdrun"]
        OPT["topo.optimize<br/>topo-optimize"]
        CSP["topo.csp.protocol<br/>topo-csp"]
        CYL["topo.csp.cylinder<br/>topo-cylinder"]
    end

    subgraph ENGINE["Shared MD engine — topo.engine"]
        BUILD["build_system<br/>CG model + multi-copy + PSF"]
        SETUP["setup_simulation<br/>integrator · platform · restart · reporters"]
        FINAL["finalize_simulation<br/>checkpoint · final structure · provenance"]
    end

    subgraph MODEL["Model & force field — one Cα model"]
        MODELS["topo.core.models<br/>buildCoarseGrainModel"]
        SYS["topo.core.system<br/>force assembly"]
        PARAMS["topo.parameters<br/>masses · radii · charges · torsion table"]
        UTILS["topo.utils<br/>contacts · config · multichain"]
    end

    subgraph EXT["External backends"]
        OMM["OpenMM<br/>CUDA / OpenCL / CPU"]
        STRIDE["STRIDE binary<br/>H-bond & secondary structure"]
        PULCHRA["PULCHRA (optional)<br/>backmapping Cα → all-atom"]
    end

    subgraph SUPPORT["Support layers"]
        REPORTER["topo.reporter<br/>fixed-width state log"]
        ANALYSIS["topo.analysis<br/>Q contacts · mirror detection"]
    end

    MDINI --> MDRUN
    OPTINI --> OPT
    CSPINI --> CSP
    CSPINI --> CYL

    MDRUN --> ENGINE
    OPT --> ENGINE
    CSP --> ENGINE
    CYL --> ENGINE

    ENGINE --> MODELS
    MODELS --> SYS
    SYS --> PARAMS
    SYS --> UTILS
    MODELS -.->|"contact map"| STRIDE
    UTILS -.->|"$TOPO_STRIDE / PATH / topo/bin"| STRIDE
    PULCHRA -.->|"backmap (opt-in)"| ANALYSIS

    SETUP --> OMM
    REPORTER --> SETUP
    FINAL --> ANALYSIS
```

Three verified design facts anchor this diagram:

1. **The engine is deliberately protocol-agnostic.** Its docstring states it covers "the parts that do not depend on the *temperature protocol*" — equilibrium is just "the degenerate one-stage schedule," and annealing/quenching variants live in each runner (`topo.mdrun.protocol`). This is why a synthesis runner can reuse the same build/setup/finalize helpers and supply its own driver loop.
2. **There is exactly one model entry point.** Every path into the physics goes through `topo.models.buildCoarseGrainModel(structure_file, ...)`, which assembles the Cα system with bonds, angles, torsions, electrostatics, and contact interactions, and validates forces at build time.
3. **Runners are thin control layers.** Each of the four console commands maps to one module entry point in `pyproject.toml` — no runner duplicates force-field code.

Sources: [topo/engine.py](/topo/engine.py#L1-L14), [topo/core/models.py](/topo/core/models.py#L23-L27), [pyproject.toml](/pyproject.toml#L25-L42), [docs/_diagrams/architecture.html](/docs/_diagrams/architecture.html#L47-L49)

> [!TIP]
> The layering has a practical payoff for custom workflows: the `examples/` directory shows you bypassing the runners entirely and driving `topo.engine` from Python (custom MD backends, replica exchange with `openmmtools`, simulated tempering). If a protocol doesn't fit the shipped runners, you only need to replace the outer loop — never the force field.

## Console commands

Installing the package registers six entry points, each also available in module form (`python -m <module>`) without installation:

| Command | Module | Purpose |
|---|---|---|
| `topo-mdrun` | `topo.mdrun` | Run a protein simulation from an `md.ini` control file |
| `topo-optimize` | `topo.optimize` | Calibrate per-domain / per-interface contact `nscale` |
| `topo-csp` | `topo.csp.protocol` | Continuous synthesis on an explicit coarse-grained ribosome |
| `topo-cylinder` | `topo.csp.cylinder` | Continuous synthesis through an analytic cylindrical exit tunnel |
| `topo-csp-movie` | `topo.csp.movie` | Stitch per-residue/-stage synthesis trajectories into one VMD movie |
| `topo-make-mrna` | `topo.csp.synth_mrna` | Pre-generate a fastest/slowest synonymous-codon mRNA for a protein |

Sources: [pyproject.toml](/pyproject.toml#L25-L42), [README.md](/README.md#L129-L140)

## Requirements & dependencies

TOPO's dependency philosophy: pure-Python floors with no upper caps (it runs on NumPy 2.x / OpenMM 8.x), heavy binaries resolved at runtime rather than bundled.

**Python runtime dependencies** (all import-time requirements of `import topo`):

| Package | Floor | Role |
|---|---|---|
| Python | ≥ 3.9 | — |
| OpenMM | ≥ 7.7 | The MD engine (compiled CUDA/OpenCL kernels) |
| ParmEd | ≥ 3.4 | Topology/PSF handling |
| NumPy | ≥ 1.22 | Numerics |
| pandas | ≥ 1.4 | Data handling |
| PyYAML | ≥ 6.0 | `domain.yaml` parsing |
| MDAnalysis | ≥ 2.2 | Trajectory/structure I/O & analysis |
| mdtraj | ≥ 1.9.7 | Trajectory/structure I/O |

**External programs** (not pip-installable, resolved via `$TOPO_STRIDE`/`$TOPO_PULCHRA` → `PATH` → vendored `topo/bin/`):

| Program | Required? | Used for |
|---|---|---|
| STRIDE | Required* | Secondary-structure / backbone H-bond assignment for the contact map |
| PULCHRA | Optional (opt-in) | Backmapping Cα structures to all-atom coordinates |

\* STRIDE is only invoked when TOPO must *build* the contact map; a precomputed STRIDE file removes that need for the run.

Because OpenMM ships compiled kernels, installation goes through conda-forge rather than pip, then a single editable install registers everything:

```bash
mamba create -n topo -c conda-forge python">=3.9" openmm parmed \
    mdanalysis mdtraj numpy pandas pyyaml
mamba activate topo
pip install -e .        # editable; plain `pip install .` for deployment
```

Sources: [README.md](/README.md#L38-L92), [pyproject.toml](/pyproject.toml#L10-L23), [scripts/install_deps.sh](/scripts/install_deps.sh)

## Repository layout

```
topo/            The importable package
  core/          The model: system (forces), models (build entry point), geometry
  parameters/    Force-field constants (masses, radii, charges, dihedral table)
  utils/         Non-bonded/contact building, config parsing, external-binary lookup
  csp/           Continuous synthesis: protocol, ribosome, cylinder, mRNA kinetics
  analysis/      Post-processing (native-contact Q, mirror-image detection)
  mdrun/         Folded-protein simulation runner
  optimize/      Contact-scale (nscale) optimizer
  reporter/      Trajectory/energy reporters
assets/          Codon dwell-time tables and the ribosome-preparation pipeline
docs/            Sphinx documentation source
tutorials/       Ordered, ready-to-run examples (.ini-driven console commands)
examples/        Hackable Python workflow scripts (copy and edit for custom runs)
scripts/         Standalone analysis tools and install_deps.sh
tests/           Test suite
```

The package itself splits into focused subpackages, each with a single responsibility — `topo.core` (the model), `topo.parameters` (constants), `topo.mdrun` / `topo.optimize` / `topo.csp` (runners), `topo.analysis` (Q-contacts, mirror detection), `topo.reporter` (state logs), and `topo.utils` (contact building, config, multi-copy replication). TOPO is released under **GPLv3**, citable via Zenodo DOI `10.5281/zenodo.21360706`.

Sources: [README.md](/README.md#L215-L252), [docs/modules/introduction.rst](/docs/modules/introduction.rst#L49-L76), [topo/__init__.py](/topo/__init__.py#L1-L58)

## Where to go next

The catalog is ordered as a learning path. As a beginner, follow this progression — each step assumes only the ones before it:

1. **[Quick Start](2-quick-start)** — your first running simulation, end to end.
2. **[Installation & Dependencies](3-installation-and-dependencies)** — the conda-forge + `pip install -e .` walkthrough, plus STRIDE/PULCHRA setup in depth.
3. **[Tutorial Roadmap](4-tutorial-roadmap)** — the full A-series (A1 single-domain quickstart → A7 IDR mixed proteins) and B-series (B1 analytic tunnel → B2 CG ribosome) with hands-on walkthroughs. Tutorial A1 is where the single-domain `process.gif` above comes from.
4. **[Outputs & Log Files](5-outputs-and-log-files)** — understand every file a run writes before you run longer jobs.
5. **[Architecture Overview](6-architecture-overview)** — the interactive deep dive into the runner→engine→model stack summarized above.
6. **[Gō-like Energy Function](8-go-like-energy-function)** — the mathematical core behind "the model in one paragraph."

Once oriented, domain-specific branches diverge: **[md.ini Configuration Reference](11-md-ini-configuration-reference)** and **[Restart & Checkpointing](12-restart-and-checkpointing)** for workflow A control; **[Intrinsically Disordered Regions](15-intrinsically-disordered-regions)** for the disorder potential; **[nscale Ladder Optimizer](17-nscale-ladder-optimizer)** for automated stability calibration; and **[Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models)** to begin workflow B.
