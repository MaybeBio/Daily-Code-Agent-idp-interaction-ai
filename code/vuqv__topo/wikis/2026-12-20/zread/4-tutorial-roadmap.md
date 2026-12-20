

The `topo` repository ships a complete, hands-on tutorial library: **ten numbered, ready-to-run tutorials** organized into two parts — **Part A** (coarse-grained simulation of folded and partially disordered proteins) and **Part B** (co-translational protein synthesis on the ribosome). Each tutorial lives in its own self-contained folder with all input files included, so you can run every example in seconds to minutes without downloading anything. This roadmap page maps the entire library for you: what each tutorial teaches, how they depend on one another, which runner and configuration files each one introduces, and which Deep Dive page to read afterwards for the theory behind what you just ran.

The tutorials are maintained in two synchronized locations: the canonical text and runnable files live under `tutorials/`, and the documentation site mirrors them through simple include directives so the rendered docs always match the repository content.

Sources: [tutorials/README.md](tutorials/README.md#L1-L12), [docs/tutorials/index.md](docs/tutorials/index.md#L1-L4)

## How the Tutorial Library Is Organized

Every tutorial is a folder under `tutorials/` containing an input PDB (or PDB-related data), a configuration file (`md.ini`, `optimize.ini`, or `cylinder.ini`), a `domain.yaml` domain definition, an optional thin `run_simulation.py` shim, and a `README.md` that walks through the run step by step and explains the concepts involved. The docs site includes each README verbatim (for example, [docs/tutorials/A1_single_domain.md](docs/tutorials/A1_single_domain.md) is a one-line `myst` include of `tutorials/A1_single_domain_quickstart/README.md`), so there is exactly one source of truth for tutorial content.

Part A builds the core simulation competency in a deliberate sequence — from a minimal single-domain run up to automatic contact-strength optimization, temperature protocols, and disorder modeling. Part B then grows the same model chain residue-by-residue through a ribosome exit tunnel, using codon-resolved kinetics. The two parts share the same force field and `domain.yaml` format, which is why Part B explicitly builds on Part A rather than starting from zero.

Sources: [tutorials/README.md](tutorials/README.md#L7-L12), [docs/tutorials/index.md](docs/tutorials/index.md#L6-L34)

The visual project structure of the tutorial library looks like this:

```
tutorials/
├── README.md                  # the library index (rendered as the tutorials landing page)
├── A0_start_here/             # end-to-end refolding walkthrough (stages + checks)
├── A1_single_domain_quickstart/   # P0CX28, md.ini, domain.yaml, run_simulation.py
├── A2_multidomain_domain_scaling/ # per-domain nscale via domain.yaml
├── A3_restart_and_outputs/    # md.ini + md_restart.ini, output-file tour
├── A4_multicopy/              # N chains in one run, split_chains.py
├── A5_opt_nscal/              # optimize.ini + optimization.py (topo-optimize)
├── A6_anneal_quench/          # md.ini + md_linear.ini (T-jump / linear ramp)
├── A7_idr_mixed_protein/      # P28566 with disordered: section
├── B1_translation_cylinder/   # cylinder.ini, P0CX28_mrna.txt, topo-cylinder
├── B2_ribosome_synthesis/     # 4c5c/ and P0CX28/ systems, ribosome_trunc.pdb
└── _viz/                      # render_cg.py, workflow_schematic.py (figure generators)
```

Sources: [tutorials/README.md](tutorials/README.md#L121-L123), [docs/tutorials/index.md](docs/tutorials/index.md#L6-L34)

## Tutorial Dependency Map

The tutorials form a dependency chain rather than an unordered list. **A.1 is the universal entry point** — every other tutorial either reuses its protein, its `md.ini` structure, or its calibrated `domain.yaml`. The stated prerequisites in each tutorial README are shown in the graph below; notice how A.5 sits at a confluence point, since the optimizer consumes both the domain-scaling concept from A.2 and the multi-copy machinery from A.4.

```mermaid
graph TD
    QS["Quick Start<br/>(catalog page 2)"] --> A0
    A0["A0 Start Here<br/>end-to-end refolding walkthrough<br/>(weaves A.1 → A.4 → A.5 → A.6)"] --> A1
    A1["A.1 Single-domain quickstart<br/>md.ini · topo-mdrun · traj/ outputs"] --> A2["A.2 Multidomain & domain scaling<br/>per-domain + interface nscale"]
    A2 --> A3["A.3 Restart & outputs<br/>md_restart.ini"]
    A2 --> A7["A.7 Disordered / IDR regions<br/>disordered: section"]
    A1 --> A6["A.6 Annealing & quenching<br/>two-phase temperature protocol"]
    A2 --> A4["A.4 Many copies in one run<br/>N non-interacting chains"]
    A4 --> A5["A.5 Contact-nscale optimizer<br/>optimize.ini · topo-optimize"]
    A2 --> A5
    A5 --> A6
    A1 --> B1["B.1 Analytic tunnel synthesis<br/>topo-cylinder · cylinder.ini"]
    A2 --> B2["B.2 Coarse-grained ribosome<br/>topo-csp · ribosome_trunc.pdb"]
```

> [!TIP]
> Work through the tutorials in numeric order the first time — the READMEs explicitly state their prerequisites, and later tutorials reuse earlier folders' files (A.6 reuses A.1's `domain.yaml`, A.7 adds one section to A.2's format, B.2's `P0CX28/` system is literally A.1's protein). Skipping ahead means re-reading earlier explanations anyway.

Sources: [tutorials/A0_start_here/README.md](tutorials/A0_start_here/README.md#L16-L27), [tutorials/A6_anneal_quench/README.md](tutorials/A6_anneal_quench/README.md#L6-L9), [tutorials/A7_idr_mixed_protein/README.md](tutorials/A7_idr_mixed_protein/README.md#L6-L9), [tutorials/A5_opt_nscal/README.md](tutorials/A5_opt_nscal/README.md#L7-L12), [tutorials/B2_ribosome_synthesis/README.md](tutorials/B2_ribosome_synthesis/README.md#L31-L36)

## Part A: Coarse-Grained Protein Simulation

Part A teaches the complete Gō-like simulation workflow on folded proteins: you provide an all-atom PDB, TOPO builds a one-bead-per-residue model where **the native structure defines the energy minimum**, and you run Langevin dynamics in OpenMM. The seven tutorials progress from "run one file" to "automatically calibrate the physics," with each one introducing exactly one new ingredient on top of the previous.

| # | Tutorial | What you learn | New ingredient / files |
|---|----------|----------------|------------------------|
| A.1 | Single-domain quickstart | The minimal workflow: a config file, one PDB, run MD, read the outputs (~2 s on CPU) | `md.ini`, `run_simulation.py`, the `traj/` output family |
| A.2 | Multidomain & domain scaling | Per-domain contact scaling via `domain.yaml`, including a discontiguous domain | `intra_domains` / `inter_domains` sections |
| A.3 | Restart & outputs | Continuing a run from a checkpoint; a tour of every output file | `md_restart.ini`, checkpoint resume |
| A.4 | Many copies in one run | N non-interacting chains at once to fill the GPU, then split per-chain trajectories | Multi-copy run + `split_chains.py` |
| A.5 | Optimizing the contact nscale | Automatically search the per-domain/interface `nscale` that keeps each domain folded, instead of hard-coding it | `optimize.ini`, `topo-optimize`, `domain_optimized.yaml` |
| A.6 | Temperature annealing & quenching | Hold the protein hot to unfold it, then T-jump (or slow-cool) back to `ref_t` to study refolding | `anneal = yes`, `md_linear.ini` |
| A.7 | Disordered / IDR regions | Mark part of a chain intrinsically disordered via a `disordered:` section; the folded core keeps its shape while tails and loops stay flexible | `disordered:` block in `domain.yaml` |

Sources: [tutorials/README.md](tutorials/README.md#L88-L103), [tutorials/A1_single_domain_quickstart/README.md](tutorials/A1_single_domain_quickstart/README.md#L1-L6)

A concrete sense of what you produce: Tutorial A.1's demo run is a 3 000-step Langevin simulation at 300 K on P0CX28 (106 residues), where the calibrated `nscale = 2.5044` keeps the fold stable — the CA trace below is what lands in `traj/traj.dcd`, viewable in VMD or MDAnalysis.

![P0CX28 300 K trajectory](https://github.com/vuqv/topo/blob/main/tutorials/A1_single_domain_quickstart/img/process.gif?raw=true)

Sources: [tutorials/A1_single_domain_quickstart/README.md](tutorials/A1_single_domain_quickstart/README.md#L8-L13)

## Part B: Co-Translational Synthesis

Part B grows the nascent chain **residue by residue so it can fold as it is synthesized**. Both tutorials reuse the Part A force field and `domain.yaml` format, and both use codon-resolved O'Brien kinetics — each residue's MD duration comes from its codon dwell time in an mRNA file. The single design decision separating them is *how the ribosome exit tunnel is represented*:

| Aspect | B.1 — Analytic tunnel | B.2 — Explicit CG ribosome |
|--------|----------------------|---------------------------|
| Tunnel model | Cylindrical bore of radius `r` drilled through an infinite wall (a "hole in a wall"), with a filleted mouth; no ribosome beads | TOPO's own truncated coarse-grained ribosome (`ribosome_trunc.pdb`, standalone, no CHARMM inputs) |
| System content | The nascent chain only — fast and never jams | Chain + ribosome beads, with equilibrium-PTC seeding and final ejection |
| Console command | `topo-cylinder -f cylinder.ini` (`topo.csp.cylinder`) | `topo-csp -f csp_val.ini` (`topo.csp.protocol`) |
| Kinetics source | `P0CX28_mrna.txt` codon dwell times | `*_mrna.txt` + per-codon `trans_times.txt` |
| Worked systems | 106-residue P0CX28 | `4c5c/` (306 residues, multidomain, main validation case) and `P0CX28/` (106 residues) |

> [!TIP]
> Choose B.1 when you want cheap, jam-proof synthesis runs or to prototype kinetics parameters; choose B.2 when confinement physics matters (real exit-tunnel geometry, ribosome interactions). Both tutorials state this trade-off explicitly, and the deep-dive comparison is on [Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models).

Sources: [tutorials/README.md](tutorials/README.md#L105-L119), [tutorials/B1_translation_cylinder/README.md](tutorials/B1_translation_cylinder/README.md#L1-L24), [tutorials/B2_ribosome_synthesis/README.md](tutorials/B2_ribosome_synthesis/README.md#L1-L44)

## The Fast Path: Tutorial A0

Before touching the individual tutorials, read **A0 — "Start here: a refolding simulation from a structure to Q curves."** It takes one globular protein from an all-atom structure to curves of the fraction of native contacts Q against time after a temperature quench, sequencing four of the tutorials into a single production workflow and adding the sanity checks to perform between stages. It is explicitly aimed at readers who want to simulate *their own* protein — the numbered tutorials then explain each stage in detail. A0 covers single-chain globular proteins; a chain with disordered regions additionally needs A.7's `disordered:` section.

![Stages, files and commands of a TOPO refolding simulation](https://github.com/vuqv/topo/blob/main/tutorials/A0_start_here/img/workflow_schematic.png?raw=true)

The A0 pipeline is five stages, each backed by one tool and one tutorial:

```mermaid
flowchart LR
    S0["Stage 0<br/>Install TOPO + STRIDE<br/>pip install -e ."] --> S1["Stage 1<br/>Structure & domains<br/>write domain.yaml"]
    S1 --> S2["Stage 2<br/>Find per-domain nscale<br/>topo-optimize"]
    S2 --> S3["Stage 3<br/>Unfold hot, then quench<br/>topo-mdrun"]
    S3 --> S4["Stage 4<br/>Compute Q per copy<br/>topo.analysis.native_contacts"]
    S4 --> P["Q_*.csv<br/>→ your plots"]
```

The key physical idea driving the whole pipeline: contact energies inside each domain and across each interface are multiplied by a factor `nscale`. Too low and the domain unfolds at the simulation temperature; too high and the fold is over-stabilized. Stage 2 picks the smallest `nscale` from a fixed ladder at which every domain and interface stays folded; Stage 3 unfolds at high temperature and drops the thermostat to the working temperature; Stage 4 measures how native contacts come back.

Sources: [tutorials/A0_start_here/README.md](tutorials/A0_start_here/README.md#L1-L40)

## Prerequisites and Run Conventions

Before any tutorial runs, verify three things: (1) the `topo` package and OpenMM import in your Python environment (`python -c "import topo, openmm; ..."`), (2) STRIDE is on your `PATH` — TOPO calls it to detect backbone hydrogen bonds for the contact potential, and caches the result next to your PDB as `<pdb_prefix>_stride.dat` — and (3) optionally a CUDA GPU, since most tutorial control files set `device = GPU` (change to `device = CPU` to run anywhere). Installation steps are on [Installation & Dependencies](3-installation-and-dependencies).

Every simulation is launched the same way, through a plain-text config file conventionally named `md.ini`:

| Command | Equivalent form |
|---------|----------------|
| `topo-mdrun -f md.ini` | The installed console command |
| `python -m topo.mdrun -f md.ini` | The same runner invoked as a module |
| `python run_simulation.py -f md.ini` | The in-folder shim — identical behavior, kept so each example is self-contained |

The runner reads `md.ini`, builds the CA model from your PDB, and runs Langevin dynamics; its single canonical implementation lives in `topo.mdrun`.

Two conventions set expectations across all tutorials. First, the demo settings are deliberately tiny (e.g. `md_steps = 5000`) so each example finishes in seconds — production runs need steps in the millions and usually a GPU. Second, `minimize = no` throughout: the input PDBs are native structures that already sit at the model's energy minimum, so no pre-minimization is needed. Generated outputs go to `output_dir` (default `traj/`), named `<outname>.*`, and are never committed — you generate them by running.

Sources: [tutorials/README.md](tutorials/README.md#L45-L84), [tutorials/README.md](tutorials/README.md#L137-L146)

## Where Each Tutorial Goes Deeper

Each tutorial is the hands-on front door to a Deep Dive page that explains the underlying mechanism. Use this cross-reference to jump from "I ran it" to "I understand it":

| Tutorial | Hands-on skill | Deep Dive page |
|----------|---------------|----------------|
| A.1 | First run and outputs | [md.ini Configuration Reference](11-md-ini-configuration-reference) · [Outputs & Log Files](5-outputs-and-log-files) |
| A.2 | `domain.yaml` scaling | [Per-Residue Parameters](10-per-residue-parameters) · [Contact Matrix Construction](9-contact-matrix-construction) |
| A.3 | Checkpoint resume | [Restart & Checkpointing](12-restart-and-checkpointing) |
| A.4 | GPU-filling multi-copy runs | [Multi-copy Parallelism](13-multi-copy-parallelism) |
| A.5 | nscale ladder search | [nscale Ladder Optimizer](17-nscale-ladder-optimizer) · [Q-Based Stability Scoring](18-q-based-stability-scoring) |
| A.6 | Unfold → refold protocols | [Annealing & Quench Protocols](14-annealing-and-quench-protocols) |
| A.7 | `disordered:` modeling | [Intrinsically Disordered Regions](15-intrinsically-disordered-regions) · [SAXS Calibration of IDR Energetics](16-saxs-calibration-of-idr-energetics) |
| B.1 | Cylinder tunnel synthesis | [Analytic Tunnel Runner](22-analytic-tunnel-runner) |
| B.2 | Explicit ribosome synthesis | [Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner) · [Ribosome Prep & Codon Tables](23-ribosome-prep-and-codon-tables) |
| B.1/B.2 shared | Codon timing, resume, movies | [Codon Kinetics & Timing](20-codon-kinetics-and-timing) · [Synthesis Resume & Movie Tools](24-synthesis-resume-and-movie-tools) |
| A.0 stage 4 | Q measurement | [Native Contact Q Analysis](25-native-contact-q-analysis) |

Beyond the numbered tutorials, the `examples/` folder holds advanced scripting patterns — replica exchange with OpenMM tools, simulated tempering, and custom MD drivers — covered by [Replica Exchange Examples](28-replica-exchange-examples), [Custom Force Fields](29-custom-force-fields), and [Python API Usage](30-python-api-usage).

Sources: [tutorials/README.md](tutorials/README.md#L125-L133), [tutorials/A5_opt_nscal/README.md](tutorials/A5_opt_nscal/README.md#L1-L33)

## Suggested Learning Progression

For a beginner, the catalog's Get Started section sequences naturally into the tutorial library: read [Overview](1-overview) for the project's scope, follow [Quick Start](2-quick-start) to confirm a working install, and resolve any setup issues with [Installation & Dependencies](3-installation-and-dependencies). Then enter the tutorials in this order:

1. **Read [A0](tutorials/A0_start_here/README.md) as your mental map** — the five-stage refolding pipeline and its file flow. You do not run it yet; you understand it.
2. **Run A.1** to produce your first trajectory and inspect `traj/traj.log` — a stable temperature near 300 K and a non-exploding potential energy mean the run is healthy.
3. **Continue A.2 → A.3 → A.4 → A.5 → A.6 → A.7** in numeric order; each states its prerequisites, and the chain covers domain scaling, restarts, parallelism, optimization, temperature protocols, and disorder.
4. **Part B** only after A.1 and A.2: start with B.1 (the simpler, chain-only system), then B.2.
5. **Return to A0 and execute it end-to-end** on your own protein — the README notes that before your own protein you should have run A.1, A.4, A.5, and A.6 with their demo settings, each finishing in seconds to minutes.
6. **Deepen per-topic** with the Deep Dive pages in the table above, and log-reading fluency with [Outputs & Log Files](5-outputs-and-log-files).

Sources: [tutorials/README.md](tutorials/README.md#L14-L20), [tutorials/A0_start_here/README.md](tutorials/A0_start_here/README.md#L55-L70), [tutorials/A1_single_domain_quickstart/README.md](tutorials/A1_single_domain_quickstart/README.md#L88-L95)

## Next Steps

Your immediate next stop is [Outputs & Log Files](5-outputs-and-log-files), since every tutorial from A.1 onward produces the same log/trajectory family and reading that log is how you verify a healthy run. After completing the A-series, the force-field grounding for everything you observed is [Gō-like Energy Function](8-go-like-energy-function), and the theory reference linked from every tutorial is [The TOPO model: theory & force field](../usage/model_theory.rst). When you are ready to move from demos to research runs, the advanced-scripting patterns in `examples/` and their catalog pages ([Replica Exchange Examples](28-replica-exchange-examples), [Python API Usage](30-python-api-usage)) show how the same `md.ini`-driven workflow extends to production-scale protocols.
