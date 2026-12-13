

This page introduces **pygamd_v_me_50_meal** (v0.8.6), a molecular dynamics (MD) toolkit that wraps the GPU-accelerated PYGAMD engine with a complete pre- and post-simulation workflow for **biomolecular condensate simulations** — covering proteins, DNA, and RNA. You will learn what problem the tool solves, how its major subsystems fit together, and where to go next in this documentation.

## Why This Tool Exists

The upstream PYGAMD package provides GPU-accelerated molecular dynamics but ships **no data-processing software for biomolecular condensate simulations**. This project was built to close that gap: the author consolidated their collection of in-house scripts into a single toolkit with rich interactive options. The result covers the full lifecycle — once you have a PDB structure, you can build the simulation system, generate run scripts, execute the simulation, and then post-process every result with the same tool [README.md](README.md#L1-L5).

The package is explicitly described in its metadata as an *"MD analysis toolkit for cGAS-DNA simulations"*, signaling its research focus on condensate systems such as cGAS-DNA phase separation [pyproject.toml](pyproject.toml#L6-L8). It requires **Python ≥ 3.11** and depends on a scientific stack of `numpy`, `pandas`, `matplotlib`, `torch`, `scipy`, `scikit-learn`, `MDAnalysis`, `pygamd`, `biopython`, and `semantic_kernel` [pyproject.toml](pyproject.toml#L13-L18).

## The Two Halves of the Workflow

The README divides the software into exactly two phases: **file generation before molecular dynamics simulation** and **file processing after molecular dynamics simulation** [README.md](README.md#L5). Everything you do with this tool falls into one of these phases:

```mermaid
flowchart LR
    subgraph Pre["Pre-Simulation Pipeline"]
        PDB["PDB structure"] --> XML["XMLGenerator<br/>(coarse-grained XML)"]
        XML --> ENM["Elastic Network /<br/>Rigid Bodies"]
        XML --> RUN["PYGAMD run script<br/>(optional, -gen_run_file)"]
    end
    subgraph Sim["Simulation"]
        RUN --> CORE["PYGAMD GPU engine<br/>(pygamd / gala)"]
    end
    subgraph Post["Post-Simulation Analysis"]
        CORE --> TRJ["Trajectory files"]
        TRJ --> XYZ["Coordinate extraction<br/>+ PBC handling"]
        XYZ --> AN["Analysis modules<br/>Rg / RMSD / RMSF /<br/>Contact Map / Density / ..."]
    end
    AGENT["LLM Agent<br/>(vssk50 -agent)"] -.->|natural language| Post
    GROMACS["GROMACS bridge"] -.->|all-atom| Sim
```

### Phase 1 — Building the Simulation System

You start with a PDB file and convert it into a coarse-grained XML file that PYGAMD can consume. The command `v50 -pdb2xml /path/to/pdb_file.pdb` performs the conversion interactively, prompting you along the way for elastic networks (ENM), DNA/RNA model selection, box size (default 100 nm cube), rigid-body domains, and per-domain particle types [README.md](README.md#L29-L52).

The tool supports **one coarse-grained bead per amino acid** for proteins via the HPS family (HPS-Urry, CALVADOS series) and Mpipi models. For nucleic acids it supports the **3SPN** and **Mittal 2-Bead** DNA models, plus **3SPN-based** and CALVADOS-RNA models for RNA — with honest caveats that the Mittal 2-Bead DNA and CALVADOS-RNA implementations are not yet complete [README.md](README.md#L54-L66). Advanced options let you pre-declare elastic-network or rigid-body domains (e.g., `"1-50,51-100"`) non-interactively [README.md](README.md#L68-L96).

The engine behind this is the `XMLGenerator` class, which validates the PDB format, resolves the working directory, and accepts parameters for box size, ENM/rigid-body domain lists, domain-specific particle types, DNA model choice, and run-file generation [simulate_creation/xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L13-L26). For scripted (non-interactive) single-protein simulations, a `SingleProteinSimulation` class wires the generator directly into the PYGAMD `gala` runtime — `XMLReader` → `AllInfo` → `Application` — with a harmonic-bond + AHDH force-field setup [simulation_runner/single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L14-L55).

### Phase 2 — Post-Simulation Analysis

Before any analysis, you must **extract coordinates** from the simulation output. Because PYGAMD provides no topology file, the tool requires you to name your system directory in a strict convention: `"数字+分子名称-分子长度"`, e.g. `40A-256+20B-512+30C-729` for 40 molecules of type A with length 256, 20 of type B with length 512, and 30 of type C with length 729, ordered as in the XML [README.md](README.md#L101-L109). Extraction also optionally removes elastic bonds (`-remove_enm`) or unwraps periodic boundaries and recenters the largest condensate (`-remove_condensate_pbc`) [README.md](README.md#L110-L121).

Once coordinates are extracted, a family of analysis modules becomes available through single CLI flags:

| Category | CLI Flag(s) | What It Produces |
|---|---|---|
| Contact map | `-cm`, `-r_cut` | Inter-molecular contact map (intra-molecular contacts excluded), auto-plotted; cutoff defaults to 4.0 Å |
| Shape metrics | `-rg`, `-rmsd`, `-rmsf`, `-ref` | Radius of gyration (mass-weighted by default), RMSD/RMSF against a reference structure |
| Density | `-mass_density`, `-amino_acid` | Mass density distribution (requires prior PBC removal) |
| Diffusion | `-msd`, `-eed` | Mean-square displacement, end-to-end distance |
| Sequence | `-seq_analysis`, `-seq`, `-seq_window` | NCPR, aromaticity, and hydrophobicity profiles (sliding window, default 15) |
| Condensate network | `-nc`, `-nc_node`, `-nc_edge`, `-nc_threshold` | Network clustering between molecule types (e.g., cGAS nodes, MED1 edges, 10 Å threshold) |
| Geometry stats | `-bond`, `-angle`, `-dihedral` | Bond-length, angle, and dihedral distributions |

These flags and defaults are declared centrally in the CLI argument parser [pygamd_v_me_50_meal/__main__.py](pygamd_v_me_50_meal/__main__.py#L123-L199) and documented with examples in the README [README.md](README.md#L124-L216). The underlying calculators live in the `pygamd_analysis` package, where each metric (contact map, Rg, RMSD, RMSF, MSD, energy, density, clustering, sequence) has its own module — several paired with an `_agent` variant exposing the same capability to the LLM agent [pygamd_v_me_50_meal/pygamd_analysis/](pygamd_v_me_50_meal/pygamd_analysis/).

## Command-Line Entry Points

The CLI is bilingual (Chinese/English) and its command names changed at v0.6.0: the original `v50` and `v50_en` entry points now just print a rename notice, while `vssk50` (Chinese) and `vssk50_en` (English) are the real commands [pyproject.toml](pyproject.toml#L38-L43), [pygamd_v_me_50_meal/__main__.py](pygamd_v_me_50_meal/__main__.py#L37-L59). On startup it checks for updates, greets you, and then dispatches based on your flags — or hands control to the agent with `-agent` [pygamd_v_me_50_meal/__main__.py](pygamd_v_me_50_meal/__main__.py#L61-L115).

Installation is a one-liner from either Gitee or GitHub:

```bash
pip install git+https://github.com/xcslyx/pygamd_v_me_50_meal.git
```

[README.md](README.md#L11-L24)

## Extended Capabilities

Two subsystems extend the core pipeline beyond coarse-grained PYGAMD work:

**LLM Agent.** The `-agent` flag launches a conversational assistant built on **Semantic Kernel** with a DeepSeek chat model (via the OpenAI-compatible API, `DEEPSEEK_API_KEY` environment variable). The kernel registers two plugins — `PygamdAnalysis` and `GetEnvironment` — with automatic function-choice, so the agent decides which analysis tools to call [pygamd_v_me_50_meal/agent/agent.py](pygamd_v_me_50_meal/agent/agent.py#L20-L59). Its system prompt encodes domain rules that mirror the manual workflow: always extract coordinates before analyses, force `remove_condensate_pbc` for density calculations, and validate the `"40A-256+..."` directory naming convention before proceeding [pygamd_v_me_50_meal/agent/agent.py](pygamd_v_me_50_meal/agent/agent.py#L61-L71).

**GROMACS Bridge.** The `gromacs` module runs **all-atom** simulations via GROMACS. The `GromacsMDRunner` inspects a PDB with BioPython to auto-detect molecule type (protein / RNA / DNA by residue names), collects `.mdp` templates from the bundled `all_atom_mdp` directory, and uses the CHARMM36 force field shipped in the package [pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L11-L44). CLI options let you set temperature (default 300 K), GPU ID, and step count (default 50,000,000 steps ≈ 100 ns) [pygamd_v_me_50_meal/__main__.py](pygamd_v_me_50_meal/__main__.py#L182-L196).

## Under the Hood: Physics Constants and GPU Math

A single `constants.py` module centralizes all coarse-grained parameters: per-residue hydrophobicity λ values, molecular volumes (σ), and charge tables. Notably, it defines parallel entries for **domain-suffixed types** (`AD`, `RD`, … for domain-specific particle typing), **N/C-terminal variants** (`A1`/`A2`), and dedicated **RNA beads** (`Arb`) and **DNA beads** (`Ab`, `Gb`, `Cb`, `Tb`) [pygamd_v_me_50_meal/constants.py](pygamd_v_me_50_meal/constants.py#L8-L35). A `Functions` utility class provides **PyTorch-based** pairwise Euclidean distance computation (`torch.mm` on GPU tensors) and σ/λ matrix builders used by the HPS force fields — this is where the PyTorch GPU parallelism of the analysis layer lives [pygamd_v_me_50_meal/Functions.py](pygamd_v_me_50_meal/Functions.py#L36-L77).

## Project Structure at a Glance

```
pygamd_v_me_50_meal/
├── __main__.py            # CLI: vssk50 / vssk50_en (argparse, bilingual)
├── Functions.py           # PyTorch math utilities (distances, σ/λ matrices)
├── constants.py           # λ, σ, charges; domain/terminus/RNA/DNA bead types
├── simulate_creation/     # PRE-SIMULATION: PDB → coarse-grained XML
│   ├── xml_generator.py   #   XMLGenerator class
│   └── xml_converter.py
├── simulation_runner/     # PYGAMD GPU engine wrapper (gala API)
│   └── single_protein.py
├── pygamd_analysis/       # POST-SIMULATION: per-metric calculator modules
│   ├── contact_map_calculator.py, rg_calculator.py, rmsd_calculator.py,
│   ├── rmsf_calculator.py, msd_calculator.py, energy_*/,
│   ├── mass_density_distribution_calculator.py, network_cluster_calculator.py
│   └── sequence_analysis/ #   NCPR, aromaticity, hydrophobicity
├── agent/                 # Semantic Kernel + DeepSeek LLM agent
│   ├── agent.py, pygamd_analysis.py, get_environment.py
├── gromacs/               # All-atom GROMACS bridge (CHARMM36 + mdp templates)
├── file_processor/        # XML data extraction helpers
└── message.json           # Bilingual CLI message catalog
```

## Where to Go Next

This toolkit follows a strict linear workflow, so the recommended reading path mirrors the pipeline order:

1. **[Quick Start](2-quick-start)** — install and run your first commands.
2. **[CLI Command Reference](3-cli-command-reference)** — the complete flag catalog introduced above.
3. **[First Simulation Walkthrough](4-first-simulation-walkthrough)** — end-to-end PDB → results.
4. Then descend into **[Architecture Overview](5-architecture-overview)** and the **Pre-Simulation Pipeline** pages, starting with **[PDB-to-XML System Builder](6-pdb-to-xml-system-builder)** and **[Coarse-Grained Force Field Models](7-coarse-grained-force-field-models)** to understand HPS/3SPN parameterization.
5. For the analysis half, study **[System Naming and Topology Convention](10-system-naming-and-topology-convention)** before **[Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handling)** — the directory-naming rule is the most common beginner stumbling block.
6. Finally, explore the extensions: **[GPU-Accelerated Parallel Computing with PyTorch](15-gpu-accelerated-parallel-computing-with-pytorch)**, **[LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel)**, and **[GROMACS All-Atom Simulation Bridge](17-gromacs-all-atom-simulation-bridge)**.

The README also maintains a troubleshooting section covering PDB conversion failures, elastic-network setup errors, and coordinate-extraction issues that stem from the naming convention [README.md](README.md#L218-L239) — consult it if any phase-2 command rejects your directory.