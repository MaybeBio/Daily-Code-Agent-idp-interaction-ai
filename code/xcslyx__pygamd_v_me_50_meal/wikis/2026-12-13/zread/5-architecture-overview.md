

`pygamd_v_me_50_meal` (v0.8.6) is a coarse-grained molecular dynamics toolkit for **biomolecular condensate simulations** — most notably cGAS–DNA liquid–liquid phase separation systems. Its declared purpose in the package metadata is "MD analysis toolkit for cGAS-DNA simulations", built on Python ≥3.11 with `pygamd`, `torch`, `biopython`, and `semantic_kernel` as first-class dependencies. This page maps the complete architectural territory: how the code is layered, how a single CLI dispatches into five distinct execution channels, and how data flows from a PDB file to publication-ready plots. Subsequent pages in this catalog zoom into each layer individually; here we establish the mental model that makes those deep dives legible.

Sources: [pyproject.toml](pyproject.toml#L5-L18), [\_\_init\_\_.py](pygamd_v_me_50_meal/__init__.py#L1-L8)

## Design First Principle: The Directory Name Is the System Contract

The single most important architectural decision in this codebase is that **the system directory name encodes the entire system composition**. A folder named like `40A-256+20B-512` is not a label — it is a machine-readable declaration meaning "40 chains of molecule type A, each 256 residues, plus 20 chains of type B at 512 residues". The `Data` class parses this convention with the regex `(\d+)([a-zA-Z\d]+)(?:-(\d+))?` applied to `+`-joined segments, and from it constructs the canonical in-memory registry: `mol_class_dict` mapping each molecule type to `[count, length, [start_index, end_index]]`, plus aggregate values like `particle_num`. Known molecule lengths (e.g., `cGAS: 522`, `MED1: 627`, `Na: 1`) are pre-registered in `length_dict`; unknown types prompt the user interactively.

This convention is load-bearing across every subsystem: the CLI analysis mode instantiates `Data(path)` once and threads it into every calculator; the LLM agent's system prompt explicitly validates the format ("40A-256+20B-512") and refuses non-conforming names; and the analysis calculators use the `[start, end]` index ranges to slice trajectory particles by molecule type. Understanding this contract is prerequisite to reading any other module.

Sources: [data.py](pygamd_v_me_50_meal/data.py#L8-L14), [data.py](pygamd_v_me_50_meal/data.py#L37-L63), [agent.py](pygamd_v_me_50_meal/agent/agent.py#L61-L71)

## The Layered Architecture

The codebase organizes into five cooperating layers plus two extended subsystems. Each layer communicates with its neighbors through narrow, well-defined interfaces: XML files for the build boundary, `Data` instances for the analysis boundary, and structured `dict` messages for the agent boundary. The diagram below shows these layers and their permitted communication paths — note that the external PYGAMD engine (`poetry.cu_gala`) and the GROMACS binary are **outside** the package; the toolkit orchestrates them via their Python bindings and subprocess calls respectively.

```mermaid
flowchart TB
    CLI["Entry Layer — __main__.py<br/>(vssk50 / vssk50_en console scripts)"]
    MSG["i18n Layer — message.json<br/>(bilingual message dictionaries)"]

    subgraph IDENTITY["Identity Layer"]
        DATA["Data singleton<br/>(system-name parser, molecule registry)"]
    end

    subgraph BUILD["Pre-Simulation Layer"]
        XMLG["XMLGenerator<br/>PDB → XML + ENM + rigid bodies"]
    end

    subgraph EXEC["Simulation Execution Layer"]
        SPS["SingleProteinSimulation<br/>Protein_RNA_run.py"]
        GALA[["PYGAMD poetry.cu_gala<br/>(external GPU engine)"]]
        FF["AHDH / WFDH force fields,<br/>harmonic bonds"]
    end

    subgraph ANALYSIS["Post-Simulation Analysis Layer"]
        CALC["pygamd_analysis calculators<br/>(Rg, RMSD, contact map, MSD...)"]
        SUB["sequence_analysis /<br/>molecule_topology_analysys"]
    end

    subgraph FOUNDATION["Compute Foundation"]
        FUNC["Functions.py (torch math)"]
        CONST["constants.py (AA parameters)"]
    end

    subgraph EXTENDED["Extended Subsystems"]
        AGENT["Semantic Kernel Agent<br/>(DeepSeek + tool plugins)"]
        GMX["GromacsMDRunner<br/>(CHARMM36 all-atom)"]
    end

    MSG --> CLI
    CLI --> AGENT
    CLI --> DATA
    DATA --> XMLG
    XMLG --> GALA
    SPS --> GALA
    FF --> GALA
    DATA --> CALC
    CALC --> SUB
    CALC --> FUNC
    FUNC --> CONST
    AGENT --> CALC
    CLI --> GMX
```

The layer inventory below summarizes each layer's location, responsibility, and key classes, all of which are verified in the source tree:

| Layer | Location | Responsibility | Key Classes / Files |
|---|---|---|---|
| Entry | `__main__.py` (423 lines) | Bilingual CLI, mode dispatch, version check | `main()`, `run_main(lang)` |
| Identity | `data.py` | Parse system name → molecule registry | `Data` (singleton) |
| Pre-Simulation | `simulate_creation/` | PDB → PYGAMD XML, ENM bonds, rigid bodies, DNA models | `XMLGenerator`, `xml_converter` |
| Simulation | `simulation_runner/`, root scripts | Configure and launch PYGAMD GPU engine | `SingleProteinSimulation`, `Protein_RNA_run.py` |
| Analysis | `pygamd_analysis/` | Parallel trajectory analysis + plotting | 15+ calculator classes |
| Compute Foundation | `Functions.py`, `constants.py` | Torch-accelerated math, amino acid parameter tables | `Functions`, 3 parameter dicts |
| Extended | `agent/`, `gromacs/` | LLM orchestration; all-atom bridge | `agent.py`, `GromacsMDRunner` |

Sources: [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L44-L59), [data.py](pygamd_v_me_50_meal/data.py#L5-L22), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L12-L26), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L14-L33), [Functions.py](pygamd_v_me_50_meal/Functions.py#L12-L14), [constants.py](pygamd_v_me_50_meal/constants.py#L1-L7)

## Execution Channels: One CLI, Five Mutually Exclusive Modes

`__main__.py` implements a **priority-ordered dispatch chain** — the first matching flag wins and the process exits, so modes are mutually exclusive by construction. The chain is deliberately ordered so that subsystems needing no `-p` path (agent, sequence analysis) and external-engine invocations (GROMACS) are checked before the PYGAMD-native pipeline. Only if none of those fire does the code fall through to instantiating the `Data` singleton and evaluating the analysis flag cluster.

```mermaid
flowchart TD
    S["vssk50 / vssk50_en"] --> V["check_update()"]
    V --> P["argparse parse_args()"]
    P --> Q1{"-agent ?"}
    Q1 -- yes --> A1["asyncio.run(agent.main())<br/>Semantic Kernel REPL"]
    Q1 -- no --> Q2{"-seq_analysis ?"}
    Q2 -- yes --> A2["SequenceAnalyzer<br/>NCPR / aromaticity / hydrophobicity"]
    Q2 -- no --> Q3{"-gromacs_pdb or -gromacs_pdb_dir ?"}
    Q3 -- yes --> A3["GromacsMDRunner<br/>box build + run_simulation"]
    Q3 -- no --> Q4{"-pdb2xml ?"}
    Q4 -- yes --> A4["XMLGenerator(...)"]
    Q4 -- no --> A5["Data(path) singleton"]
    A5 --> Q5{"analysis flags:<br/>-xyz -cm -em -rg -rmsd -rmsf<br/>-mass_density -msd -eed -nc<br/>-draw -bond -angle -dihedral"}
```

The five channels are compared below. Note that legacy console scripts `v50`/`v50_en` exist only to print a deprecation notice directing users to `vssk50` — since v0.6.0 the active commands are `vssk50` (Chinese) and `vssk50_en` (English):

| Channel | Trigger Flag | Target | Needs `-p` Path | Key Defaults |
|---|---|---|---|---|
| LLM Agent | `-agent` | `agent.agent.main()` (asyncio) | No | DeepSeek API, auto function calling |
| Sequence Analysis | `-seq_analysis` | `SequenceAnalyzer` | No (`-seq` instead) | sliding window = 15 |
| GROMACS All-Atom | `-gromacs_pdb` / `-gromacs_pdb_dir` | `GromacsMDRunner` | No | 300 K, GPU 0, 50M steps (100 ns) |
| System Builder | `-pdb2xml` | `XMLGenerator` | Inferable from PDB path | box size = 100 nm |
| PYGAMD Analysis | `-xyz`, `-cm`, `-rg`, ... | Calculator classes | Yes | contact r_cut = 4.0 Å |

Sources: [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L37-L59), [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L206-L211), [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L279-L299), [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L318-L327), [pyproject.toml](pyproject.toml#L38-L43)

## The Data Flow: Build → Simulate → Analyze

The core pipeline follows a strict linear dependency: **PDB structures are compiled to XML, XML is consumed by the GPU engine, trajectories are sliced by the `Data` registry, and calculators emit plots and statistics**. The boundary artifact between build and simulate is the XML file (with an optional generated run script via `gen_run_file=True`); the boundary artifact between simulate and analyze is the `chain_xyz/` coordinate directory that `CoordinatesProcessor` extracts from trajectory dumps.

At the build boundary, `XMLGenerator` (the largest module in the package, ~1160 lines) maps full-atom PDB residues to coarse-grained beads via `pro_res_map` (20 standard amino acids plus the protonation variant `HIE`), each carrying a one-letter code and per-residue bead count. Three structure-enhancement options are accepted at construction: `add_enm_bond` (elastic network domains, e.g. `"159-522,523-600"`), `add_rigid_body`, and `add_domain` (promoting domain residues to distinct particle types like `AD`), alongside `dna_model` selection (`"1"` = 3SPN, `"2"` = 2BeadMittal).

At the simulation boundary, `SingleProteinSimulation` wires the XML into the PYGAMD engine through an explicit assembly sequence: `XMLReader` → `PerformConfig(gpu)` → `AllInfo` → `Application(dt)`, then attaches a `NeighborList` (excluding bonded/angle/dihedral pairs), an `AHDHForce` (Ashbaugh–Hatch short-range + Debye–Hückel electrostatics, ε=0.8368, Debye length 0.794), and `BondForceHarmonic` (B–B, k=8033.28, r₀=0.38). Temperatures are converted to reduced units (`T·R/1000`). The standalone `Protein_RNA_run.py` template demonstrates the same assembly manually, including salt-concentration-dependent screening: `kappaD = 13.603·√((50/c)·(T/300))` calibrated for 50 mM NaCl.

The analysis boundary then hosts the calculator fleet. Each calculator follows the same shape: accept `(path, data)` plus parameters, load its bilingual messages from `pygamd_analysis/message.json`, and expose a `*_parallel()` or `calculate()` method that spawns multiprocessing workers and dispatches tensor math to GPU or CPU:

| Calculator | CLI Flag | Metric | Notable Default |
|---|---|---|---|
| `CoordinatesProcessor` | `-xyz` | Chain-wise coordinate extraction | `-remove_condensate_pbc` option |
| `ContactMapCalculator` | `-cm` | Inter-molecular contact matrices | r_cut = 4.0 Å |
| `EnergyMapCalculator` | `-em` | Pairwise energy matrices | shares r_cut with contact map |
| `RgCalculator` | `-rg` | Radius of gyration (optionally mass-weighted) | mass = True |
| `RMSD`/`RMSFCalculator` | `-rmsd` / `-rmsf` | Structural deviation | reference via `-ref` |
| `MassDensityDistributionCalculator` | `-mass_density` | Density profiles (per-AA via `-amino_acid`) | — |
| `MSDCalculator` | `-msd` | Mean squared displacement | — |
| `EndToEndDistanceCalculator` | `-eed` | Chain end-to-end distance | — |
| `NetworkClusterCalculator` | `-nc` | Node/edge molecular networks | threshold = 10.0 Å |
| `SequenceAnalyzer` | `-seq_analysis` | NCPR, aromaticity, hydrophobicity | window = 15 |
| `BondAnalysys`/`AngleAnalysys`/`DihedralAnalysys` | `-bond` / `-angle` / `-dihedral` | Topology statistics | — |

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L13-L26), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L53-L58), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L36-L57), [Protein_RNA_run.py](pygamd_v_me_50_meal/Protein_RNA_run.py#L17-L41), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L46-L49), [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L123-L200)

## The Compute Substrate: Torch Math and the Parameter Tables

All analysis-layer numerical kernels route through two foundation modules. `Functions.py` provides static methods whose implementations are deliberately **device-agnostic PyTorch operations**: `euclidean_distances` computes pairwise distances via a single matrix product (`torch.mm`) plus broadcast expansions — a formulation that runs unchanged on CUDA or CPU — while `cal_sigma_mat` and `cal_lambda_mat` build residue-pair parameter matrices by averaging amino-acid σ (size) and λ (hydrophobicity) values across two sequences. Calculators like `ContactMapCalculator` detect CUDA availability at construction and select `torch.device("cuda:N")` or `"cpu"` accordingly.

Beneath `Functions` sits `constants.py`, the package's single source of truth for force-field parameters: `HYDROPHOBICITY_LAMBDA`, `AMINO_ACID_SIGMA`, and `AMINO_ACID_CHARGE`. Critically, each table is quadruplicated by residue context — the 20 standard one-letter codes, domain-suffixed variants (`AD`, `RD`, ... from `-add_domain`), N-terminal variants (`A1`, `R1`, ...), and C-terminal variants (`A2`, `R2`, ...) — plus non-protein beads: phosphate (`Ph`), sugar (`Su`), RNA (`Arb` for 3SPN), and DNA (`Ab`, `Gb`, `Cb`, `Tb` for 2BeadMittal). This flat-dictionary design means adding a bead type is a one-line constant edit, with no code changes downstream.

Sources: [Functions.py](pygamd_v_me_50_meal/Functions.py#L36-L80), [constants.py](pygamd_v_me_50_meal/constants.py#L8-L35), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L51-L60)

## Cross-Cutting Concerns: Bilingual Messaging and Singleton State

Two patterns cut across every layer. First, **bilingual (zh/en) messaging** is externalized to JSON rather than inlined: the package root `message.json` serves the CLI (`main_message`) and `Data` (`data_message`), while the analysis subpackage maintains its own `message.json` keyed per calculator (e.g., `contact_map_calculator_message`). A `lang` parameter threads from the console script (`vssk50` → `'zh'`, `vssk50_en` → `'en'`) through constructors into user prompts and printed reports. Packaging is configured to ship all `*.json` as package data, alongside the GROMACS `.mdp` templates and `charmm36.ff` force field directory.

Second, **`Data` is a process-wide singleton** implemented via `__new__` returning a cached `_instance`, with an `_initialized` guard so that molecule-registry parsing (including interactive length prompts) executes exactly once. All calculators and agent tools receive the same `Data` instance, guaranteeing a consistent view of molecule indices within one process.

> [!TIP]
> The singleton has a sharp edge worth remembering during debugging: because `__init__` sets `_initialized` on first construction, a second `Data(path_b)` call after `Data(path_a)` returns the *original* instance configured for path A. Never re-point the singleton at a second system within one Python process.

> [!TIP]
> The `*_agent.py` twin classes (e.g., `CoordinatesProcessorAgent`, `RgCalculatorAgent`) exist because the standard calculators make interactive `input()` calls — GPU selection prompts would deadlock an LLM tool invocation. The headless agent variants accept explicit parameters and return structured `{"messages": [...]}` dicts, which is exactly the contract Semantic Kernel's function calling requires.

Sources: [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L33-L34), [data.py](pygamd_v_me_50_meal/data.py#L19-L31), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L18-L21), [pyproject.toml](pyproject.toml#L26-L32), [pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L8-L28)

## Extended Subsystems at a Glance

Two subsystems extend the core pipeline beyond PYGAMD. The **LLM agent** (`agent/agent.py`) layers a Semantic Kernel `Kernel` over a DeepSeek chat completion endpoint (OpenAI-compatible client at `api.deepseek.com/v1`, 120-second timeout, two retries), registers two tool plugins — `PygamdAnalysis` (coordinate processing, contact map, Rg, topology statistics) and `GetEnvironment` (OS/CWD/`ls -la` introspection) — and enables `FunctionChoiceBehavior.Auto()` so the model self-selects tools in an interactive REPL. Its system prompt encodes the pipeline's dependency rules as policy: coordinates must exist before analyses, PBC removal is mandatory for density calculations, and system names must match the naming contract.

The **GROMACS bridge** (`gromacs/run_gromacs_from_pdb.py`) provides the all-atom escape hatch: `GromacsMDRunner` classifies a PDB by residue vocabulary using Bio.PDB (protein/RNA/DNA sets), assembles the simulation box under CHARMM36 using `.mdp` templates from `all_atom_mdp/`, and shells out to the GROMACS binaries — single-file or batch-directory execution, parameterized by temperature, GPU ID, and step count.

```mermaid
flowchart LR
    U["User (natural language)"] --> LLM["DeepSeek model<br/>via Semantic Kernel"]
    LLM -- "auto function calling" --> P1["PygamdAnalysis plugin<br/>process_coordinates / cal_contact_map /<br/>cal_rg / analysis_molecular_topology"]
    LLM --> P2["GetEnvironment plugin<br/>check_environment"]
    P1 --> CALC["*_Agent calculator variants<br/>(headless, dict-returning)"]
    P2 --> FS["Filesystem introspection"]
    CALC --> OUT["structured {'messages': [...]}"]
```

Sources: [agent.py](pygamd_v_me_50_meal/agent/agent.py#L20-L59), [get_environment.py](pygamd_v_me_50_meal/agent/get_environment.py#L12-L40), [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L11-L23), [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L26-L58), [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L189-L196)

## Where to Go Next

This overview established the five-layer map, the five CLI channels, and the three boundary artifacts (XML, trajectory coordinates, `Data` registry). The natural reading path follows the pipeline itself. To trace the build boundary in depth, start with [PDB-to-XML System Builder](6-pdb-to-xml-system-builder), then examine the interaction models in [Coarse-Grained Force Field Models](7-coarse-grained-force-field-models) and the domain enhancement options in [Elastic Network and Rigid Bodies](8-elastic-network-and-rigid-bodies). The engine assembly sequence is dissected in [PYGAMD Simulation Runner](9-pygamd-simulation-runner), while the naming contract that `Data` enforces gets its own treatment in [System Naming and Topology Convention](10-system-naming-and-topology-convention).

On the analysis side, [Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handground) → [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics) → [Condensate Analyses: Contact Map, Density, Clustering](13-condensate-analyses-contact-map-density-clustering) walk the calculator fleet in pipeline order, and [Sequence Analysis: NCPR, Aromaticity, Hydrophobicity](14-sequence-analysis-ncpr-aromaticity-hydrophobicity) covers the path-independent channel. For infrastructure concerns, [GPU-Accelerated Parallel Computing with PyTorch](15-gpu-accelerated-parallel-computing-with-pytorch) formalizes the torch/multiprocessing substrate summarized here, and the extended subsystems are fully documented in [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel) and [GROMACS All-Atom Simulation Bridge](17-gromacs-all-atom-simulation-bridge). Finally, keep [Amino Acid Constants and Parameter Reference](18-amino-acid-constants-and-parameter-reference) at hand as the tabular companion to `constants.py`.