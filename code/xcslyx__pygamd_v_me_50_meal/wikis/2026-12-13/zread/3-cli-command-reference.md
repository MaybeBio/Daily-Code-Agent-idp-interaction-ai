

This page is the complete operational manual for every command-line entry point shipped by `pygamd_v_me_50_meal`. After installing the package, you interact with it exclusively through four console commands defined in the packaging metadata, all of which route into a single argument parser (`argparse`) inside `__main__.py`. Here you will learn what each command does, how the tool decides which analysis to run, what every flag means, and how the two interactive modes (the LLM agent and sequence analysis) behave. This page assumes you have already completed the installation steps in [Quick Start](2-quick-start); for a hands-on end-to-end example, continue to [First Simulation Walkthrough](4-first-simulation-walkthrough) afterward.

Sources: [pyproject.toml](pyproject.toml#L38-L43), [__main__.py](pygamd_v_me_50_meal/__main__.py#L75-L200)

## Console Commands at a Glance

The package registers four console scripts under the `[project.scripts]` section of `pyproject.toml`. Two are **current** and two are **legacy shims** kept for backward compatibility. A console script is a shortcut executable that pip installs into your `PATH`, so after `pip install` you can type `vssk50` from any directory without prefixing `python -m`.

| Command | Bound Function | Status | Behavior |
|---|---|---|---|
| `vssk50` | `__main__:main` | ✅ Current | Full CLI, Chinese messages/help |
| `vssk50_en` | `__main__:main_en` | ✅ Current | Full CLI, English messages/help |
| `v50` | `__main__:update_software_name_zh` | ⚠️ Legacy | Prints a notice that the command moved to `vssk50` (since v0.6.0), then exits |
| `v50_en` | `__main__:update_software_name_en` | ⚠️ Legacy | Same notice in English |

The current commands both funnel into the shared function `run_main(lang)` — `vssk50` passes `'zh'` and `vssk50_en` passes `'en'`. Every help string and status message is selected from `message.json` based on that language, so the flag set is identical; only the language of the prompts differs. The legacy `v50`/`v50_en` commands exist purely to print a migration notice pointing users to `vssk50`.

Sources: [pyproject.toml](pyproject.toml#L38-L43), [__main__.py](pygamd_v_me_50_meal/__main__.py#L37-L59), [__main__.py](pygamd_v_me_50_meal/__main__.py#L61-L73)

## How a Command Flows Through the CLI

Every invocation follows the same pipeline before any of your flags are considered: the console script resolves to an entry function, a startup banner prints the installed version, an online update check runs, and only then does `argparse` interpret your flags and enter the dispatch chain. The diagram below shows this full path from your terminal to the analysis modules.

```mermaid
flowchart TD
    subgraph Term["Terminal"]
        C1["vssk50"]
        C2["vssk50_en"]
        C3["v50 / v50_en (legacy)"]
    end
    subgraph Entry["Entry points — pyproject.toml"]
        E1["main()"]
        E2["main_en()"]
        E3["update_software_name_*()"]
    end
    C1 --> E1
    C2 --> E2
    C3 --> E3
    E1 --> RM["run_main(lang='zh')"]
    E2 --> RM2["run_main(lang='en')"]
    E3 --> NOTE["Print migration notice, exit"]
    RM --> VC["check_update() — query Gitee tags"]
    RM2 --> VC
    VC --> AP["argparse parses all flags"]
    AP --> DISP["Priority dispatch chain<br/>(see next section)"]
```

Two things happen on every run that are worth knowing as a beginner. First, the tool greets you and prints the installed version (`p50.__version__`) before checking for updates, so the very first lines of output confirm which version you are running. Second, the update check compares your installed version against the latest tags on the Gitee repository and prints an upgrade hint if a newer tag exists; it falls back to comparing the repository's last push time against your local install time if tags are unavailable. Both checks are wrapped in broad exception handlers, so an offline machine will not crash the CLI — it simply skips the notice.

Sources: [__main__.py](pygamd_v_me_50_meal/__main__.py#L44-L73), [version_check.py](pygamd_v_me_50_meal/version_check.py#L75-L132), [__main__.py](pygamd_v_me_50_meal/__main__.py#L84-L86)

## Dispatch Priority: Which Flag Wins

The most important mental model for this CLI is that **flags are not all equal**. After parsing, the code walks a fixed priority chain; several modes terminate the process with `exit()` once handled, which means they cannot be combined with later analysis flags in the same command. The chain is: agent mode → sequence analysis → GROMACS run → path resolution → PDB-to-XML conversion → general analysis flags. The flowchart traces the exact order.

```mermaid
flowchart TD
    S["Parsed CLI arguments"] --> A1{"-agent?"}
    A1 -- yes --> A2["Interactive LLM agent<br/>agent.main() chat loop"] --> X["exit"]
    A1 -- no --> B1{"-seq_analysis?"}
    B1 -- yes --> B2["SequenceAnalyzer menu:<br/>1 NCPR / 2 Aromaticity / 3 Hydrophobicity"] --> X
    B1 -- no --> C1{"-gromacs_pdb or<br/>-gromacs_pdb_dir?"}
    C1 -- yes --> C2["GromacsMDRunner<br/>(build box, run MD per PDB)"] --> X
    C1 -- no --> D1{"-p provided?"}
    D1 -- no --> D2["Derive path from -get_seq or<br/>-pdb2xml parent dir; else ValueError"]
    D1 -- yes --> D3["path = value of -p"]
    D2 --> E1{"-pdb2xml?"}
    D3 --> E1
    E1 -- yes --> E2["XMLGenerator (ENM / rigid body /<br/>DNA model / run-file generation)"] --> X
    E1 -- no --> F1["Data(path) loads the system"]
    F1 --> G1["Analysis flags evaluated in order:<br/>-get_seq -xyz -cm -em -rg -rmsd -rmsf<br/>-mass_density -msd -eed -nc -draw<br/>-bond -angle -dihedral"]
```

Practically, this ordering gives you three rules of thumb. Rule 1: `-agent`, `-seq_analysis`, and the GROMACS flags are **standalone modes** — they never require `-p`, and each ends the run, so don't append other flags expecting them to also execute. Rule 2: `-pdb2xml` requires a path (either `-p` or a full file path in the `-pdb2xml` value itself) and also terminates after building, since system construction is a distinct phase from analysis. Rule 3: everything after the `Data` object is loaded — the metric, condensate, topology, and drawing flags — operates on your simulation directory, and several of these *can* be chained in one command (for example `-rg -rmsd -rmsf` run sequentially against the same system).

Sources: [__main__.py](pygamd_v_me_50_meal/__main__.py#L203-L213), [__main__.py](pygamd_v_me_50_meal/__main__.py#L214-L276), [__main__.py](pygamd_v_me_50_meal/__main__.py#L278-L299), [__main__.py](pygamd_v_me_50_meal/__main__.py#L301-L327), [__main__.py](pygamd_v_me_50_meal/__main__.py#L357-L420)

> [!TIP]
> Because `-pdb2xml`, `-agent`, `-seq_analysis`, and GROMACS modes call `exit()` after completing, a command like `vssk50 -p system -pdb2xml protein.pdb -rg` will build the XML and **never** compute Rg — the Rg request is silently dropped. Run system building and analysis as separate commands.

## Building a Simulation System from PDB (`-pdb2xml` group)

This flag group converts an all-atom or coarse PDB structure into the XML topology that the PYGAMD engine consumes. The trigger flag is `-pdb2xml`, whose value is either a full path to a PDB file or just a filename when `-p` supplies the directory. The conversion box size defaults to 100.0 nm and can be resized with `-box_size`.

| Flag | Type / Default | Purpose |
|---|---|---|
| `-pdb2xml` | string (path or filename) | Convert a PDB file into a PYGAMD-ready XML |
| `-box_size` | float, default `100.0` | Cubic box size (nm) for the conversion |
| `-add_enm_bond` | string list, e.g. `"159-522,600-800"` | Add elastic-network bonds inside the given residue ranges (1-based, hyphen-separated ranges, comma-separated for multiple) |
| `-add_rigid_body` | string list, same format | Freeze the given residue ranges as rigid bodies |
| `-add_domain` | boolean flag | Assign distinct particle types to domain residues (e.g. `A` → `AD`) using the ENM/rigid-body domain lists |
| `-dna_model` | string, default `"unset"` | Select a DNA–protein model variant |
| `-gen_run_file` | boolean flag | Also generate a ready-to-run PYGAMD dynamics script |

The range-style arguments (`-add_enm_bond`, `-add_rigid_body`) pass through a custom type converter called `str2value` before reaching the generator. It understands several spellings of booleans — including the typo tolerance `"ture"` — and maps `"unset"` to `None` and `"avg"` to the string `"avg"`, otherwise passing the raw string through. The full mapping is shown below.

| Input value (case-insensitive) | Python value |
|---|---|
| `yes`, `y`, `true`, `ture`, `t`, `1` | `True` |
| `no`, `n`, `false`, `f`, `0` | `False` |
| `avg` | `"avg"` (string) |
| `unset` | `None` |
| anything else | passed through unchanged |

A typical build command looks like:

```bash
vssk50 -p /path/to/system -pdb2xml protein.pdb -box_size 150.0 \
       -add_enm_bond "159-522" -add_domain -gen_run_file
```

The mechanics of what the generator does with these inputs — bond placement, particle typing, script templates — are covered in depth in [PDB-to-XML System Builder](6-pdb-to-xml-system-builder), and the domain/residue numbering conventions in [Elastic Network and Rigid Bodies](8-elastic-network-and-rigid-bodies).

Sources: [__main__.py](pygamd_v_me_50_meal/__main__.py#L88-L113), [__main__.py](pygamd_v_me_50_meal/__main__.py#L318-L324), [utils.py](pygamd_v_me_50_meal/utils.py#L5-L15)

## Analysis Flags Reference

Once a `Data` object is loaded for your system directory, the remaining flags are evaluated one by one. Most are boolean switches (`action='store_true'`, meaning you write the flag with no value) that trigger one calculator class; a few take values to tune thresholds or references. Each calculator runs its work with PyTorch-based parallelism, which is detailed in [GPU-Accelerated Parallel Computing with PyTorch](15-gpu-accelerated-parallel-computing-with-pytorch).

**System utilities and coordinates.** `-get_seq` extracts the amino-acid sequence from an XML or PDB file and exits. `-xyz` extracts processed coordinate files and is the prerequisite for nearly every trajectory analysis; it accepts two modifiers — `-remove_condensate_pbc` rewraps the largest condensate to the box center and `-remove_ions_zhy` strips ions. Note that `-remove_enm` and `-o/--output` are accepted by the parser but are **not consumed** by the dispatch code shown above, so setting them has no effect in this version.

**Structural metrics.** `-rg` computes the radius of gyration (`-rg_mass` toggles mass weighting, default on); `-rmsd` and `-rmsf` compute root-mean-square deviation and fluctuation, both optionally against a reference structure given via `-ref`. These three can be chained together in a single invocation and each writes its own outputs. Metric definitions and interpretation are covered in [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics).

| Flag | Type / Default | Purpose |
|---|---|---|
| `-get_seq` | string (path or filename with `-p`) | Extract sequence from an XML/PDB file, then exit |
| `-xyz` | boolean | Extract coordinates from trajectory |
| `-remove_condensate_pbc` | boolean | With `-xyz`: remove PBC and center the largest condensate |
| `-remove_ions_zhy` | boolean | With `-xyz`: remove ions from the XML |
| `-remove_enm` | boolean | Accepted but not dispatched in the current CLI code |
| `-o`, `--output` | string | Accepted but not consumed by the dispatch code |
| `-rg` | boolean | Radius of gyration |
| `-rg_mass` | bool via `str2value`, default `True` | Mass-weight the Rg calculation |
| `-rmsd` | boolean | RMSD over the trajectory |
| `-rmsf` | boolean | RMSF per residue |
| `-ref` | string path | Reference XML for RMSD/RMSF |

**Condensate and dynamics analyses.** `-cm` builds the inter-molecular contact map with a distance cutoff `-r_cut` (default 4.0 Å) and plots automatically. `-em` requests the energy-matrix analogue. `-mass_density` computes mass density profiles, with `-amino_acid` breaking the profile down per amino-acid type. `-msd` and `-eed` yield mean-squared displacement and end-to-end distance respectively. `-nc` builds a network-clustering graph where nodes and edges are molecule types you name via `-nc_node`/`-nc_edge` (e.g. `cGAS` and `MED1`), connected within `-nc_threshold` (default 10.0 Å); if you omit the node/edge types, the CLI lists your system's molecule types and prompts you interactively to pick them by index.

| Flag | Type / Default | Purpose |
|---|---|---|
| `-cm` | boolean | Contact map + automatic plot |
| `-r_cut` | float, default `4.0` | Contact cutoff radius (Å), shared by `-cm` and `-em` |
| `-em` | boolean | Energy matrix + automatic plot |
| `-mass_density` | boolean | Mass density distribution |
| `-amino_acid` | boolean | With `-mass_density`: per amino-acid-type profiles |
| `-msd` | boolean | Mean-squared displacement |
| `-eed` | boolean | End-to-end distance |
| `-nc` | boolean | Network clustering |
| `-nc_node` | string, e.g. `"cGAS"` | Node molecule type for the network |
| `-nc_edge` | string, e.g. `"MED1"` | Edge molecule type for the network |
| `-nc_threshold` | float, default `10.0` | Connection distance threshold (Å) |

**Topology statistics and plotting.** `-bond`, `-angle`, and `-dihedral` compute distribution statistics of bond lengths, angles, and dihedrals from the XML topology. `-draw` takes a comma-separated list such as `"rg,rmsd"` to re-plot already-computed results without recalculating; only `rg` and `rmsd` are recognized draw types. The `-avg` flag exists for averaging without re-calculation but is explicitly marked "not fully functional yet" in its own help text, and defaults to `"unset"`.

Sources: [__main__.py](pygamd_v_me_50_meal/__main__.py#L115-L135), [__main__.py](pygamd_v_me_50_meal/__main__.py#L137-L180), [__main__.py](pygamd_v_me_50_meal/__main__.py#L182-L200), [__main__.py](pygamd_v_me_50_meal/__main__.py#L329-L420)

> [!TIP]
> Invoking `-em` currently reads an attribute `cm_choice` from the parsed arguments (line 352 of `__main__.py`) that is never defined by any `add_argument` call, so this flag will raise an `AttributeError` at runtime rather than produce an energy map. Prefer `-cm` until this is fixed upstream.

## Interactive Modes: LLM Agent and Sequence Analysis

Two flags replace the batch workflow with a conversation or menu. `-agent` launches a Semantic Kernel chat loop backed by a DeepSeek model: it reads `DEEPSEEK_API_KEY` from your environment, or falls back to a secure hidden prompt on first run, then loops on natural-language requests such as "calculate the contact map for system X". The agent's system prompt enforces domain rules — for example, verifying that coordinates are extracted before any metric calculation, and validating that system directory names follow the `数字+分子名称-分子长度` convention (e.g. `40A-256+20B-512`). Type `quit`, `exit`, `q`, or `bye` to leave the loop. Agent internals are documented in [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel).

`-seq_analysis` runs a sequence-property pipeline entirely offline from any trajectory data: it accepts either a file path or a literal sequence string via `-seq` (the code checks with `os.path.exists` to distinguish the two), a sliding window via `-seq_window` (default 15), and an output path via `-seq_output`. It then presents a numbered menu — **1** for NCPR (net charge per residue), **2** for aromaticity, **3** for hydrophobicity — and saves the corresponding plot as a PNG named after your input. Note that this mode requires `-seq`; running it without one prints an error and exits. Plot interpretation belongs to [Sequence Analysis: NCPR, Aromaticity, Hydrophobicity](14-sequence-analysis-ncpr-aromaticity-hydrophobicity).

Sources: [agent/agent.py](pygamd_v_me_50_meal/agent/agent.py#L20-L30), [agent/agent.py](pygamd_v_me_50_meal/agent/agent.py#L61-L103), [__main__.py](pygamd_v_me_50_meal/__main__.py#L214-L276)

## Environment Variables That Control CLI Behavior

Three environment variables alter runtime behavior without any command-line flag, which is useful in scripts, CI, or air-gapped clusters.

| Variable | Effect |
|---|---|
| `PYGAMD_NO_UPDATE_CHECK` | Set to any value to skip the startup update check entirely (recommended for offline or automated environments) |
| `PYGAMD_UPDATE_DEBUG` | Set to any value to print detailed `[pygamd:update]` diagnostics about the version comparison to stderr |
| `DEEPSEEK_API_KEY` | API key for `-agent` mode; if unset, the CLI securely prompts for it at launch |

Additionally, the built-in `-v/--version` flag prints the CLI filename and package version and exits immediately, and the GROMACS mode exposes tuning flags: `-gromacs_pdb` (single structure), `-gromacs_pdb_dir` (batch-run every `.pdb` in a directory), `-gromacs_t` (temperature, default 300.0 K), `-gromacs_gpu` (GPU id, default `"0"`), and `-gromacs_steps` (default 50,000,000 steps ≈ 100 ns). The bridge's internal pipeline is explained in [GROMACS All-Atom Simulation Bridge](17-gromacs-all-atom-simulation-bridge).

Sources: [version_check.py](pygamd_v_me_50_meal/version_check.py#L16-L18), [version_check.py](pygamd_v_me_50_meal/version_check.py#L75-L78), [__main__.py](pygamd_v_me_50_meal/__main__.py#L83-L86), [__main__.py](pygamd_v_me_50_meal/__main__.py#L182-L200), [agent/agent.py](pygamd_v_me_50_meal/agent/agent.py#L20-L22)

## Putting It Together: Example Commands

The recipes below map common beginner goals onto the dispatch chain described above. Each is a complete, copy-pasteable invocation.

| Goal | Command |
|---|---|
| Check installed version | `vssk50 -v` |
| Build XML with elastic network and a run script | `vssk50 -p /path/to/system -pdb2xml protein.pdb -add_enm_bond "159-522" -gen_run_file` |
| Extract coordinates (PBC-corrected, ions removed) | `vssk50 -p /path/to/system -xyz -remove_condensate_pbc -remove_ions_zhy` |
| Chain Rg, RMSD, and RMSF in one run | `vssk50 -p /path/to/system -rg -rmsd -rmsf -ref /path/to/ref.xml` |
| Contact map with 5 Å cutoff | `vssk50 -p /path/to/system -cm -r_cut 5.0` |
| Mass density split by amino-acid type | `vssk50 -p /path/to/system -mass_density -amino_acid` |
| Sequence analysis on a raw sequence string | `vssk50_en -seq_analysis -seq MPLW... -seq_window 15` |
| Natural-language agent session | `vssk50 -agent` |
| Single-structure GROMACS run at 310 K on GPU 1 | `vssk50_en -gromacs_pdb /path/to/protein.pdb -gromacs_t 310 -gromacs_gpu 1` |

Reading the table against the dispatch flowchart explains each row's shape: rows 1, 2, 8, and 9 hit early-exit branches, while rows 3–6 share one `Data` load and can be merged. For example, rows 3 and 4 combine safely into `vssk50 -p system -xyz -remove_condensate_pbc -rg -rmsd -ref ref.xml`, since `-xyz` runs before the metrics and does not call `exit()`.

Sources: [__main__.py](pygamd_v_me_50_meal/__main__.py#L203-L420)

## Where to Go Next

You now hold the complete command surface of the tool. The natural progression through the catalog: revisit [Quick Start](2-quick-start) if installation is still fresh, then work through [First Simulation Walkthrough](4-first-simulation-walkthrough) for a guided end-to-end run that exercises `-pdb2xml` and the analysis flags on a real system. From there, the Deep Dive section explains *why* each flag behaves the way it does — start with [Architecture Overview](5-architecture-overview) for the map, [PDB-to-XML System Builder](6-pdb-to-xml-system-builder) for the build flags, [Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handling) for `-xyz` and its modifiers, and the metric-specific pages [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics) and [Condensate Analyses: Contact Map, Density, Clustering](13-condensate-analyses-contact-map-density-clustering) for the science behind the switches.
