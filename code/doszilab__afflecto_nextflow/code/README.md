# AFflecto-Nextflow

Automated Nextflow workflow for generating conformational ensembles of intrinsically disordered proteins from AlphaFold structures.

The workflow supports:

- Automatic disorder region classification from AlphaFold structures (based on pLDDT)
- Optional user-provided region classification TSV files
- Containerized ensemble generation with FReSa
- Parallel execution with Nextflow
- Local Linux execution
- Reuse of completed tasks with Nextflow `-resume`

New users can follow [Installation](#installation), then [run the bundled example](#running-the-workflow).

---

# Overview

AFflecto-Nextflow processes one or multiple AlphaFold protein structures (`.pdb`, `.cif`, `.mmcif`) and generates conformational ensembles using the AFflecto/FReSa framework.

# Sampling strategy

AFflecto uses two complementary conformational sampling strategies to generate realistic ensembles of intrinsically disordered proteins. The single-residue-based sampling (SRS) strategy generates conformations independently for each residue, while the three-residue-based sampling (TRS) strategy incorporates local sequence and structural context, making it particularly suitable for partially structured or conditionally folded regions. In AlphaFold structures, such partially structured regions are identified as secondary structural elements with limited tertiary contacts, and are automatically sampled using the TRS strategy to preserve their local structural preferences during ensemble generation. The TRS sampling strategy can be disabled using `--use_TRS false`, in which case all flexible regions, including partially structured regions, are sampled exclusively using the SRS strategy.


Two execution modes are supported:

## 1. Automatic region classification

The workflow automatically:

- reads AlphaFold structures
- detects flexible regions from pLDDT
- runs DSSP to identify and filter out falsely predicted secondary structural elements from AlphaFold structures
- classifies the identified disordered regions as tails, loops, or linkers
- launches ensemble generation

## 2. User-provided region classification

The user provides `.tsv` region files.

In this case:

- DSSP and automatic classification are skipped
- provided TSV annotations are validated

If TRS regions are manually defined in the TSV file, all TRS regions must be fully contained within non-rigid (disordered) regions such as tail, loop, linker, or flexible_prot.

---

# Installation

## Requirements

The tested workstation runs Ubuntu 24.04.5 LTS, Bash, Git 2.43.0, OpenJDK 21, Nextflow 26.10.7, Apptainer 1.5.5 and Python 3.12.3. Host Python runs parameter preparation for the final FReSa task, checks its outputs and writes the batch summary using the standard library. The preprocessing image supplies NumPy, Biopython and DSSP. Nextflow uses standard Linux command-line tools, including `ps` from `procps` for task metrics.

Check the launch environment before running the examples:

```bash
for tool in bash git java nextflow apptainer python3 ps; do
  command -v "$tool" || echo "Missing from PATH: $tool"
done
java -version
nextflow -version
apptainer --version
python3 --version
```

---

## Install Java

```bash
sudo apt update
sudo apt install -y git curl python3 procps openjdk-21-jre-headless
```

Check:

```bash
java -version
```

---

## Install Nextflow

```bash
curl -fsSL https://get.nextflow.io | NXF_VER=26.10.7 bash
chmod +x nextflow
sudo mv nextflow /usr/local/bin/
```

Check:

```bash
nextflow -version
```

---

## Install Apptainer

On the tested Ubuntu 24.04 workstation, installation required the Apptainer PPA. With permission to administer the workstation:

```bash
sudo apt install -y software-properties-common
sudo add-apt-repository -y ppa:apptainer/ppa
sudo apt update
sudo apt install -y apptainer
```

Check:

```bash
apptainer --version
```

---

## Get the workflow

With access to the private repository, clone it and enter the workflow directory:

```bash
git clone https://github.com/doszilab/afflecto_nextflow.git
cd afflecto_nextflow
```

Run the examples below from the checkout directory.

---

## Prepare the input directory

For a first run, prepare the smaller bundled protein:

```bash
mkdir -p input
cp example/A0A178VHQ2_SASDSN2_CF.pdb input/
```

For your own data, point `--input_dir` at a directory containing your structures. In TSV mode, put the matching annotations there too. The bundled examples are already unpacked.

---

# Running the workflow

---

# 1. Standard mode: automatic region classification

In the standard mode, the user only provides a directory containing input structure files. AFflecto automatically identifies and classifies disordered regions, and launches ensemble generation.

Run the protein from the input preparation step:

```bash
nextflow run . \
  -profile local,apptainer,standard \
  --input_dir input \
  --outdir results_standard \
  --n_conformers 5 \
  --fresa_threads 2 \
  --fresa_timeout_min 20
```

This mode:

- computes disordered regions automatically with classification
- generates region TSV files
- runs ensemble generation


# 2. TSV mode: user-provided region classification

In TSV mode, the user provides precomputed region classification files. In this case, AFflecto skips the automatic region classification step and directly launches ensemble generation.

Run both bundled structure/annotation pairs:

```bash
nextflow run . \
  -profile local,apptainer,tsv \
  --input_dir example_TSV \
  --outdir results_tsv \
  --n_conformers 5 \
  --fresa_threads 2 \
  --fresa_timeout_min 20
```

This mode:

- uses user-provided region classification TSV files
- runs ensemble generation

---

The `test` and `test_tsv` profiles run the bundled examples in automatic and TSV mode respectively, requesting five conformers and two threads:

```bash
nextflow run . -profile local,apptainer,test
nextflow run . -profile local,apptainer,test_tsv
```

## Launch directories, images and mounts

Pass the checkout path to Nextflow when launching elsewhere. Relative input and output paths resolve from the launch directory. Quote paths containing spaces. For example, from a writable analysis directory:

```bash
nextflow run "/path/to/workflow checkout" -profile local,apptainer,standard \
  --input_dir "../protein inputs" --outdir "./ensemble results" \
  --n_conformers 5 --fresa_threads 2
```

The example profiles use bundled inputs. For your own data, the input directory must already exist and be readable. Choose an output directory that the launch user can create or write. The work directory defaults to `work/` under the launch directory and can be set with `-w /absolute/path/to/work`. Nextflow 26.10.7 can emit an `export: ... not a valid identifier` warning when it adds a spaced checkout path to the container PATH. The workflow invokes its scripts by full path. The tested runs completed with this warning; a checkout path without spaces avoids it.

The default profiles use the two configured GHCR `oras://` images. Both allowed anonymous pulls on the tested workstation. Nextflow keeps its preprocessing image in `~/.apptainer_nextflow_cache` by default. Direct FReSa launches use Apptainer’s native cache. To choose a shared parent directory for these distinct caches, set the following before launch:

```bash
export NXF_APPTAINER_CACHEDIR="$PWD/container-cache/nextflow"
export APPTAINER_CACHEDIR="$PWD/container-cache/apptainer"
mkdir -p "$NXF_APPTAINER_CACHEDIR" "$APPTAINER_CACHEDIR"
```

Use absolute writable cache paths. To reuse local SIF files, supply `--preprocess_container "/absolute/path/preprocess.sif"` and `--fresa_container "/absolute/path/fresa.sif"` on the same command. Keep those files available for resumed tasks.

The workflow supplies the mounts needed by its scripts and task files. For an additional FReSa mount, pass for example `--apptainer_binds "/data/reference:/reference:ro"`. Use existing absolute host paths and separate multiple mounts with commas. Keep literal commas and colons out of host path names used as bind sources. To persist these options, use a local Nextflow config with `params.apptainer_binds` and pass it with `-c /path/to/local.config`. Nextflow preprocessing can take additional runtime options through `apptainer.runOptions` in that config.

If a host command is missing, install it or add its installation directory to PATH, then repeat the version check. Apptainer must be available as `apptainer` on PATH for Nextflow preprocessing. `--apptainer_bin` selects the executable for the direct FReSa launch only. For a FReSa launch failure, inspect the accession’s `fresa_stderr.log`. For preprocessing mount or image failures, inspect the failing task’s `.command.err` and verify the host paths, cache write permissions and ORAS image reference.

## TSV region files

Each input structure file must have a corresponding TSV file with the same protein identifier.

Example:

```text
AF-P35222.pdb
AF-P35222.tsv
```

Example TSV content:

```text
AF-P35222	1	88	tail
AF-P35222	89	553	rigid
AF-P35222	554	559	loop
AF-P35222	560	680	rigid
AF-P35222	681	781	tail
AF-P35222	4	28	TRS
```

Each data row has four tab-separated fields. The protein identifier must match the structure filename stem. Blank lines and lines starting with `#` are allowed. Base regions can appear in any order and must cover residues 1 through the protein length exactly once, with inclusive endpoints. Each TRS overlay must fit within one non-rigid base region, including when sampling with TRS disabled.

Supported region types:

- rigid
- tail
- loop
- linker
- flexible_prot
- TRS



---

# Resume interrupted runs

Repeat the original launch command from the same directory with `-resume` to reuse cached tasks. Keep the work directory and Nextflow cache. A finalized partial or failed attempt can also be reused. The batch summary is regenerated and still signals adverse results.

For a fresh attempt at one accession, use a new input directory containing only its original structure and, in TSV mode, its matching annotation. Give the run a new output directory and omit `-resume`. For example, from the checkout, using the bundled TSV example:

```bash
retry_dir=$(mktemp -d "$PWD/results_retry_XXXXXX")
mkdir "$retry_dir/input"
cp example_TSV/A0A178VHQ2_SASDSN2_CF.{pdb,tsv} "$retry_dir/input/"
nextflow run . -profile local,apptainer,tsv \
  --input_dir "$retry_dir/input" --outdir "$retry_dir/output" \
  --n_conformers 5 --fresa_threads 2 --use_TRS true
```

For your own retry, substitute the affected inputs and the original profile, container overrides and scientific settings. This creates a separate attempt and summary while preserving the previous batch.

---

# Input files

---

## Structure inputs

Supported formats:

- `.pdb` or `.ent` (PDB format)
- `.cif`
- `.mmcif`

Requirements:

- one chain named A in the first model, numbered consecutively from residue 1 without insertion codes (the generated FReSa region identifiers use these coordinates)
- finite atomic coordinates and an explicit numeric Cα B-factor for each residue, including valid zero
- AlphaFold-style pLDDT values stored in B-factors

---

# Main parameters

| Parameter | Description |
|---|---|
| `-profile` | Use `local,apptainer,standard` for automatic regions or `local,apptainer,tsv` for supplied annotations |
| `-resume` | Reuse matching cached tasks |
| `--input_dir` | Required directory containing structures and, in TSV mode, their annotations |
| `--outdir` | Output directory (default `results`) |
| `--n_conformers` | Requested conformers per protein (default 5). Extra conformers are retained. |
| `--fresa_threads` | FReSa threads per protein (default 10) |
| `--fresa_timeout_min` | FReSa timeout per protein in minutes (default 100) |
| `--use_TRS` | Default `true`. With `false`, flexible regions use SRS exclusively and rigid regions stay rigid. |
| `--place_sidechains` | Default `false`. Set `true` for explicit sidechain placement. This can substantially increase runtime and PDB size. |

For the small example in `input/`:

```bash
nextflow run . -profile local,apptainer,standard --input_dir input --outdir results_sidechains --place_sidechains true --n_conformers 2 --fresa_threads 1
```

# Output structure

The current run’s active accessions are the rows marked `usable_auto` or `usable_tsv` in `<outdir>/input_discovery/input_manifest.tsv`. Reusing an output directory intentionally preserves older protein directories, including results for inputs removed since a previous run.

Start with `<outdir>/batch_summary.json`. A `complete` batch exits zero. For `completed_with_adverse_results`, independent proteins have finished and the run exits nonzero. Read each accession’s status and any input rejection reason. If the current run has no summary or reports `incomplete_reporting`, check `.nextflow.log`.

For proteins that reached FReSa, `*.fresa_meta.json` records valid yield (`complete`, `partial`, or `failed`), child execution outcome and counts. Partial ensembles remain available. Select files marked `valid` in `conformers.tsv` when analysing an ensemble.

Example:

```text
ensembles/AF-P35222/
├── AF-P35222.fresa_meta.json
├── AF-P35222.params_meta.json
├── AF-P35222.pdb
├── AF-P35222.region_meta.json
├── AF-P35222.tsv
├── AF-P35222_params.txt
├── conformers.tsv
├── fresa_check.tsv
├── fresa_stdout.log
├── fresa_stderr.log
└── PDBs/
```

---

# Nextflow working directories

During execution, Nextflow creates:

```text
work/
.nextflow/
.nextflow.log
```

## Important

### `work/`

Keep both `work/` (task outputs) and `.nextflow/` (task cache) to resume from this launch directory.

---

### `.nextflow.log`

Workflow execution logs.

Safe to delete.

---

# Cleaning workflow cache

Preview cleanup:

```bash
nextflow clean -n
```

Clean cache:

```bash
nextflow clean -f
```

---

# Parallelization model

AFflecto-Nextflow uses two levels of parallelization:

## Protein-level parallelization

Handled by Nextflow.

Multiple proteins can run simultaneously.

---

## Internal FReSa threading

Handled by FReSa itself:

```text
nb_threads
```


---

# Development status

Phase 1 was validated on an Ubuntu 24.04 workstation. The Slurm profile is experimental. See the [v0.2.0 release notes](https://github.com/doszilab/afflecto_nextflow/blob/HEAD/RELEASE_NOTES.md) for the validation summary.

---

# License

The AFflecto Nextflow workflow code is licensed under the [MIT License](https://github.com/doszilab/afflecto_nextflow/blob/HEAD/LICENSE). Copyright (c) 2026 CNRS. FReSa, external databases, example data and third-party dependencies retain their respective licenses and notices.

---

# Citation

If you use AFflecto-Nextflow in scientific work, please cite:

## AFflecto

Pajkos M., Clerc I., Zanon C., Bernadó P., Cortés J.  
**AFflecto: A web server to generate conformational ensembles of flexible proteins from AlphaFold models**  
*Journal of Molecular Biology* (2025), 437(15):169003.  

---

## FReSa

Estaña A., Sibille N., Delaforge E., Vaisset M., Cortés J., Bernadó P.  
**Realistic ensemble models of intrinsically disordered proteins using a structure-encoding coil database**  
*Structure* (2019), 27(2), 381–391.e2.
