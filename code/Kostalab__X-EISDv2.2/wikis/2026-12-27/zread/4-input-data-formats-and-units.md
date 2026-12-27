

X-EISD scores structural ensembles against experimental observables, which means the single most common source of first-run failures is a data file that doesn't match what the parsers expect. This page is the complete reference for what you feed X-EISD: the data-folder naming convention, the accepted file formats for each observable (SAXS, chemical shifts, FRET, J-couplings, NOE, PRE, RDC, hydrodynamic radius), the back-calculated prediction layouts, and the physical units and uncertainties each module assumes. By the end, you will be able to assemble a valid data directory from raw experimental files and predictor outputs without guessing.

![X-EISD](https://github.com/Kostalab/X-EISDv2.2/blob/main/docs/xeisd_ascii.png?raw=true)

Sources: [usage.rst](/docs/usage.rst#L4-L10), [parser.py](/src/xeisd/components/parser.py#L1-L11)

## The Data-Folder Convention: `exp_` and `bc_` Prefixes

X-EISD discovers your inputs by filename pattern, not by interactive selection. You point the CLI at one data folder (`-df` / `--data-files`), and the tool collects every file whose name **starts with `exp_`** (experimental observations) or **starts with `bc_`** (back-calculated predictions). The file **extension** identifies the observable module: `.saxs`, `.cs`, `.fret`, `.jc`, `.noe`, `.pre`, `.rdc`, `.rh`. For example, a minimal SAXS-plus-CS study has four files: `exp_example.saxs`, `bc_example.saxs`, `exp_example.cs`, `bc_example.cs`.

Sources: [cli_score.py](/src/xeisd/clis/cli_score.py#L9-L23), [usage.rst](/docs/usage.rst#L33-L44)

A common SAXS workflow is to generate a prediction JSON with SPyCi-PDB (via CRYSOL or Pepsi-SAXS), copy it into the data directory renamed as `bc_*.saxs`, and then run `xeisd score` or `xeisd optimize` directly on that folder. If you supply `-pdbs` with a PDB pool but no `bc_` file for some module, X-EISD back-calculates the missing predictions for you using its integrated calculators.

Sources: [usage.rst](/docs/usage.rst#L46-L50), [cli_score.py](/src/xeisd/clis/cli_score.py#L1-L7)

The eight modules and their filename extensions are defined as canonical name constants in the components package:

| Module | Extension | Experimental source options |
|---|---|---|
| `saxs` | `.saxs` | SASBDB curve `.DAT`, CUSTOM CSV, SPyCi-PDB JSON (bc) |
| `cs` | `.cs` | NMR-STAR (BMRB), CUSTOM CSV, UCBShift JSON (bc) |
| `fret` | `.fret` | CUSTOM CSV |
| `jc` | `.jc` | NMR-STAR coupling constants, CUSTOM CSV |
| `noe` | `.noe` | NMR-STAR homonuclear/distances, CUSTOM CSV |
| `pre` | `.pre` | NMR-STAR (ΔR₂ or as distance/NOE style), CUSTOM CSV |
| `rdc` | `.rdc` | NMR-STAR, CUSTOM CSV |
| `rh` | `.rh` | CUSTOM CSV (single values) |

Sources: [parser.py](/src/xeisd/components/parser.py#L39-L47), [__init__.py](/src/xeisd/components/__init__.py#L44-L61)

## How Parsing Actually Works

Internally, `parse_data` walks each detected module and dispatches to a dedicated parser; for experimental data it **tries the NMR-STAR reader first and falls back to the CUSTOM CSV reader** when the first line is the CSV header (the parsers raise a `TypeError` when line one begins with `index,`, which triggers the CSV path). Back-calculated files are attempted as JSON first — the layout was designed around SPyCi-PDB output — and everything ends up as a `Stack` object holding a pandas DataFrame plus optional error (σ) and mu fields consumed by the scorers.

Sources: [parser.py](/src/xeisd/components/parser.py#L273-L342), [parser.py](/src/xeisd/components/parser.py#L344-L367), [parser.py](/src/xeisd/components/parser.py#L100-L118)

```mermaid
flowchart TD
    A["Data folder (-df)"] --> B{"Filename scan"}
    B -->|"exp_*"| C["Experimental parsers"]
    B -->|"bc_*"| D["Back-calculated readers"]
    C --> C1["NMR-STAR reader"]
    C1 -->|"TypeError: header == index,"| C2["CUSTOM CSV reader"]
    C1 --> E["Stack(name, DataFrame, sigma, mu)"]
    C2 --> E
    C3["SAXS .DAT / beamline q,r,s header"] --> E
    D -->|"JSON parses"| F["JSON layout (SPyCi-PDB)"]
    D -->|"no JSON"| G["Live back-calculation<br/>(SPyCi-PDB / CRYSOL / Pepsi-SAXS / UCBShift)"]
    F --> E
    G --> E
    E --> H["Scoring modules<br/>(chi² / Gaussian likelihoods)"]
```

The diagram above shows the single ingestion path all CLI commands share: pattern discovery, format auto-detection, and normalization into `Stack` objects before any scoring happens.

Sources: [parser.py](/src/xeisd/components/parser.py#L302-L342)

> [!TIP]
> Format detection is header-based, not extension-based: a `.saxs` file whose first line is `index,value,error` is read as CSV, while any other first line is attempted as whitespace-delimited NMR-STAR/SASBDB data. Keep CSV headers exactly as `index,...` (lowercase) — the constants are `index`, `resnum`, `atomname`, `value`, `error`, `lower`, `upper`, `dist_value`.

Sources: [parser.py](/src/xeisd/components/parser.py#L169-L171), [__init__.py](/src/xeisd/components/__init__.py#L9-L16)

## Experimental Files: CUSTOM CSV Column Layouts

When your data is not available from BMRB or SASBDB, use the CUSTOM format: comma-delimited text where **the first line dictates what each column represents** (pandas DataFrame style). The accepted header combinations are:

| Observable | Required columns (header row) | Notes |
|---|---|---|
| SAXS | `index,value,error` | `index` is the **q value** (scattering x-axis), not a row counter |
| CS | `index,resnum,atomname,value,error` | `atomname` e.g. `CA`, `CB`, `H`, `HA`, `N`, `C` |
| FRET | `index,res1,res2,value,scale,error` | includes an efficiency `scale` factor |
| JC | `index,resnum,value,error` | |
| NOE | `index,value,lower,upper,error*` | bounds; `error*` may replace `lower+upper` |
| PRE | `index,value,lower,upper,error*` | same bound-or-error rule as NOE |
| RDC | `index,resnum,value,error` | |
| Rh | `index,value,error` | one hydrodynamic radius per row |

Sources: [parser.py](/src/xeisd/components/parser.py#L49-L66)

> [!TIP]
> The `index` column has two different meanings depending on the module: for every module **except SAXS** it is an alignment key for pairing experimental rows with predictions; for SAXS it is the physical q-axis value of the scattering curve. This is flagged as `!!IMPORTANT!!` in the parser source, and mixing the two up silently corrupts SAXS scoring.

Sources: [parser.py](/src/xeisd/components/parser.py#L67-L71)

The toy example shipped with the repository shows both layouts in practice. `exp_toy.saxs` uses `index,value,error` where index values are q in Å⁻¹ (0.02 → 0.25), and `exp_toy.cs` uses `index,resnum,atomname,value,error` with CA shifts for residues 1–2:

```
index,value,error        ← exp_toy.saxs     index,resnum,atomname,value,error   ← exp_toy.cs
0.02,1.0,0.02                               1,1,CA,53.5,0.2
0.05,0.93,0.02                              2,2,CA,54.5,0.2
```

Sources: [exp_toy.saxs](/examples/toy/data/exp_toy.saxs#L1-L8), [exp_toy.cs](/examples/toy/data/exp_toy.cs#L1-L4)

## Experimental Files: NMR-STAR Inputs

For solution NMR data, X-EISD primarily accepts NMR-STAR formatted files — specifically the block **between `loop_` and `stop_`** tags, without new lines inside. The documented workflow is to copy the relevant loop block from a BMRB entry into a new text file. The chemical-shift parser locates the `_Atom_chem_shift.Val`, `Val_err`, and `Atom_ID` tags to learn which whitespace-separated column holds the shift, its uncertainty, and the atom name, then reads every data row below.

Sources: [parser.py](/src/xeisd/components/parser.py#L1-L38), [parser.py](/src/xeisd/components/parser.py#L160-L193)

The generic NMR-STAR reader for JC, RDC, NOE, and PRE follows the same tag-scanning strategy (`Val`, `Val_err`); NOE and PRE additionally recognize `Val_max` and `Val_min` bound columns, treating `.` placeholders as 0.0 before storing `upper`/`lower` values. SAXS curves from SASBDB-style beamline exports are also handled: a whitespace file whose first line is exactly three tokens like `q1`, `r1`, `s1` (a q/r/s triple) is recognized as a beamline header and skipped rather than parsed as data.

Sources: [parser.py](/src/xeisd/components/parser.py#L196-L241), [parser.py](/src/xeisd/components/parser.py#L121-L128)

## SAXS Inputs: q-Grid Rules, Interpolation, and Filtering

SAXS deserves its own section because it is the only module where the experimental and predicted data live on **grids that may differ**. The momentum transfer q is in **inverse ångströms (Å⁻¹)**. Experimental input is a CSV with `index,value,error`; a back-calculated JSON supplies a `format` array of q values plus one intensity array per PDB. Native `score` and `optimize` expect profile arrays in the **same natural filename order as the PDB pool**, while the integrated workflow aligns precomputed predictions to the pool by basename instead.

Sources: [usage.rst](/docs/usage.rst#L52-L56), [helper.py](/src/xeisd/components/helper.py#L229-L242)

X-EISD automatically interpolates every back-calculated profile onto the experimental q-grid using linear interpolation **with linear extrapolation outside the calculated range**. Consequently, your calculated grid must span every retained experimental q value — otherwise the edges are extrapolated rather than measured. Two optional knobs modify the experimental grid before scoring: `--saxs-scale-factor` multiplies predicted intensities after interpolation, and qRg filtering (`--rg` together with `--saxs-qrg-max`) keeps only experimental points satisfying `q·Rg ≤ cutoff`; note that Rg is used *only* for this filtering, never by the interpolation itself.

Sources: [usage.rst](/docs/usage.rst#L56-L58), [helper.py](/src/xeisd/components/helper.py#L170-L226), [usage.rst](/docs/usage.rst#L206-L222)

The live back-calculation path enforces grid consistency hard: if two conformers' predicted profiles arrive on different q-grids, the calculation fails with an explicit error rather than guessing an alignment.

Sources: [helper.py](/src/xeisd/components/helper.py#L505-L510)

## Back-Calculated Files: SPyCi-PDB JSON Layouts

Precomputed predictions use a JSON dictionary whose `"format"` key carries the coordinate system and whose remaining top-level keys are **PDB filenames** mapped to that conformer's predicted values. Two concrete shapes exist:

**SAXS JSON** — `"format"` is the q-grid array; each PDB key maps to an intensity array of identical length:

```json
{
  "format": [0.02, 0.05, 0.1, 0.15, 0.2, 0.25],
  "model1.pdb": [1.1, 1.0, 0.86, 0.69, 0.51, 0.4],
  "model2.pdb": [0.9, 0.86, 0.72, 0.53, 0.37, 0.26]
}
```

Sources: [bc_toy.saxs](/examples/toy/data/bc_toy.saxs#L1-L35), [helper.py](/src/xeisd/components/helper.py#L229-L242)

**Chemical-shift JSON** — `"format"` holds `{"res": [...]}` (the residue-number list); each PDB key maps to a dictionary of atom names with one predicted shift per residue:

```json
{
  "format": {"res": [1, 2]},
  "model1.pdb": {"CA": [54.0, 54.0]},
  "model2.pdb": {"CA": [53.0, 55.0]}
}
```

Sources: [bc_toy.cs](/examples/toy/data/bc_toy.cs#L1-L27), [helper.py](/src/xeisd/components/helper.py#L298-L319)

The generic JSON reader in `parse_data` handles the remaining modules' SPyCi-PDB outputs, dropping the `format` key for NOE and PRE. Predicted chemical shifts are aligned to experimental rows by residue number and atom name; by default the first residue-number match is used, while `--cs-chain-mode mean-equivalent` averages all predictions sharing a residue number (intended for experimentally equivalent homomer chains) and fails explicitly if fewer than two matches exist. The pH passed to live UCBShift prediction is controlled with `--cs-ph` (default 5).

Sources: [parser.py](/src/xeisd/components/parser.py#L344-L363), [helper.py](/src/xeisd/components/helper.py#L245-L295), [usage.rst](/docs/usage.rst#L67-L88)

## Units and Uncertainty Reference

Use **experimentally reported uncertainties**, expressed in the **same units as each observable** — the likelihood math assumes σ means what your source experiment reported. The canonical unit assignment is:

| Observable | Value unit | Uncertainty unit |
|---|---|---|
| SAXS intensity | arbitrary/experimental intensity units | same as intensity |
| SAXS q | Å⁻¹ | n/a (grid coordinate) |
| Chemical shift | ppm | ppm |
| J-coupling | Hz | Hz |
| RDC | Hz | Hz |
| NOE / PRE distances | Å | Å |
| Hydrodynamic radius (Rh) | Å | Å |

Sources: [usage.rst](/docs/usage.rst#L60-L64)

When predictions are used without an explicit uncertainty model, X-EISD falls back to **default back-calculator uncertainties** calibrated per module (following Lincoff et al. 2020; CS errors are the per-atom UCBShift values in ppm). If you back-calculate live, these defaults attach automatically; you can override any of them per module.

| Module | Default σ | Module | Default σ |
|---|---|---|---|
| PRE | 0.0001 | RDC | 0.88 |
| NOE | 0.0001 | Rh | 0.812 |
| SAXS | 0.006 | CS | `C` 0.84, `CA` 0.81, `CB` 1.00, `H` 0.31, `HA` 0.19, `N` 1.81 (ppm) |
| FRET | 0.0074 | JC | `A` √0.14, `B` √0.03, `C` √0.08 |

Sources: [__init__.py](/src/xeisd/components/__init__.py#L63-L76)

To override, pass `--custom-error` with a `.txt` file where **line one is the module name and line two is the custom error** — a plain float for most modules, or a Python-style dict for per-atom CS:

```
pre 0.003
noe 0.0023
fret 0.004
cs {'C':1.2,'CA':0.84,'CB':1.11,'H':0.56,'HA':0.10}
```

Sources: [parser.py](/src/xeisd/components/parser.py#L244-L270)

## Putting It Together: The Toy Dataset

The repository distributes a complete, runnable fixture that exercises every format described on this page — three invented three-residue Cα traces with synthetic predictions that deliberately make the model1+model2 pair beat any single conformer. Its data folder is a template you can imitate:

```
examples/toy/
├── README.rst                  ← run instructions
├── pool/                       ← PDB ensemble (model1.pdb … model3.pdb)
├── study.json                  ← workflow configuration
└── data/
    ├── exp_toy.saxs            ← experimental CSV: index,value,error
    ├── exp_toy.cs              ← experimental CSV: index,resnum,atomname,value,error
    ├── bc_toy.saxs             ← predicted JSON: format q-grid + per-PDB arrays
    └── bc_toy.cs               ← predicted JSON: format.res + per-PDB atom dicts
```

Sources: [toy/README.rst](/examples/toy/README.rst#L1-L20), [study.json](/examples/toy/study.json#L1-L32)

Two commands reproduce the documented result — direct scoring and the full workflow:

```bash
xeisd score -pdbs examples/toy/pool -df examples/toy/data -o toy_score.json
xeisd workflow examples/toy/study.json --output toy_results
```

Sources: [toy/README.rst](/examples/toy/README.rst#L9-L14)

## Pre-Flight Validation Checklist

Before launching an optimization, verify your data folder against this list — each item maps to a concrete parser requirement documented above:

1. Every experimental file starts with `exp_`, every prediction file with `bc_`, and the extension matches the module (`.saxs`, `.cs`, `.fret`, `.jc`, `.noe`, `.pre`, `.rdc`, `.rh`).
2. CSV headers use the exact lowercase column names from the table; for SAXS, `index` contains q values in Å⁻¹, not row numbers.
3. NMR-STAR files contain only the `loop_`…`stop_` block, and SAXS beamline files either omit the q/r/s header or use the recognized three-token form.
4. Back-calculated SAXS JSON grids span the full retained experimental q-range (else edge points are linearly extrapolated), and profile arrays follow the PDB pool's filename order in native mode.
5. CS JSON keys cover every `resnum,atomname` pair present in the experimental CSV — alignment errors are raised explicitly, not skipped.
6. Uncertainties are the experimentally reported ones in matching units, or a deliberate `--custom-error` override.

Sources: [cli_score.py](/src/xeisd/clis/cli_score.py#L9-L23), [parser.py](/src/xeisd/components/parser.py#L49-L71), [usage.rst](/docs/usage.rst#L52-L64), [helper.py](/src/xeisd/components/helper.py#L170-L226)

## Where to Go Next

With your data directory assembled, the natural progression is to wire it into a run. Start with [Quick Start](2-quick-start) if you haven't executed your first command yet, or jump directly to [JSON Study Configuration](14-json-study-configuration) to drive multi-branch studies from a single file like `examples/toy/study.json`. If you will generate predictions rather than supplying `bc_` files, read [SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs) and [Live Chemical Shifts with UCBShift](18-live-chemical-shifts-with-ucbshift) — both consume exactly the JSON layouts described here. Finally, to understand what X-EISD does with your σ columns once they are loaded, continue to [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring); the full command surface is cataloged in [Command-Line Interface and Lazy Loading](23-command-line-interface-and-lazy-loading).
