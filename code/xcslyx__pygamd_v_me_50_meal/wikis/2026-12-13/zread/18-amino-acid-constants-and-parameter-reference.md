

This page is the canonical reference for every amino-acid-level numerical constant used in `pygamd_v_me_50_meal`, covering both sides of the simulation lifecycle: **build-time parameters** injected into simulation XML topologies (hydrophobicity λ, size σ, charge, residue mass) and **analysis-time parameters** consumed by sequence-level metrics (charge sets, aromaticity sets, sliding-window defaults). The single point of truth is [`pygamd_v_me_50_meal/constants.py`](pygamd_v_me_50_meal/constants.py#L1-L97), supplemented by the pairwise interaction table in [`new.force_field`](new.force_field#L1-L200) and the model-specific charge/mass rules embedded in [`xml_generator.py`](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L463-L560). Read this page when you need to verify a parameter value, extend the bead alphabet (e.g., adding a new non-canonical residue), or understand why a simulation and its analysis disagree on a property.

Sources: [constants.py](pygamd_v_me_50_meal/constants.py#L1-L97), [new.force_field](new.force_field#L1-L21)

## Parameter Data Flow Architecture

The constants are organized as a hub with two downstream consumption paths. The **build path** turns these numbers into a PYGAMD-readable XML topology via `XMLGenerator`, while the **analysis path** applies them to sequences post-simulation. One architectural caveat is visible immediately: `HydrophobicityAnalyzer` imports from `constants.py`, but `NCPRAnalyzer` and `AromaticAnalyzer` keep local copies of their lookup sets — a duplication to keep in mind when modifying charge definitions.

```mermaid
flowchart LR
    subgraph Central Registry
        C[constants.py<br/>HYDROPHOBICITY_LAMBDA<br/>AMINO_ACID_SIGMA<br/>AMINO_ACID_CHARGE]
        FF[new.force_field<br/>pairwise λ·σ table]
    end

    subgraph Build Path
        XG[XMLGenerator<br/>pro_log2xml / dna_log2xml_3SPN]
        XML[Simulation XML<br/>type / mass / charge / sigma]
    end

    subgraph Analysis Path
        HA[HydrophobicityAnalyzer<br/>imports λ dict]
        NA[NCPRAnalyzer<br/>local charge dict]
        AA[AromaticAnalyzer<br/>local aromatic set]
        SA[SequenceAnalyzer facade]
    end

    C -->|λ, σ, charge tables| XG
    FF -->|pair epsilon/sigma| XML
    XG --> XML
    C -->|HYDROPHOBICITY_LAMBDA| HA
    NA --> SA
    AA --> SA
    HA --> SA
```

Sources: [constants.py](pygamd_v_me_50_meal/constants.py#L8-L35), [hydrophobicity_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/hydrophobicity_analysis.py#L5-L12), [sequence_analyzer.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/sequence_analyzer.py#L10-L15), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L463-L524)

## Core Amino Acid Tables: λ, σ, and Charge

The three primary dictionaries in `constants.py` define the coarse-grained identity of each of the 20 canonical residues. `HYDROPHOBICITY_LAMBDA` holds λ values normalized to [0, 1] (Tyr highest at ≈0.995, Ala lowest at ≈0.0011), used by the HPS-family interaction models as the cohesion strength input. `AMINO_ACID_SIGMA` holds the per-residue excluded-volume diameter (Gly smallest at 0.45; Trp largest at 0.678). `AMINO_ACID_CHARGE` assigns integer charges — K/R at +1, D/E at −1, and the DNA phosphate bead `Ph` at −1.

| Residue | λ (hydrophobicity) | σ (size) | Charge | Aromatic flag |
|---------|--------------------|----------|--------|---------------|
| A | 0.00111626 | 0.504 | 0 | — |
| R | 0.724992 | 0.655999 | +1 | — |
| N | 0.438327 | 0.568 | 0 | — |
| D | 0.029182 | 0.558 | −1 | — |
| C | 0.610362 | 0.548 | 0 | — |
| Q | 0.326819 | 0.602 | 0 | — |
| E | 0.006100 | 0.592 | −1 | — |
| G | 0.701271 | 0.450 | 0 | — |
| H | 0.465195 | 0.608 | 0* | — |
| I | 0.607527 | 0.618 | 0 | — |
| L | 0.556302 | 0.618 | 0 | — |
| K | 0.058617 | 0.636 | +1 | — |
| M | 0.745899 | 0.618 | 0 | — |
| F | 0.921696 | 0.636 | 0 | ✓ |
| P | 0.372964 | 0.555999 | 0 | — |
| S | 0.464857 | 0.518 | 0 | — |
| T | 0.537978 | 0.562 | 0 | — |
| W | 0.984424 | 0.678 | 0 | ✓ |
| Y | 0.995011 | 0.646 | 0 | ✓ |
| V | 0.418501 | 0.586 | 0 | — |

*Histidine carries partial charge at simulation build time (see the HPS/Mpipi rules below), even though `AMINO_ACID_CHARGE` omits it. The aromatic flag is not stored in `constants.py`; it lives as the local set `{'F': 1, 'W': 1, 'Y': 1}` inside `AromaticAnalyzer`.

Sources: [constants.py](pygamd_v_me_50_meal/constants.py#L8-L76), [aromatic_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/aromatic_analysis.py#L28-L37), [hydrophobicity_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/hydrophobicity_analysis.py#L14-L38)

## Particle Type Naming Convention: Why Every Dict Has Four Blocks

Each base dictionary in `constants.py` repeats its 20 entries four times because a residue's particle type string encodes its **chain context**, not just its chemistry. The four blocks are documented inline in the file: bare single letters (`'A'`...`'V'`) for interior residues; `<X>D` two-letter keys for residues reassigned to a domain-specific type; `<X>1` for N-terminal residues; and `<X>2` for C-terminal residues. All four variants share identical λ and σ values, so the suffixes are purely type-identity markers for force-field lookup — they allow, e.g., different interaction rules for termini without changing the underlying parameter values.

| Suffix pattern | Example | Meaning | Producer |
|----------------|---------|---------|----------|
| *(none)* | `A` | Interior residue | Default PDB conversion |
| `D` | `AD` | Domain-reassigned particle | `pro_add_domain` appends `D` to existing types |
| `1` | `A1` | N-terminal residue | Reserved by convention |
| `2` | `A2` | C-terminal residue | Reserved by convention |

The `D` suffix is applied mechanically in `pro_add_domain`, which takes the existing `<type>` list of an XML and rewrites a residue range with `i + 'D'` — this is why every entry in `HYDROPHOBICITY_LAMBDA` and `AMINO_ACID_SIGMA` has a `D`-suffixed twin, and why a missing suffix in either dict will crash domain-tagged builds.

> [!TIP]
> When adding a non-canonical residue to the parameter tables, you must add **all four naming variants** (base, `D`, `1`, `2`) to both `HYDROPHOBICITY_LAMBDA` and `AMINO_ACID_SIGMA`, or domain-tagged systems will raise `KeyError` at XML generation time.

Sources: [constants.py](pygamd_v_me_50_meal/constants.py#L14-L28), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L445-L460)

## Charge Assignment at Build Time: HPS vs. Mpipi Rules

`AMINO_ACID_CHARGE` is the **integer nominal charge** reference used for analysis (and the phosphate bead `Ph`), but the actual charge written into simulation XMLs follows model-specific physics in `XMLGenerator.pro_log2xml`. The base electrostatic unit is derived as `q_unit = sqrt(k / ε_r)` with `k = 138.935` (Coulomb constant in reduced units) and `ε_r = 74.19` (water dielectric), yielding `q_unit ≈ 1.369`. Key vs. full charges distinguish the two supported protein models:

| Residue class | HPS model charge | Mpipi model charge |
|---------------|------------------|--------------------|
| K, R (basic) | `+q_unit` | `+0.75·q_unit` |
| D, E (acidic) | `−q_unit` | `−0.75·q_unit` |
| H (histidine) | `1/(1+10^(7.4−6))·q_unit` ≈ partial | `+0.375·q_unit` |
| All others | `0` | `0` |

Histidine under HPS uses a Henderson–Hasselbalch-style fraction at fixed pH 7.4 / pKa 6, producing the fractional charge; Mpipi replaces this with a flat 0.375 fraction (exactly half the 0.75 used for full charges). This mirrors how the three-sequence-analysis charge lookup (`{'K': 1, 'R': 1, 'D': -1, 'E': -1}`) treats histidine as neutral for NCPR purposes — the analysis convention is integer-charge physics, the simulation convention is model-dependent fractional physics.

For DNA under the 3SPN model, the same `q_unit` machinery is reused: every backbone bead `Ph` receives `−q_unit` while sugar (`Su`) and base beads receive zero, matching `AMINO_ACID_CHARGE['Ph'] = -1`. The DNA bead masses are hardcoded alongside: `Ph: 94.97`, `Su: 83.11`, `DA: 134.1`, `DT: 125.1`, `DC: 110.1`, `DG: 150.1`, with per-bead positions computed as mass-weighted centroids of the constituent PDB atoms using the element mass table (`C: 12.011, N: 14.007, O: 15.999, P: 30.974, H: 1.008, S: 32`).

> [!TIP]
> Protein residue masses are **not** taken from a residue-level table — they are computed per residue as the sum of `mass_dict_atom` element masses over that residue's heavy atoms in the source PDB (hydrogens and terminal oxygens `OC2/OXT` are stripped during parsing). Adding a residue mass table therefore requires the PDB to be physically correct, not just correctly named.

Sources: [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L532-L556), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L53-L58), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L480-L518), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L654-L669), [ncpr_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/ncpr_analysis.py#L30-L39)

## Non-Protein Bead Parameters: RNA, DNA, and Small Molecules

Beyond the 20 amino acids, `AMINO_ACID_SIGMA` and `HYDROPHOBICITY_LAMBDA` carry parameter blocks for nucleic-acid coarse-grained beads and small-molecule beads, keyed by the particle type strings emitted by the DNA/RNA converters:

| Bead key | λ | σ | Model family |
|----------|------|-------|--------------|
| `Ph` (phosphate) | 0.459459 | 0.611 | DNA 3SPN backbone (charge −1) |
| `Su` (sugar) | 0.756757 | 0.611 | DNA 3SPN backbone |
| `Ab` / `Gb` / `Cb` / `Tb` | 0.351351 / 0.540541 / 0.297297 / 0.594595 | 0.611 | DNA bases (3SPN / Mittal 2-bead) |
| `Arb` | 0.351351 | 0.611 | RNA bead (3SPN; `Crb/Grb/Urb` commented out) |
| `Ad` / `Cd` / `Gd` / `Ud` | — | 0.844 / 0.822 / 0.851 / 0.817 | RNA Mpipi bases |
| `CA` / `Nda` / `COH` / `COO` | — | 0.47 | "Enzo np" small-molecule beads |

Note the deliberate asymmetry: the λ dict contains commented-out entries for `Crb/Grb/Urb` (RNA hydrophobicity is not yet parameterized for those bases), while the σ dict fully covers the Mpipi RNA set (`Ad/Cd/Gd/Ud`) but the λ dict does not. The `Ph/Su` σ value (0.611) is shared with the DNA base beads, consistent with a uniform-diameter backbone treatment.

Sources: [constants.py](pygamd_v_me_50_meal/constants.py#L30-L68), [xml_generator.py](pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L579-L659)

## The Pairwise Interaction Table: `new.force_field`

While `constants.py` is per-residue, [`new.force_field`](new.force_field#L1-L993) is a flat, whitespace-delimited table of **per-pair** parameters — 993 rows covering ordered amino-acid-pair combinations. Each row follows the pattern `type_i type_j λ_ij σ_ij 1 2 r_cut-ish`, e.g., `M W 1.233991304 0.675572845 1 2 2.026718535`. Two structural conventions matter when reading it: rows are grouped by the first type in blocks (all `M *` rows, then `G *`, `K *`, `T *`, `R *`, `A *`, ...), and a second family of `X0`-suffixed types (`M0`, `G0`, `K0`, ...) appears as the interaction partner throughout — a terminal/modified-state variant that exists **only** in this file, not in `constants.py`. Pair σ values sit between the participating residues' per-residue σ values (e.g., M–W pair σ 0.6756 lies between σ(M)=0.618 and σ(W)=0.678), while λ values are model-derived rather than simple averages. This file is consumed at runtime by the PYGAMD runner, not at XML build time; its relationship to the per-residue λ table is documented on [Coarse-Grained Force Field Models](7-coarse-grained-force-field-models).

Sources: [new.force_field](new.force_field#L2-L21), [new.force_field](new.force_field#L22-L41)

## Analysis-Side Default Parameters

`constants.py` also centralizes the numeric defaults for the post-simulation analysis suite and the PDB→XML converter, so that CLI tools and agents share one source for threshold values:

| Constant dict | Key | Default | Unit | Consumer domain |
|---------------|-----|---------|------|-----------------|
| `SEQUENCE_ANALYSIS_DEFAULT` | `window_size` | 15 | residues | NCPR/aromaticity/hydrophobicity sliding windows |
| `CONTACT_MAP_DEFAULT` | `r_cut` | 4.0 | Å | Contact map cutoff |
| `NETWORK_CLUSTER_DEFAULT` | `distance_threshold` | 10.0 | Å | Network clustering |
| `PDB2XML_DEFAULT` | `box_size` | 100.0 | nm | Initial simulation box |

These defaults align with the analyzer constructors: `SequenceAnalyzer(window=15)` and each of its three sub-analyzers default to `window=15`, matching `SEQUENCE_ANALYSIS_DEFAULT`. The unknown-residue fallback in `HydrophobicityAnalyzer` is also parameter-adjacent: residues absent from the λ dict receive the **mean of all λ values** rather than zero or an error — a deliberate leniency that matters when analyzing modified residues.

| Lookup source | NCPR charges | Aromaticity set | Hydrophobicity λ |
|---------------|--------------|-----------------|------------------|
| Defined in | Local dict in `NCPRAnalyzer` | Local dict in `AromaticAnalyzer` | Import from `constants.py` |
| Unknown-residue behavior | `charges.get(a, 0)` → 0 | `aromatic.get(a, 0)` → 0 | Mean of all dict values |

Sources: [constants.py](pygamd_v_me_50_meal/constants.py#L78-L96), [ncpr_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/ncpr_analysis.py#L30-L56), [aromatic_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/aromatic_analysis.py#L28-L54), [hydrophobicity_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/hydrophobicity_analysis.py#L24-L38), [sequence_analyzer.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/sequence_analyzer.py#L10-L15)

## Extending the Tables: A Verification Checklist

When contributing a new bead type or model variant, verify consistency across four touchpoints in order: (1) the per-residue dicts in `constants.py` (all four naming variants, λ + σ), (2) the type-string producers — `pro_res_map` in `XMLGenerator` maps three-letter PDB codes to single-letter types (e.g., `'ALA': ['A', 5]`, plus non-standard `'HIE': ['H', 10]` for all-atom force-field residues), (3) the pairwise table `new.force_field` if the bead participates in pair interactions, and (4) the relevant analyzer lookup if the bead should appear in sequence metrics. Because the NCPR/aromaticity sets are local to their analyzers, only (1)–(3) are shared-state risks; because `HydrophobicityAnalyzer` imports λ globally, changes there propagate silently to all hydrophobicity plots. The end-to-end effect of these parameters on generated simulation input is covered in [PDB-to-XML System Builder](6-pdb-to-xml-system-builder), their role in interaction models in [Coarse-Grained Force Field Models](7-coarse-grained-force-field-models), and their application to sequence metrics in [Sequence Analysis: NCPR, Aromaticity, Hydrophobicity](14-sequence-analysis-ncpr-aromaticity-hydrophobicity).
