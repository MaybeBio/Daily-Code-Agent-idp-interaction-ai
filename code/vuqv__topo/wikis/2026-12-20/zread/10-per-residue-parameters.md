

This page documents the residue-level parameter registry that parameterizes the TOPO α-carbon coarse-grained model: the per-residue-type triple **mass / Rmin₂ / charge**, the **sequence-dependent dihedral table**, and the **Batasan–Thirumalai-style (BT) contact-energy matrix**. These are the numbers that survive when an all-atom protein is collapsed to one bead per residue — everything else in the force field (native contact energies, domain scaling, nscale ladders) is *structure-derived* and covered in [Contact Matrix Construction](9-contact-matrix-construction). Here we focus on the *transferable*, residue-type-keyed data.

Sources: [__init__.py](topo/parameters/__init__.py#L1-L11), [model_parameters.py](topo/parameters/model_parameters.py#L1-L31)

## Registry Architecture: One Dict, Two Data Files

The registry lives entirely in `topo/parameters/` and exposes exactly three names: `parameters` (the master dict, keyed by model name — only `"topo"` exists), `protein_list` (the 20 standard amino acids), and `nucleic_list` (`A`, `C`, `G`, `U`). Two data files back it: `dihedral_params.csv` is parsed at import time by `load_dihedral_params()` and embedded into the dict under the key `dihedral_params`, while `bt_potential.csv` is read lazily by the nonbonded builder rather than at import. This means importing `topo.parameters` has one file-I/O side effect (the dihedral CSV), which is why the CSV supports `#` comment lines for its provenance header.

```mermaid
flowchart TB
    subgraph DATA["topo/parameters/data/"]
        C1["dihedral_params.csv<br/>1600 rows = 20 x 20 pairs x 4 periodicities"]
        C2["bt_potential.csv<br/>20 x 20 matrix, kcal/mol"]
    end
    subgraph REG["topo.parameters"]
        D["dihedral.py :: load_dihedral_params<br/>key res1,res2,period -> period,delta,k_D*0.756"]
        M["model_parameters.py :: parameters topopo<br/>mass / Rmin_2 / charge per residue type<br/>bond lengths, force constant, exclusion rule"]
    end
    subgraph USE["consumers"]
        S1["topo.core.system<br/>addPeriodicTorsionForce"]
        S2["topo.core.models<br/>buildCoarseGrainModel"]
        S3["topo.utils.nonbonded<br/>SS well depths, IDR radii, K-B rmin"]
        S4["topo.csp.ribosome<br/>load_ribosome scenery radii"]
    end
    C1 --> D --> M
    C2 --> S3
    M --> S2 --> S1
    M --> S3
    M --> S4
```

| Registry component | Source | Keyed by | Units | Primary consumer |
|---|---|---|---|---|
| Per-residue mass / Rmin₂ / charge | `model_parameters.py` dict | residue name (3-letter / bead code) | g·mol⁻¹, nm, e | particle setup, Yukawa charges, ribosome scenery |
| Dihedral table | `data/dihedral_params.csv` | `(res1, res2, period)` tuple | rad, kJ·mol⁻¹ (after ×0.756) | `system.addPeriodicTorsionForce` |
| BT contact matrix | `data/bt_potential.csv` | residue pair (i, j) | kcal·mol⁻¹ raw | `utils.nonbonded` SS well depths |
| Global bonded constants | same dict, model level | scalar keys | nm, kJ·mol⁻¹·nm⁻² | bond forces / constraints |

Sources: [__init__.py](topo/parameters/__init__.py#L1-L11), [dihedral.py](topo/parameters/dihedral.py#L1-L30), [model_parameters.py](topo/parameters/model_parameters.py#L36-L41)

## The Per-Residue Property Triple: mass, Rmin₂, charge

Each amino-acid key in `parameters["topo"]` holds exactly three fields. **Mass** is the residue molecular weight and becomes the OpenMM particle mass. **Charge** is an integer-valued formal charge at pH 7: only ARG/LYS (+1) and ASP/GLU (−1) are charged; HIS is deliberately kept neutral (no protonation tautomer handling in the CG model). **Rmin₂** is the collision radius in nm — half the pair distance at minimum non-bonded energy — with pairs combined by the additive sum rule *R*ᵢⱼ = Rmin₂ᵢ + Rmin₂ⱼ (O'Brien's convention). The field was formerly named `radii`; the rename clarified that it was always an Rmin/2, never a diameter or an LJ σ.

| Residue | mass (g/mol) | Rmin₂ (nm) | charge (e) | | Residue | mass (g/mol) | Rmin₂ (nm) | charge (e) |
|---|---|---|---|---|---|---|---|---|
| ALA | 71.08 | 0.2862278 | 0 | | LEU | 113.16 | 0.3423509 | 0 |
| ARG | 156.19 | 0.3704125 | +1 | | LYS | 128.17 | 0.3535755 | +1 |
| ASN | 114.10 | 0.3199017 | 0 | | MET | 131.19 | 0.3423509 | 0 |
| ASP | 115.09 | 0.3142894 | −1 | | PHE | 147.18 | 0.3535755 | 0 |
| CYS | 103.14 | 0.3030648 | 0 | | PRO | 97.12 | 0.3086771 | 0 |
| GLU | 129.12 | 0.3367386 | −1 | | SER | 87.08 | 0.2918401 | 0 |
| GLN | 128.13 | 0.3423509 | 0 | | THR | 101.10 | 0.3142894 | 0 |
| GLY | 57.05 | 0.252554 | 0 | | TRP | 186.21 | 0.3816371 | 0 |
| HIS | 137.14 | 0.3423509 | 0 | | TYR | 163.18 | 0.3591879 | 0 |
| ILE | 113.16 | 0.3423509 | 0 | | VAL | 99.13 | 0.3311263 | 0 |

> [!TIP]
> The same `Rmin₂` column has a **dual life**, and confusing the two is the classic integration bug. For **rigid scenery** (ribosomal RNA P/R/BR beads and ribosomal-protein beads, read by `topo.csp.ribosome.load_ribosome`) and for **IDR residues** (via the `IDR_RMIN_2_NM` dict), this fixed per-type value *is* the excluded-volume radius. A **mobile protein chain** ignores it entirely: its per-residue Rmin/2 is structure-derived (Karanicolas-Brooks, computed in `build_nonbonded_interaction`). So residue ALA carries two different radii depending on whether its bead is scenery or a simulation particle — mirroring O'Brien's atom-type split (nascent `Aᵢ` vs ribosomal `S<aa>`).

Sources: [model_parameters.py](topo/parameters/model_parameters.py#L1-L31), [model_parameters.py](topo/parameters/model_parameters.py#L48-L147), [nonbonded.py](topo/utils/nonbonded.py#L69-L74)

## Fixed Radii for Rigid Scenery: RNA Beads P, R, BR

Beyond the amino acids, the dict defines three RNA bead types used only by the ribosome scenery in co-translational runs. Pyrimidine nucleotides (C, U) are modeled with 3 sites and purines (A, G) with 4: one bead at the phosphate (q = −1e), one at the ribose-ring centroid, and one per conjugated base ring — all base beads share the single `BR` type. These values come from O'Brien's ribosome parameter file (P 6.44766 Å, R 5.231399 Å, BR 5.342436 Å; previously collapsed into a single 0.710 nm placeholder). Because the nascent Cα chain contains no P/R/ beads, defining them here does not perturb protein simulations; they enter the nonbonded excluded-volume sum rule in `append_ribosome`.

| Bead | mass (g/mol) | Rmin₂ (nm) | charge (e) | Chemical site |
|---|---|---|---|---|
| P | 95.00 | 0.644766 | −1 | phosphate |
| R | 92.00 | 0.523140 | 0 | ribose-ring centroid |
| BR | 64.00 | 0.534244 | 0 | base-ring centroid (PU1/PU2/PY unified) |

Sources: [model_parameters.py](topo/parameters/model_parameters.py#L148-L178)

## Global Bonded Constants (Model-Level Keys)

Alongside residue keys, the model level fixes four scalars that the system builder consumes directly. `bond_length_protein` (0.381 nm) and `bond_length_nucleic` (0.5 nm) are selected per bond in `system.getBonds`: a bond counts as "protein" only if **both** flanking residues are in `protein_list`, so protein–nucleic junctions correctly take the nucleic length. `bond_force_constant` is 41840 kJ·mol⁻¹·nm⁻² — 50 kcal·mol⁻¹·Å⁻² with a ×2 conversion from CHARMM's *K*ᵦ(r−r₀)² to OpenMM's ½k(r−r₀)² (a historical 20920 value was 2× too soft; the factor is moot under rigid `AllBonds` constraints but correct for flexible-bond runs). `bonded_exclusions_index = 2` excludes 1-2 and 1-3 neighbors from the nonbonded force, preserving native contacts from sequence separation |i−j| ≥ 3.

| Key | Value | Meaning |
|---|---|---|
| `bond_length_protein` | 0.381 nm | Cα–Cα equilibrium bond length |
| `bond_length_nucleic` | 0.5 nm | RNA virtual-bond length |
| `bond_force_constant` | 41840 kJ/mol/nm² | ½k(r−r₀)² form, ×2-corrected |
| `bonded_exclusions_index` | 2 | exclude 1-2 & 1-3 pairs from nonbonded |

Sources: [model_parameters.py](topo/parameters/model_parameters.py#L41-L47), [system.py](topo/core/system.py#L316-L330), [system.py](topo/core/system.py#L28-L45)

## Sequence-Dependent Dihedrals: `dihedral_params.csv`

The torsion term is the one place where residue *identity* shapes bonded geometry. Each Cα backbone dihedral is a periodic torsion summed over four periodicities,

*U*(φ) = Σₙ₌₁⁴ k_{D,n} [1 + cos(nφ − δₙ)],

with force constants k_{D,n} and phases δₙ determined by the **two central residues** of the four-atom torsion. The CSV stores one row per (residue-pair, periodicity): 20 × 20 × 4 = 1600 rows under a commented unit header. `load_dihedral_params()` filters lines whose first non-blank character is `#`, reads with `csv.DictReader`, and returns a dict keyed by the tuple `(res1, res2, period)` → `[period, delta, k_D]`, applying a **0.756 calibration factor** to every k_D at load time. `system.addPeriodicTorsionForce()` then iterates all torsions, reads `res1 = torsion[1].residue.name`, `res2 = torsion[2].residue.name`, and registers four `PeriodicTorsionForce` entries per dihedral.

```mermaid
flowchart LR
    A["dihedral_params.csv<br/>res1,res2,period,delta,k_D"] --> B["skip # comment header"]
    B --> C["DictReader rows"]
    C --> D["k_D *= 0.756<br/>calibration"]
    D --> E["parameters topopo dihedral_params<br/>dict keyed by res1,res2,period"]
    E --> F["addPeriodicTorsionForce<br/>res1 = torsion 2 .residue<br/>res2 = torsion 3 .residue"]
    F --> G["4 x addTorsion per dihedral<br/>period j, phase delta_j, k k_D_j"]
```

| CSV column | Type | Units | Role in U(φ) |
|---|---|---|---|
| `res1`, `res2` | 3-letter codes | — | flanking residue types of the Cα dihedral |
| `period` | int 1–4 | dimensionless | multiplicity *n* in cos(nφ − δₙ) |
| `delta` | float | radians | phase offset δₙ |
| `k_D` | float | kJ/mol (pre-scale) | amplitude, stored as k_D × 0.756 |

> [!TIP]
> The 0.756 factor is applied **in the loader, not baked into the CSV** — the CSV stores raw fitted constants (e.g. ALA-ALA period-2 k_D = 5.756 kJ/mol, effective 4.35). If you re-fit dihedrals, either multiply your targets by 1/0.756 or remove the scaling in `load_dihedral_params()`; doubling a CSV value silently becomes a 1.512× effective change. Note also that `delta` is in **radians** throughout, matching OpenMM's `addTorsion` API.

Sources: [dihedral.py](topo/parameters/dihedral.py#L1-L30), [dihedral_params.csv](topo/parameters/data/dihedral_params.csv#L1-L7), [system.py](topo/core/system.py#L577-L610), [system.py](topo/core/system.py#L401-L407)

## The BT Contact-Energy Matrix: `bt_potential.csv`

A 20 × 20 matrix of pairwise sidechain–sidechain contact energies in kcal·mol⁻¹, stored explicitly (both triangles present; sampled entries such as CYS–PHE = −0.53 and ARG–GLU = −0.75 are symmetric). Unlike everything else on this page it is **not** loaded at import — the nonbonded builder reads it when constructing SS contact wells. Two documented consumption rules matter. First, a reference shift is subtracted from the raw value *before* unit conversion: ε = 4.184 × |raw − 0.6| kJ/mol, so a raw −1.34 (CYS–CYS, the deepest well) becomes ε ≈ 8.1 kJ/mol, while raw values near +0.6 collapse toward zero-well depth. Second, the THR row and column are identically 0.0, giving every threonine pair a uniform ε = 0.6 kcal·mol⁻¹ well — a visible artifact of the published matrix that you should be aware of when interpreting THR contact strengths. These depths then feed structure-based contacts (subject to `nscale` domain scaling — see [nscale Ladder Optimizer](17-nscale-ladder-optimizer)) and, for disordered residues, the Ashbaugh-Hatch well depth as εᵢⱼ = idr_scale × ε_BT (see [Intrinsically Disordered Regions](15-intrinsically-disordered-regions)).

Sources: [bt_potential.csv](topo/parameters/data/bt_potential.csv#L1-L22), [nonbonded.py](topo/utils/nonbonded.py#L1-L21), [nonbonded.py](topo/utils/nonbonded.py#L64-L67)

## Consumption Map: Registry → OpenMM Forces

`models.buildCoarseGrainModel` is the single orchestration point where registry values become force-field content. Mass and charge come straight from the per-AA table via `setCAMassPerResidueType()` / `setCAChargePerResidueType()`; charges subsequently drive the Debye-Hückel/Yukawa term *U* = *f*·qᵢqⱼ/(ε_r r)·e^(−r/l_D) (ε_r = 78.5, l_D = 1.0 nm ≈ 100 mM salt). The excluded-volume radius assigned to particles, however, is **overridden after the contact build**: `setParticlesRadii(list(rmin_2))` installs the structure-derived Karanicolas-Brooks radii returned by `build_nonbonded_interaction`, keeping the `dumpForceFieldData` diagnostics consistent with the radii the contact forces actually use. The dihedral dict is consulted last, once per torsion.

```mermaid
flowchart LR
    subgraph BUILD["models.buildCoarseGrainModel"]
        B1["setCAMassPerResidueType<br/>table mass"]
        B2["setCAChargePerResidueType<br/>table charge"]
        B3["getTorsions + addPeriodicTorsionForce<br/>CSV key res1,res2,period"]
        B4["setParticlesRadii<br/>K-B structure-derived rmin_2"]
    end
    subgraph FORCES["OpenMM artifacts"]
        F1["mm.System particle masses"]
        F2["yukawaForce<br/>Debye-Huckel q_i q_j"]
        F3["periodicTorsionForce<br/>4 terms per C-alpha dihedral"]
        F4["particle_rmin_2<br/>dumpForceFieldData only"]
    end
    B1 --> F1
    B2 --> F2
    B3 --> F3
    B4 --> F4
```

| Registry value | Assigned via | Lands in | Caveat |
|---|---|---|---|
| `mass` | `setCAMassPerResidueType` | OpenMM particle masses | per-AA, uniform within type |
| `charge` | `setCAChargePerResidueType` | Yukawa DH force qᵢ | only ±1 / 0 |
| `Rmin_2` (table) | `load_ribosome` / `IDR_RMIN_2_NM` | scenery & IDR excluded volume | *not* used for mobile chains |
| `rmin_2` (K-B, structure-derived) | `setParticlesRadii(list(rmin_2))` | `particle_rmin_2` dump | per-residue, from contact build |
| `dihedral_params` | `addPeriodicTorsionForce` | 4 torsion terms / dihedral | keyed on central residue pair |

Sources: [models.py](topo/core/models.py#L104-L126), [models.py](topo/core/models.py#L151-L179), [system.py](topo/core/system.py#L452-L490), [system.py](topo/core/system.py#L613-L640)

## Extending the Registry

Adding a noncanonical residue or nucleotide touches three coordinated places: (1) the residue must be appended to `protein_list` (or `nucleic_list`) because chain-membership tests — protein-vs-nucleic bond lengths, IDR radii comprehension — iterate these lists; (2) a `mass/Rmin_2/charge` entry must be added to `parameters["topo"]`; and (3) the dihedral CSV needs **four new rows for every pairing partner** (the lookup `dihedral_params[(res1, res2, j)]` does a bare dict indexing, so a missing pair is a hard `KeyError` at build time, not a silent default). Because pair rows are direction-keyed, both (X, old) and (old, X) orderings must exist. For replacing the entire force field rather than extending this registry, see [Custom Force Fields](29-custom-force-fields).

Sources: [model_parameters.py](topo/parameters/model_parameters.py#L36-L41), [dihedral.py](topo/parameters/dihedral.py#L10-L30), [system.py](topo/core/system.py#L596-L607)

## Where to Go Next

The natural continuation within the Force Field & Model track is [Gō-like Energy Function](8-go-like-energy-function) for how native-contact energies are assembled on top of these bead properties, and [Contact Matrix Construction](9-contact-matrix-construction) for the structure-derived quantities (K-B radii, rmin/energy matrices) that *override* parts of this registry at build time. To see the fixed radii in their scenery role, continue to [Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models); to see the BT matrix retuned for disorder, see [SAXS Calibration of IDR Energetics](16-saxs-calibration-of-idr-energetics).
