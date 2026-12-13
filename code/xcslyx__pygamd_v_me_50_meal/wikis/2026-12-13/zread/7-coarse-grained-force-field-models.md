

This page explains how `pygamd_v_me_50_meal` parameterizes, stores, and applies coarse-grained (CG) force fields for protein, DNA, and RNA simulations. It sits between the system-building stage and the runtime stage of the pipeline: the [PDB-to-XML System Builder](6-pdb-to-xml-system-builder) produces typed particles, this layer defines **what those particle types mean physically** (sizes, hydrophobicity, charges, pairwise interactions), and the [PYGAMD Simulation Runner](9-pygamd-simulation-runner) executes the resulting simulation. Three artifacts form the force field layer: the per-residue parameter tables in `constants.py`, the pairwise matrix file `new.force_field`, and the runtime-generated `ahdh.force_field`.

Sources: [constants.py](/pygamd_v_me_50_meal/constants.py#L1-L97), [new.force_field](/pygamd_v_me_50_meal/new.force_field#L1-L41), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L101-L132)

## Force Field Landscape and Model Selection

The `XMLGenerator` classifies each molecule in an input PDB by matching residue names against protein (`pro_res_map`), DNA (`DA/DT/DC/DG/DU`), and RNA (`A/C/G/U`) vocabularies, then prompts for a specific CG model per class. Protein systems offer **HPS** (described in the prompt as the HPS-Urry / CALVADOS family — one bead per residue with per-residue hydrophobicity λ) or **Mpipi** (one bead per residue with scaled charges); DNA offers **3SPN** or **2BeadMittal**; RNA offers **3SPN** (with CAVADOS-RNA listed as not provided). All models share the same downstream convention: a `galamost_xml` system file with `type`, `charge`, `bond`, `mass`, and `body` blocks that the PYGAMD kernels consume.

| Molecule class | Model option | Coarse-graining | Status in code |
|---|---|---|---|
| Protein | HPS | 1 bead per residue, mass-weighted centroid | Available |
| Protein | Mpipi | 1 bead per residue, 0.75× charge scaling | Available |
| DNA | 3SPN | 3 beads per nucleotide (Ph/Su/base) | Available |
| DNA | 2BeadMittal | 2 beads per nucleotide | Available |
| RNA | 3SPN | 3 beads per nucleotide | Available |
| RNA | CAVADOS-RNA | — | Listed, not implemented |

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L181-L207), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L53-L57)

The following concept diagram shows how the parameter tables, generator, force field files, and compiled kernels relate. Note the two distinct non-bonded pathways — `WFDHForce` (matrix-driven, used by `Protein_RNA_run.py`) and `AHDHForce` (per-residue-driven, used by `SingleProteinSimulation`) — which are the two operational force field variants in this repository:

```mermaid
flowchart TB
    subgraph PARAM["Parameter Tables — constants.py"]
        SIGMA["AMINO_ACID_SIGMA σᵢ"]
        LAMBDA["HYDROPHOBICITY_LAMBDA λᵢ"]
        CHARGE["AMINO_ACID_CHARGE qᵢ"]
    end
    subgraph GEN["System Builder — simulate_creation/"]
        XMLGEN["XMLGenerator.pro_log2xml<br/>types · charges · B-B bonds"]
        DOMAIN["pro_add_domain<br/>'D'-suffix domain tagging"]
    end
    subgraph FF["Force Field Data Files"]
        WF["new.force_field<br/>pairwise εᵢⱼ, σᵢⱼ, r_min"]
        AH["ahdh.force_field<br/>per-residue σᵢ λᵢ"]
    end
    subgraph KERNEL["Compiled PYGAMD kernels — poetry/"]
        WFDH["WFDHForce"]
        AHDH["AHDHForce"]
        BOND["BondForceHarmonic"]
    end
    SIGMA --> XMLGEN
    CHARGE --> XMLGEN
    DOMAIN --> XMLGEN
    XMLGEN -->|"galamost_xml"| WFDH & AHDH & BOND
    WF --> WFDH
    AH --> AHDH
    LAMBDA -.->|"per-residue values<br/>mirrored into generator"| AH
```

Sources: [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L40-L42), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L49-L51), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L463-L530)

## Per-Residue Parameter Tables

`constants.py` centralizes three per-residue tables that define the identity of every CG bead: `AMINO_ACID_SIGMA` (bead diameter, e.g. G=0.45, W=0.678), `HYDROPHOBICITY_LAMBDA` (short-range attraction strength, e.g. A≈0.001, W≈0.984, Y≈0.995), and `AMINO_ACID_CHARGE` (K/R=+1, D/E=−1, Ph=−1). Critically, the tables use **suffix conventions to encode chemical context as distinct particle types**: bare letters for standard residues, a `D` suffix for domain-tagged variants (`AD`, `RD`, …), `1`/`2` suffixes for N-terminal and C-terminal residues, and dedicated nucleic-acid types (`Ph`, `Su`, `Ab/Gb/Cb/Tb` for DNA, `Arb`/`Ad/Cd/Gd/Ud` for RNA in 3SPN/Mpipi flavors). The tables also extend to non-biological coarse particles (e.g., the "Enzo np" types `CA`, `Nda`, `COH`, `COO` at σ=0.47), signaling that the parameter layer is designed as a general multi-component platform rather than a protein-only model. The full values are cataloged in [Amino Acid Constants and Parameter Reference](18-amino-acid-constants-and-parameter-reference).

| Type pattern | Example keys | Declared in | Interpretation |
|---|---|---|---|
| Single letter | `A`, `R`, `W` | σ/λ/charge tables | Standard residue bead |
| `+D` suffix | `AD`, `KD` | σ/λ tables | Domain-tagged residue (via `pro_add_domain`) |
| `+1` / `+2` suffix | `A1`, `A2` | σ/λ tables | N-terminal / C-terminal residue |
| `+0` suffix | `M0`, `G0`, `K0` | `new.force_field` only | Secondary pair-matrix variants |
| `Ph`, `Su` | `Ph`, `Su` | σ/λ/charge tables | DNA phosphate (q=−1) and sugar beads |
| `×b` | `Ab`, `Gb`, `Cb`, `Tb` | σ/λ tables | DNA base beads (3SPN/2-bead Mittal) |
| `×d` (lowercase) | `Ad`, `Cd`, `Gd`, `Ud` | σ table only | RNA Mpipi beads |

Sources: [constants.py](/pygamd_v_me_50_meal/constants.py#L8-L35), [constants.py](/pygamd_v_me_50_meal/constants.py#L38-L68), [constants.py](/pygamd_v_me_50_meal/constants.py#L71-L76)

## Pairwise Interaction Matrix: `new.force_field`

The `new.force_field` data file (993 lines) is the most granular force field artifact: it enumerates **explicit residue-pair interaction rows** under a `<wf_params>` header, covering all 20 amino acids against each other plus `0`-suffixed secondary variants (e.g., `M0`, `G0`, `K0`), yielding two full 20×20 blocks. Each row carries seven whitespace-separated fields — the two type names, a pair-specific interaction strength εᵢⱼ, a pair size parameter σᵢⱼ, two mode flags (`1 2`), and a characteristic distance that is consistently **three times** the pair size parameter (e.g., `M M 0.165535776 0.646795087 1 2 1.940385261`, where 1.9404/0.6468 = 3.00; the same 3.00× ratio holds for `G G` and `K K` rows). Crucially, the pair size parameters are *not* simple averages of the `AMINO_ACID_SIGMA` values (σ(M)=0.618 vs. pair value 0.6468), so the matrix encodes pair-specific corrections beyond combination rules — this is exactly the kind of information a per-residue-only table cannot express.

Sources: [new.force_field](/pygamd_v_me_50_meal/new.force_field#L1-L41), [constants.py](/pygamd_v_me_50_meal/constants.py#L38-L42)

At runtime, `Protein_RNA_run.py` binds this file to the compiled `force_field_gala.WFDHForce` kernel, which reads both the particle types from the system XML and the pair rows from `new.force_field`. The invocation is accompanied by explicit unit-system conversions that reveal the model's thermodynamic calibration: the short-range energy scale is 0.26 kcal/mol converted through `0.26 * 4184.0` J/mol and a 1000× reduced-unit divisor, and the Debye screening parameter is salt-dependent via `kappaD = 13.603 * sqrt((50.0/concent) * (Temperature/300.0))`, where the code documents 13.603 as the value corresponding to 50 mM NaCl.

| Runtime non-bonded quantity | Value | Defined in |
|---|---|---|
| Cutoff `rcut` | 4.0 | Both runners |
| `ShortRangeEpsilon` | 0.8368 | Both runners |
| `debye_length` | 0.794 | Both runners |
| `kappaD` (screening) | 13.603·√((50/c)·(T/300)) | `Protein_RNA_run.py` |
| Short-range ε (physical) | 0.26 kcal/mol → reduced | `Protein_RNA_run.py` |

Sources: [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L20-L42)

## Per-Residue Pathway: `ahdh.force_field` and `AHDHForce`

The second pathway is generated, not shipped. `SingleProteinSimulation.gen_force_field_file` writes an `ahdh.force_field` file into the simulation directory with an `<ah_params>` header and one row per residue type in `σᵢ λᵢ` order (e.g., `A` → σ=0.504, λ=0.001116; `R` → σ=0.655999, λ=0.72499). The runtime then instantiates `force_field_gala.AHDHForce(all_info, neighbor_list, r_cut, ShortRangeEpsilon, debye_length, "ahdh.force_field")` — a kernel that derives pairwise attractions from per-residue λ values and electrostatics from a Debye-Hückel term, with the neighbor list excluding all bonded/angle/dihedral pairs from non-bonded computation. The `ahdh_params` dictionary in the generator contains additional entries beyond amino acids (the `D`-suffixed domain types, `Ph`, `Su`, DNA base beads), but the writer truncates to the **first 20 entries** via `list(ahdh_params.items())[:20]`, so only plain amino acids reach the file.

> [!TIP]
> The `[:20]` slice in `gen_force_field_file` silently drops every non-standard bead type from the AHDH table. If you extend `SingleProteinSimulation` toward protein–nucleic-acid or domain-tagged systems running on `AHDHForce`, the missing `ahdh.force_field` rows must be added manually — the kernel will not inherit them from `constants.py`.

| Aspect | `new.force_field` (WFDH path) | `ahdh.force_field` (AHDH path) |
|---|---|---|
| Consumer kernel | `WFDHForce` (`Protein_RNA_run.py`) | `AHDHForce` (`SingleProteinSimulation`) |
| Granularity | Explicit residue-pair rows | Per-residue rows |
| Encoded parameters | εᵢⱼ, σᵢⱼ, flags, r_min = 3σᵢⱼ | σᵢ, λᵢ |
| Header tag | `<wf_params>` | `<ah_params>` |
| Origin | Shipped static data file | Generated at `__init__` time |
| Type coverage | 20 AAs + `0`-suffixed variants | First 20 plain AAs only |

Sources: [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L36-L55), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L101-L132)

## Combination Rules for Multi-Chain Systems

`Functions.py` generalizes the per-residue tables into pairwise matrices with explicit **combination rules**, mirroring the algebra that per-residue force fields rely on: `cal_sigma_mat` computes the arithmetic mean `(σᵢ+σⱼ)/2` for bead sizes across two sequences, `cal_lambda_mat` applies the same mean rule to hydrophobicity values, and `cal_charge_dict` computes the **product** `qᵢ·qⱼ` — the correct combination for electrostatic attraction/repulsion sign. These helpers accept either raw sequences (`str`) or lists of type labels, enabling parameter generation for heterotypic contacts (protein–protein, protein–DNA, protein–nanoparticle) directly from the `constants.py` tables rather than requiring a hand-built matrix like `new.force_field`.

Sources: [Functions.py](/pygamd_v_me_50_meal/Functions.py#L64-L77), [Functions.py](/pygamd_v_me_50_meal/Functions.py#L79-L100), [Functions.py](/pygamd_v_me_50_meal/Functions.py#L94-L100)

## Charge Assignment and Particle Typing in the Builder

`pro_log2xml` performs the force field's structural collapse of all-atom PDB data: for each residue it computes the mass-weighted centroid (converting Å to nm with a `/10` divisor), sums atomic masses into the bead mass, and maps the residue name to a one-letter particle type via `pro_res_map`. Backbone connectivity is emitted as sequential `B-B` bonds between residues `i` and `i+1`. Charges are written in reduced units defined by `q_unit = sqrt(138.935/74.19)` (Coulomb's constant over dielectric constant εr=74.19, the 310 K water value), with model-specific scaling: in **HPS**, K/R receive +q_unit and D/E receive −q_unit, while His gets a pH-dependent partial charge from Henderson–Hasselbalch protonation at pH 7.4 with pKa 6, i.e. `1/(1+10^(7.4−6))·q_unit`; in **Mpipi**, ionizable charges are uniformly scaled to 0.75·q_unit and His to 0.375·q_unit — the classic charge-renormalization strategy of the Mpipi model family.

| Charge site | HPS value | Mpipi value |
|---|---|---|
| K, R | +1.000 · q_unit | +0.750 · q_unit |
| D, E | −1.000 · q_unit | −0.750 · q_unit |
| H (pH 7.4, pKa 6) | +0.0383 · q_unit | +0.375 · q_unit |

For domain-level differentiation, `pro_add_domain` rewrites the `<type>` block of an already-generated XML, appending a `D` suffix to every bead inside a residue range — which is why `constants.py` pre-declares `D`-suffixed σ and λ entries for all 20 residues. This makes domain tagging a *force field* operation as much as a structural one: a tagged domain interacts through its own non-bonded identity while retaining identical bonded topology, and it integrates with rigid-body integration as covered in [Elastic Network and Rigid Bodies](8-elastic-network-and-rigid-bodies).

Sources: [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L463-L530), [xml_generator.py](/pygamd_v_me_50_meal/simulation_runner/../simulate_creation/xml_generator.py#L532-L556), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L445-L461)

## Bonded Topology Parameters

Bonded interactions are deliberately minimal: every backbone bond uses a single harmonic form with `k = 8033.28` and equilibrium length `r0 = 0.38` (bond units of the reduced system), applied identically in both runners — `Protein_RNA_run.py` iterates over all bond types present in the system XML and sets the same parameters for each, which keeps the model compatible with heterogeneous systems (protein chains, DNA strands, linkers) sharing one `BondForceHarmonic` instance. The only other bonded element is the optional elastic network, where `add_enm_bond` emits type-specific bonds `C{i+1}-C{j+1}` for atom pairs within a 0.4–0.9 distance window, each with `k = 500` and its own equilibrium distance written into a companion setup script; this mechanism is documented in full in [Elastic Network and Rigid Bodies](8-elastic-network-and-rigid-bodies).

| Bonded interaction | Kernel | Parameters | Emitted by |
|---|---|---|---|
| Backbone bond (`B-B`) | `BondForceHarmonic` | k=8033.28, r0=0.38 | `pro_log2xml` |
| Elastic network contact (`C*i*-C*j*`) | `BondForceHarmonic` | k=500, r=contact distance | `add_enm_bond` |

Sources: [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L44-L50), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L53-L55), [xml_generator.py](/pygamd_v_me_50_meal/simulate_creation/xml_generator.py#L420-L443)

## Reduced Units and Simulation Orchestration

The force field operates in a reduced unit system consistent across both entry points: lengths in nm (PDB coordinates divided by 10), energies with a 1000× divisor converting kJ/mol-scale values (temperature enters as `T·R/1000`), and dimensionless charges in `q_unit`. The two runners then differ in integration strategy. `SingleProteinSimulation` runs a fixed protocol — `LangevinNVT` at 310 K (or `LangevinNVTRigid` for a `body` group when rigid domains exist), a neighbor list with buffer `r_cut/10`, momentum zeroing every 2000 steps, and a trajectory dump every 500 steps for 5×10⁵ total steps. `Protein_RNA_run.py` implements a **time-step ramp** (`dt` = 0.0001 → 0.001 → 0.02 across successive `app.run` stages), a production pattern that relaxes force-field strains (large harmonic constants like k=8033.28 demand small early steps) before production sampling. The module interaction diagram below summarizes both paths from builder artifact to kernel execution:

```mermaid
flowchart LR
    subgraph BUILDER["Build-time"]
        XG["XMLGenerator<br/>(pro_log2xml / dna_log2xml_3SPN)"] --> X["system.xml<br/>type·charge·bond·mass·body"]
        SPS["SingleProteinSimulation<br/>gen_force_field_file()"] --> AHF["ahdh.force_field"]
    end
    subgraph READ["gala binding"]
        XR["gala.XMLReader"] --> AI["gala.AllInfo"]
        AI --> NL["gala.NeighborList<br/>rcut=4.0, exclusions from bonds/angles/dihedrals"]
    end
    subgraph FORCE["force_field_gala kernels"]
        WFDHK["WFDHForce + new.force_field"]
        AHDHK["AHDHForce + ahdh.force_field"]
        BFH["BondForceHarmonic<br/>k=8033.28, r0=0.38"]
    end
    subgraph RUN["Integration"]
        APP["gala.Application"]
        LNV["LangevinNVT / LangevinNVTRigid"]
    end
    X --> XR
    AHF --> AHDHK
    NL --> AHDHK
    NL --> WFDHK
    WFDHK & AHDHK & BFH & LNV --> APP
```

Sources: [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L57-L99), [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L14-L29), [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L100-L104)

## Model Design Trade-offs

The repository exposes two philosophies for non-bonded parameterization, each with verifiable strengths and costs. The matrix-driven WFDH path captures pair-specific effects that combination rules cannot express, at the price of a 993-line data file that must grow combinatorially with every new particle type. The per-residue AHDH path is extensible — adding a new bead means adding one σ and one λ row — but collapses all pair specificity into the kernel's internal mixing rule, and the `[:20]` truncation further limits its out-of-the-box type coverage.

| Dimension | WFDH (`new.force_field`) | AHDH (`ahdh.force_field`) |
|---|---|---|
| Pair specificity | Explicit εᵢⱼ per pair | Derived by kernel mixing rule |
| Extensibility | O(N²) new rows per type | O(N) new rows per type |
| Salt dependence | κD from salt concentration | Fixed `debye_length` constant |
| Typical use | `Protein_RNA_run.py` multi-chain workflows | `SingleProteinSimulation` single-chain workflows |
| Type coverage | 20 AAs + `0` variants | 20 plain AAs (truncated) |

Sources: [new.force_field](/pygamd_v_me_50_meal/new.force_field#L1-L41), [Protein_RNA_run.py](/pygamd_v_me_50_meal/Protein_RNA_run.py#L20-L22), [single_protein.py](/pygamd_v_me_50_meal/simulation_runner/single_protein.py#L127-L132)

> [!TIP]
> Be aware that the two pathways use **incompatible suffix conventions** for variant types: `pro_add_domain` creates `D`-suffixed types (`AD`), which exist in `constants.py` and `ahdh_params`, while `new.force_field` declares `0`-suffixed variants (`A0`, `M0`). Switching a system from the AHDH runner to the WFDH runner therefore requires checking that every emitted particle type has a matching row in whichever force field file the target kernel reads — silent fallback behavior for unknown types is kernel-side and not visible in this Python layer.

## Where to Go Next

Having understood how particle types acquire physical meaning, the natural continuation depends on your goal. To see how the typed, charged, bonded XML is produced from PDB structures — including multi-molecule merging and box sizing — read [PDB-to-XML System Builder](6-pdb-to-xml-system-builder). To extend the force field with structural restraints or domain rigidification, proceed to [Elastic Network and Rigid Bodies](8-elastic-network-and-rigid-bodies). To understand how `SingleProteinSimulation` and `Protein_RNA_run.py` orchestrate the kernels, integrators, and dumpers at runtime, see [PYGAMD Simulation Runner](9-pygamd-simulation-runner). For the complete numeric tables behind every σ, λ, and charge referenced on this page, consult [Amino Acid Constants and Parameter Reference](18-amino-acid-constants-and-parameter-reference).
