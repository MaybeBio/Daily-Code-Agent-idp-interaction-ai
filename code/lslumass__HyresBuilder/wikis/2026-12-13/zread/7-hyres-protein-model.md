

This page explains the **HyRes coarse-grained protein model** as it is actually implemented in this repository: how a protein residue is reduced to 5–10 beads, how that reduction is encoded in the bundled CHARMM-format topology and parameter files, which custom OpenMM force terms replace the standard force field, and how the Python modules wire everything together into a runnable `openmm.System`. It covers conceptual grounding plus the implementation-level detail an intermediate developer needs to modify or extend the model. For the RNA counterpart, see [iConRNA & DNA Model](8-iconrna-and-dna-model); for the general force-construction machinery, see [Custom OpenMM Force Construction](14-custom-openmm-force-construction).

Sources: [README.md](README.md#L1-L16), [FFs.py](HyresBuilder/FFs.py#L1-L15)

## Design Philosophy: An Explicit Backbone with Collapsed Sidechains

HyRes sits deliberately between all-atom force fields and one-bead-per-residue models. The protein backbone is kept **near-all-atom**: the five heavy/polar backbone particles — N, H, CA, C, O — are retained at their original coordinates, preserving real backbone geometry (Ramachandran angles, bond lengths, chirality). Everything else is economical: **all sidechain heavy atoms are collapsed into one to five geometric-center beads** named CB, CC, CD, CE, CF, with glycine carrying no sidechain bead at all. This gives an intermediate resolution of roughly 6–10 particles per residue, enough to represent backbone hydrogen bonding and realistic excluded volume while staying two orders of magnitude faster than all-atom simulation.

```mermaid
graph LR
    subgraph AA["All-atom residue"]
        A1[N, CA, C, O + ~20 sidechain atoms]
    end
    subgraph CG["HyRes residue"]
        B1["N, H, CA, C, O<br/>(explicit backbone)"]
        B2["CB bead(s)<br/>geometric centers"]
    end
    AA -- "Convert2CG / PeptideBuilder" --> CG
```

Sources: [Convert2CG.py](HyresBuilder/Convert2CG.py#L17-L23), [README.md](README.md#L1-L16)

This design is motivated by the physics HyRes targets — intrinsically disordered proteins (IDPs), phase separation, and IDP–RNA condensates. In these systems, conformational ensembles are dominated by backbone hydrogen bonding and sequence-encoded sidechain interactions (charge, aromatic, hydrophobic), both of which the model preserves: backbone H-bonds through a dedicated donor–acceptor potential, and sidechain identity through per-bead-type Lennard-Jones parameters and integer charges.

Sources: [README.md](README.md#L1-L16), [Convert2CG.py](HyresBuilder/Convert2CG.py#L17-L23)

## The Bead Mapping Scheme

The authoritative mapping lives in two places that must stay consistent: `Convert2CG.at2hyres` (which computes bead coordinates when converting an all-atom PDB) and `top_hyres_GPU.inp` (which declares the corresponding topology). The rule is simple to state: backbone atoms pass through unchanged; sidechain atoms are grouped into lists defined in the `sc_mapping` dictionary, and each group's coordinate mean becomes one bead. Thirteen residues use a single CB bead; only the larger aromatic and long-charged sidechains are split further, with tryptophan getting the maximum of five beads.

Sources: [Convert2CG.py](HyresBuilder/Convert2CG.py#L689-L700), [Convert2CG.py](HyresBuilder/Convert2CG.py#L750-L758)

| Residue(s) | Sidechain beads | Atoms collapsed per bead | Total particles/residue |
|---|---|---|---|
| GLY | — | (no sidechain) | 5 |
| ALA, VAL, LEU, ILE, MET, ASN, ASP, GLN, GLU, CYS, SER, THR, PRO | CB ×1 | all sidechain heavy atoms | 6 |
| LYS | CB, CC | [CB,CG,CD] / [CE,NZ] | 7 |
| ARG | CB, CC | [CB,CG,CD] / [NE,CZ,NH1,NH2] | 7 |
| HIS | CB, CC, CD | [CB,CG] / [CD2,NE2] / [ND1,CE1] | 8 |
| PHE, TYR | CB, CC, CD | [CB,CG,CD1] / [CD2,CE2] / [CE1,CZ,(OH)] | 8 |
| TRP | CB–CF | [CB,CG] / [CD1,NE1] / [CD2,CE2] / [CZ2,CH2] / [CE3,CZ3] | 10 |
| SEP, THP (phospho) | CB, CC | CB bead + [phosphate] CC (charge −2) | 7 |

Sources: [Convert2CG.py](HyresBuilder/Convert2CG.py#L690-L700), [top_hyres_GPU.inp](HyresBuilder/forcefield/top_hyres_GPU.inp#L314-L337), [top_hyres_GPU.inp](HyresBuilder/forcefield/top_hyres_GPU.inp#L387-L400)

The output ordering in the converted PDB is itself meaningful: each residue is written as *N, H, CA → sidechain beads → C, O*. Downstream tooling (`GenPsf`, psfgen templates) relies on this order when matching atom names against the topology.

Sources: [Convert2CG.py](HyresBuilder/Convert2CG.py#L702-L770)

Several normalization rules make the converter robust to heterogeneous input PDBs. Alternate amide-hydrogen names (`HN`, `HT1`, `H`) are unified to `H`; terminal oxygens `OT2`/`OXT` are discarded; and — critically — **every hydrogen except the backbone amide H is dropped**, so sidechain polarity must be recovered entirely by bead parameters, not by explicit hydrogens. Histidine protonation variants (`HSD`, `HSE`, `HSP`, `HID`, `HIE`, `HIP`) are all unified under the single residue name `HIS`, whose topology carries neutral ring beads (the `P1H`/`P2H` types) rather than committing to one tautomer.

Sources: [Convert2CG.py](HyresBuilder/Convert2CG.py#L653-L687), [Convert2CG.py](HyresBuilder/forcefield/../Convert2CG.py#L443-L444)

> [!TIP]
> When converting structures yourself, remember that bead positions are pure geometric means of their member atoms — there is no re-refinement. Poor sidechain placement in the input all-atom structure propagates directly into CG bead coordinates.

## Topology Anatomy: `top_hyres_GPU.inp`

The topology file declares the model's particle types and residue templates in standard CHARMM RTF format, which lets the repository lean on `psfgen` for PSF generation instead of reimplementing a parser. The header comment states the charge convention outright: *Arg, Lys, Asp, Glu are CHARGED*. Roughly 40 `MASS` entries define bead types; nine of them are backbone types (`H`, `N` for proline, `NH1` for other residues, `C`, `O`, `C1E`/`C2E` for non-Gly/Gly CA, `C3E` for terminal capping methyls), and the rest are sidechain beads whose mass equals the summed mass of the atoms they replace (e.g., `A1L` Leu = 57.116 g/mol).

Sources: [top_hyres_GPU.inp](HyresBuilder/forcefield/top_hyres_GPU.inp#L1-L56), [top_hyres_GPU.inp](HyresBuilder/forcefield/top_hyres_GPU.inp#L2-L2)

A residue template follows a fixed three-group layout — `[N, H, CA]`, `[CB (+CC…)]`, `[C, O]` — with bonds `N–CA, CA–C, C–(+N), C–O, N–H, CA–CB` and an extra `CB–CC` chain for multi-bead sidechains. Integer charges live on whole beads: `RESI GLU −1` with `ATOM CB QaE −1.00`, `RESI LYS +1` with `ATOM CC QdK +1.00`, and the phospho-residues `SEP`/`THP` carry −2 on their phosphate CC bead. The type-name prefixes encode chemical character consistently: **A**-types (e.g., `A1F`, `A2V`) are uncharged apolar beads, **P**-types (e.g., `P1S`, `P1H`) are uncharged polar beads, and **Q**-types (e.g., `QaE`, `QdK`, `QdR`) are the charge carriers.

Sources: [top_hyres_GPU.inp](HyresBuilder/forcefield/top_hyres_GPU.inp#L61-L82), [top_hyres_GPU.inp](HyresBuilder/forcefield/top_hyres_GPU.inp#L268-L289), [top_hyres_GPU.inp](HyresBuilder/forcefield/top_hyres_GPU.inp#L387-L400), [top_hyres_GPU.inp](HyresBuilder/forcefield/top_hyres_GPU.inp#L314-L337)

Each template also carries a `CMAP` entry spanning two consecutive residue frames (`-C N CA C / N CA C +N`) and internal-coordinate (`IC`) tables. The IC tables are what make sequence-based building possible: `PeptideBuilder` and psfgen can chain residues using only idealized internal coordinates, since every template ships the geometric relations needed to place the next residue in the chain.

Sources: [top_hyres_GPU.inp](HyresBuilder/forcefield/top_hyres_GPU.inp#L73-L82), [README.md](README.md#L24-L31)

Terminal chemistry is folded into the model rather than handled by separate patches: the `C3E` methyl type serves as the N-terminal capping group (`C–CH3`) and C-terminal cap (`N–CH3`), which is why the `convert2cg`/`genpsf` tools offer `neutral`, `charged`, `NT`, `CT`, and `positive` terminal states that psfgen applies during PSF construction. The details of those states are covered in [Mutations & Terminus States](13-mutations-and-terminus-states) and [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids).

Sources: [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L16-L17), [README.md](README.md#L36-L42), [Convert2CG.py](HyresBuilder/Convert2CG.py#L36-L45)

## Parameter Anatomy: `param_hyres_GPU.inp`

The parameter file defines all bonded terms plus the nonbonded tables. **Backbone bonds and angles** keep realistic CHARMM19-like geometry (e.g., C=O at 1.23 Å, C–N at 1.33 Å, N–CA–C at 111.6°), and the file even annotates each entry with the all-atom CHARMM value it was derived from in trailing comments — useful archaeology when you need to trace a parameter's provenance.

Sources: [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L5-L17), [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L65-L88)

The sidechain geometry, by contrast, is deliberately *inflated* to reproduce molecular volume with a single bead. CA–CB bond lengths stretch far beyond real Cα–Cβ distances — Met's single bead sits 3.26 Å from CA (vs ~1.53 Å all-atom) and Leu's 2.71 Å — and the C–CA–CB angles are correspondingly widened (Leu 120.6°). This is volume compensation: a collapsed bead must occupy the space its whole sidechain once filled.

Sources: [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L19-L37), [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L89-L108)

> [!TIP]
> The parameter file comments encode the design rule for these inflations — entries like `! met 15 size: vol + 0.00 14 size: vol + 0.70` record that each bead's default Rmin matches its true excluded volume, while its 1-4 (sequence-neighbor) Rmin is inflated further to prevent inter-residue clash once the sidechain is collapsed. If you add a new bead type, derive both sets, not one.

Sources: [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L678-L694)

**Chirality and secondary structure** are handled by dedicated terms rather than by generic torsions. Improper torsions on `C1E–X–X–(CB)` with force constant 55 and phase 35.3° enforce L-amino-acid chirality for every residue type (plus a separate Trp ring improper), while the 24×24 `CMAP` grids correct the backbone Ramachandran surface — the ALA map's own comment states its purpose: *"only destabilize pi helix"* — and a distinct ALA-PRO map handles proline's distorted geometry.

Sources: [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L276-L304), [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L306-L314), [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L484-L485)

## Nonbonded Physics

Three interaction classes define HyRes's thermodynamics, and they map onto three distinct OpenMM force objects constructed by `FFs.buildSystem`:

| Interaction | OpenMM object | Key parameters | Notes |
|---|---|---|---|
| LJ (all pairs) | `CustomNonbondedForce` (NBFIX LJ) | per-bead-type ε, Rmin; dual 1-5/1-4 sets | 1-4 set volume-inflated per residue |
| Electrostatics | `CustomNonbondedForce` (Debye–Hückel) | screening length `dh`, dielectric `er`, cross-scaling `lmd` | salt-concentration dependent; see [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions) |
| Backbone H-bonds | `CustomHbondForce` | 10-12 potential, donor NH1–acceptor O pair: ε = 2.0 kcal/mol, Rmin = 2.9 Å | PRO excluded as donor |

Sources: [FFs.py](HyresBuilder/FFs.py#L21-L45), [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L655-L722)

The Lennard-Jones table assigns every bead type its own ε and Rmin, differentiated by sidechain chemistry (hydrophobic beads like Leu's `A1L` at ε = 0.45 are far stickier than polar ones like Gln's `P4Q` at ε = 0.102), and the `HBOND` header specifies the angular exponents (`AEXP 10 REXP 12 HAEX 4 AAEX 2`) with a 4–6 Å cutoff window. The single `NH1 O` pair line turns that generic form into a backbone-specific donor–acceptor interaction, which `buildSystem` then re-expresses as a `CustomHbondForce` over N–H···O triples, explicitly skipping proline residues because they lack an amide H.

Sources: [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L678-L714), [param_hyres_GPU.inp](HyresBuilder/forcefield/param_hyres_GPU.inp#L716-L722), [FFs.py](HyresBuilder/FFs.py#L32-L36)

One bonded-adjacent term deserves attention: `buildSystem` **replaces** OpenMM's `HarmonicAngleForce` with a Restricted Bending (ReB) potential, `0.5·kt·(θ−θ0)²/sin(θ)^kReB`. For protein CA–CB angles (and RNA backbone angles) the exponent `kReB = 2` adds a singularity-repelling factor that prevents beads from collapsing through the planar θ→0 configuration — a failure mode unique to coarse-grained angles with wide equilibrium values. All other angles use `kReB = 0`, recovering the ordinary harmonic form.

Sources: [FFs.py](HyresBuilder/FFs.py#L21-L31), [FFs.py](HyresBuilder/FFs.py#L182-L199)

After all custom forces are registered, each is assigned a unique force group index so per-term energies can be decomposed during analysis via `Context.getState(getEnergy=True, groups={i})`, and an optional `modification` callable lets you inject extra forces (restraints, bias potentials) at a well-defined point before the original `NonbondedForce` is removed. Restraint workflows built on this hook are described in [Positional & Domain Restraints](22-positional-and-domain-restraints).

Sources: [FFs.py](HyresBuilder/FFs.py#L48-L60)

## From Sequence or Structure to a Running System

The package composes these pieces into a short pipeline with two entry doors: *de novo* building from a sequence (`PeptideBuilder.build_peptide`, writing `name.pdb` from the templates' IC tables) or *conversion* of an existing all-atom structure (`Convert2CG.at2cg`). Both converge on the same PSF-generation step, where psfgen reads `top_hyres_GPU.inp`, applies terminal charge states, and emits the PSF that `FFs.buildSystem` later decorates with custom forces.

```mermaid
flowchart LR
    SEQ["Sequence string"] --> PB["PeptideBuilder.build_peptide"]
    AA["All-atom PDB"] --> H["add_backbone_hydrogen<br/>(optional)"]
    H --> C2CG["Convert2CG.at2cg<br/>(split chains, map beads)"]
    PB --> CGP["CG PDB"]
    C2CG --> CGP
    CGP --> GEN["GenPsf.genpsf<br/>(terminal state)"]
    TOP[("top_hyres_GPU.inp")] --> GEN
    GEN --> PSF["conf.psf"]
    PSF --> FF["FFs.buildSystem<br/>(ReB, DH, 1-4, H-bonds)"]
    PAR[("param_hyres_GPU.inp")] --> FF
    FF --> SYS["OpenMM System"]
```

Sources: [Convert2CG.py](HyresBuilder/Convert2CG.py#L26-L45), [README.md](README.md#L24-L42), [README.md](README.md#L100-L115)

Inside `at2cg`, mixed protein/RNA/DNA input is handled by first splitting the PDB into per-chain files and detecting each chain's molecule type from its residue names (the 20 standard amino acids, RNA letters including `A/G/C/U` variants, DNA letters, plus agglutinin `KAN`), then dispatching to the appropriate mapper per chain. PSF writing, terminus assignment, and hybrid-36 re-encoding of large atom serials happen in the same pass, so a mixed protein–RNA condensate comes out as one coherent PDB/PSF pair.

Sources: [Convert2CG.py](HyresBuilder/Convert2CG.py#L426-L455), [Convert2CG.py](HyresBuilder/Convert2CG.py#L26-L45)

Full step-by-step tutorials for the entry points live elsewhere in this catalog: sequence building in [Peptide Building from Sequence](9-peptide-building-from-sequence), the conversion mechanics in [All-Atom to CG Conversion](11-all-atom-to-cg-conversion), and PSF details in [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids). Once a system exists, the setup-to-production workflow (including the soft-core pre-relaxation that stabilizes initially clashing converted structures) is covered in [System Setup Pipeline](19-system-setup-pipeline) and [Running Production MD](20-running-production-md).

Sources: [README.md](README.md#L44-L63)

## Performance Envelope

The near-all-atom backbone buys realistic structural physics at a fraction of all-atom cost. Published benchmarks from the repository README (OpenMM 8.2) illustrate the scale range the model supports — from single-chain studies to 10⁶-bead nuclear-pore assemblies:

| System | Beads | Hardware | Speed |
|---|---|---|---|
| Monomer | 800 | GTX 2080Ti | 13 µs/day |
| GY23 LLPS | 29 K | GTX 2080Ti | 1.5 µs/day |
| LAF1-RGG LLPS | 105 K | GTX 2080Ti | 550 ns/day |
| 0N4R Tau fibril | 230 K | L40S | 750 ns/day |
| NPC inner ring | 1 369 K | L40S | 90 ns/day |

![Benchmark](https://github.com/lslumass/HyresBuilder/blob/main/examples/benchmark_system/benchmark.png?raw=true)

Sources: [README.md](README.md#L137-L160)

## Where to Go Next

To go deeper on adjacent machinery: the same builder/parameter pattern extends to RNA in [iConRNA & DNA Model](8-iconrna-and-dna-model), with stacking and pairing potentials detailed in [RNA Stacking & Base Pairing Potentials](16-rna-stacking-and-base-pairing-potentials); every bundled `.inp` file, including the mix-protein variants (`top_hyres_mix.inp`), is inventoried in [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files); and the hooks for adding new residue types, force terms, or phosphorylation states start at [Extensibility & Modification Hooks](29-extensibility-and-modification-hooks). If your goal is simulating proteins with metabolites or ions, continue to [Metabolites, Ions & Cofactors](23-metabolites-ions-and-cofactors).
