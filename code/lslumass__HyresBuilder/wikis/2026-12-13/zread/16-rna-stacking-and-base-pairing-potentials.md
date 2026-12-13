

The iConRNA coarse-grained model represents each RNA nucleotide with a handful of beads, which means the two dominant physical drivers of RNA structure — **base stacking** and **Watson–Crick base pairing** — cannot emerge from generic Lennard-Jones terms. Instead, HyresBuilder constructs them as dedicated, purpose-built OpenMM forces: a `CustomCentroidBondForce` that stapling consecutive bases together along the chain backbone, and two `CustomHbondForce` instances that create directional, angle-gated A–U and C–G pairing attractions. This page dissects the exact potential forms, the per-pair parameter dictionaries, the atom-site selection logic that identifies bases in the PSF, and the behavioral differences between the legacy and current builders.

Sources: [FFs.py](HyresBuilder/FFs.py#L44-L51), [RNAFF.py](HyresBuilder/RNAFF.py#L76-L82)

## Two Builders, One Potential Family

The stacking/pairing logic exists in two generations. The standalone module `RNAFF.py` exposes the original `iConRNASystem(psf, system, ffs)` (the PNAS 2025 model), where `eps_base` is read from the caller-supplied `ffs` dictionary. The current engine, `FFs.py`, contains two builders: `buildSystem` (the mixed HyRes-protein + iConRNA system) and a duplicated `iConRNASystem` (RNA-only), both of which hard-code their base energy scales. In all three, the stacking and pairing forces are added late in the construction sequence and replace the generic CHARMM-derived forces that `CharmmPsfFile.createSystem` produced.

```mermaid
flowchart TD
    PSF["PSF + System from CharmmPsfFile.createSystem"] --> SEL{"Builder selection"}
    SEL -->|"RNA-only, standalone"| R1["RNAFF.iConRNASystem<br/>eps_base from ffs dict"]
    SEL -->|"RNA-only"| R2["FFs.iConRNASystem<br/>eps_base = 2.05 kcal/mol (hard-coded)"]
    SEL -->|"protein + RNA"| R3["FFs.buildSystem<br/>eps_base = 3.4 kcal/mol (hard-coded)"]
    R1 --> F1["ReBAngleForce + DH electrostatics<br/>+ StackingForce + AUpairForce + CGpairForce"]
    R2 --> F2["R1 set + 1-4 corrections<br/>+ unique ForceGroups"]
    R3 --> F3["R2 set + protein N-H...O H-bonds<br/>+ modification() hook"]
    F1 --> RM["remove NonbondedForce<br/>and HarmonicAngleForce"]
    F2 --> RM
    F3 --> RM
    RM --> SYS["System ready for Context / XML serialization"]
```

Within `FFs.buildSystem`, stacking is stage 7 of the documented build order (after ReB angles, Debye–Hückel electrostatics, 1–4 corrections, and protein backbone H-bonds), followed immediately by the pairing forces; `RNAFF.iConRNASystem` performs the same two steps but without the protein-specific terms. Both `FFs` builders also accept a `modification(system)` callable that runs after pairing is registered — the sanctioned injection point for extra potentials.

Sources: [FFs.py](HyresBuilder/FFs.py#L20-L58), [FFs.py](HyresBuilder/FFs.py#L289-L443), [RNAFF.py](HyresBuilder/RNAFF.py#L8-L110)

## Coarse-Grained Base Sites: The NA–ND Atom Vocabulary

Every potential on this page is anchored to atom **names** rather than indices, so the logic is topology-driven and survives residue reordering. Each nucleotide contains pseudo-atoms named `NA` through `ND`; the base identity (A, G, C, U) comes from the residue name. Two index-scan passes build the required site lists: one for stacking centroids (triggered by the `NA` atom), and one for pairing donors/acceptors (triggered by `NB`, `NC`, `ND`).

| Residue | Stacking centroids | Pairing sites collected | Role in pairing |
|---|---|---|---|
| A (purine) | `[NA, NA+1]` and `[NA+2, NA+3]` | `NC` (a1), `NB` (a2), `ND` (a3) | Acceptor only |
| G (purine) | `[NA, NA+1]` and `[NA+2, NA+3]` | `NC` (a1), `NB` (a2), `ND` (a3), `NA` (a3-alt, current only) | Acceptor only |
| C (pyrimidine) | two groups over `[NA, NA+1, NA+2]` (current) or `[NA,NA+1]`/`[NA+1,NA+2]` (legacy) | `NB` (d1), `NC` (d2), `NA` (d3, current only) | Donor only |
| U (pyrimidine) | two groups over `[NA, NA+1, NA+2]` (current) or `[NA,NA+1]`/`[NA+1,NA+2]` (legacy) | `NB` (d1), `NC` (d2), `NA` (d3, current only) | Donor only |

Two implementation details matter. First, the group construction assumes a fixed atom ordering inside each residue (as defined by the bundled `top_RNA` files), since groups are assembled from consecutive atom indices. Second, the counters `num_A`/`num_G`/`num_C`/`num_U` accumulate per atom, not per residue — they are only used as zero/non-zero presence guards before a pair force is instantiated, so the miscount is harmless.

Sources: [RNAFF.py](HyresBuilder/RNAFF.py#L83-L159), [FFs.py](HyresBuilder/FFs.py#L299-L373), [FFs.py](HyresBuilder/FFs.py#L624-L700)

## The Base Stacking Potential

Stacking is implemented as `CustomCentroidBondForce(2, ...)` — each "bond" connects exactly two groups by their centroid distance `r = distance(g1, g2)`. Because this is a bond-list force, there is no cutoff and no exclusion machinery; the list is fixed at construction time. The registered bonds follow a strictly **sequential** rule: with residues occupying even positions `2k` in the group list, each bond joins group `2k+1` (second centroid of residue *k*, its six-membered ring) to group `2k+2` (first centroid of residue *k+1*). Stacking is therefore a nearest-neighbor-in-sequence term, not a long-range contact term — the helical geometry emerges because consecutive stacked pairs drag each other into register.

```mermaid
flowchart LR
    subgraph RK["Residue k"]
        G1["centroid 1 = group 2k"] --> G2["centroid 2 = group 2k+1"]
    end
    subgraph RK1["Residue k+1"]
        H1["centroid 1 = group 2k+2"] --> H2["centroid 2 = group 2k+3"]
    end
    G2 == "StackingForce bond<br/>eps = scales[res_k + res_k+1] x eps_base" ==> H1
```

The potential form differs between generations. The legacy builders use a (10, 6) power law with a single **global** equilibrium distance `r0 = 0.34 nm`:

```
eps_stack*(5*(r0/r)^10 - 6.0*(r0/r)^6);  r = distance(g1,g2)
```

The current `buildSystem` upgrades this to a (12, 10) form with a **per-bond** `r0` drawn from a residue-pair-specific table:

```
eps_stack*(5*(r0/r)^12 - 6.0*(r0/r)^10);  r = distance(g1, g2)
```

In both forms the coefficients 5 and 6 are chosen so that `U(r0) = -eps_stack`. The well depth is `scales[pij] * eps_base`, where `pij` is the two-letter concatenation of the residue names **in sequence order** — the dictionaries deliberately encode directional asymmetry (e.g., legacy `CA = 0.4` vs `AC = 0.8`; current `GA = 1.1` vs `AG = 1.0`).

| Pair | legacy scale | current scale | current r0 (nm) | Pair | legacy scale | current scale | current r0 (nm) |
|---|---|---|---|---|---|---|---|
| AA | 1.0 | 1.0 | 0.35 | CA | 0.4 | 0.6 | 0.40 |
| AG | 1.0 | 1.0 | 0.35 | CG | 0.5 | 0.6 | 0.40 |
| AC | 0.8 | 0.8 | 0.38 | CC | 0.5 | 0.5 | 0.43 |
| AU | 0.8 | 0.8 | 0.38 | CU | 0.3 | 0.4 | 0.43 |
| GA | 1.0 | 1.1 | 0.35 | UA | 0.3 | 0.5 | 0.40 |
| GG | 1.0 | 1.1 | 0.35 | UG | 0.3 | 0.5 | 0.40 |
| GC | 1.0 | 0.8 | 0.38 | UC | 0.2 | 0.4 | 0.43 |
| GU | 1.0 | 0.8 | 0.38 | UU | 0.0 | 0.1 | 0.43 |

The purine–purine rows carry the strongest wells and the shortest equilibrium distances; the `UU` legacy scale of exactly `0.0` means pyrimidine-only consecutive uridines receive a zero-depth bond (registered but inert).

Sources: [RNAFF.py](HyresBuilder/RNAFF.py#L93-L110), [FFs.py](HyresBuilder/FFs.py#L289-L325), [FFs.py](HyresBuilder/FFs.py#L617-L651)

## The Base Pairing Potentials: A-U and C-G

Pairing uses `CustomHbondForce`, which provides the right primitive: a fixed set of 3-site acceptor and 3-site donor groups, candidate filtering by a 0.65 nm cutoff (nonbonded method inherited from the original `NonbondedForce`), and a per-candidate energy expression. Each of the two Watson–Crick pairs gets its own force object, so A–U and C–G wells can be decomposed independently in energy analysis.

The current A–U expression is the canonical example of the pattern — **two** distance terms (one per hydrogen-bond-like contact) multiplied by an **angular gate**:

```
eps_AU*(5.0*(r_au/r)^12 - 6.0*(r_au2...)^10  ... )*step_phi;
r  = distance(a1,d1);  r2 = distance(a3,d2);
step_phi = step(cos_phi)*cos_phi;  cos_phi = -cos(phi)^5;  phi = angle(d1,a1,a2);
```

Here `a1`/`a3` are adenine sites (`NC`, `ND`), `d1`/`d2` are uracil sites (`NB`, `NC`), and `phi` is the donor–acceptor–anchor angle. The gate `step(-cos(phi)^5) * (-cos(phi)^5)` is exactly zero for `phi ≤ 90°` and grows smoothly toward `+1` as the donor–acceptor axis straightens, so pairing attraction only switches on for near-linear in-plane approaches. The legacy variant uses the softer gate `-2*cos(phi)^3` with (10, 6) distance terms. A notable fossil: the legacy C–G formula defines `psi = dihedral(a3,a1,d1,d2)` but never multiplies it into the energy — a defined-but-unused intermediate inherited from the original PNAS implementation.

| Parameter | A–U (legacy) | A–U (current) | C–G (legacy) | C–G (current) |
|---|---|---|---|---|
| Force name | `AUpairForce` | `AUpairForce` | `CGpairForce` | `CGpairForce` |
| eps scale | `A-U`: 0.395 | `A-U`: 0.89 | `C-G`: 0.545 | `C-G`: 1.14 |
| Well depth (kcal/mol) | 2.05×0.395 ≈ 0.81 | 3.4×0.89 ≈ 3.03 | 2.05×0.545 ≈ 1.12 | 3.4×1.14 ≈ 3.88 |
| r (nm) | 0.304 | 0.35 | 0.304 | 0.35 |
| r2 (nm) | 0.37 | 0.40 | 0.35 | 0.38 |
| Acceptor sites (a1,a2,a3) | A:NC, A:NB, A:ND | same | G:NC, G:NB, G:ND | same |
| Donor sites (d1,d2,d3) | U:NB, U:NC, — | U:NB, U:NC, U:NA | C:NB, C:NC, — | C:NB, C:NC, C:NA |
| Angular gate | −2·cos³φ | −cos⁵φ | −2·cos³φ (+ unused ψ) | −cos⁵φ |
| Cutoff | 0.65 nm | 0.65 nm | 0.65 nm | 0.65 nm |

The directionality is absolute: acceptor lists contain only purines and donor lists only pyrimidines, so a reversed U···A or G···C encounter registers no candidates. Each force is only created if **both** partner bases exist in the topology (`num_A != 0 and num_U != 0`, etc.).

> [!TIP]
> The G–U wobble pair is prepared but dormant in the current builder: the `scales` dictionary defines `G-U: 0.76` and `general: 0.76`, and a complete `CustomHbondForce` block for it exists in `FFs.py` — fully commented out (L419–L439). The module docstring advertises wobble pairing, but the shipped `buildSystem` only instantiates A–U and C–G forces; enabling G–U is a one-block uncomment plus a `context.reinitialize()` in your run script.

Sources: [RNAFF.py](HyresBuilder/RNAFF.py#L160-L202), [FFs.py](HyresBuilder/FFs.py#L375-L439), [FFs.py](HyresBuilder/FFs.py#L701-L743)

## Legacy vs Current: Functional-Form Migration

For anyone porting results between the PNAS 2025 model and the current mixed-system builder, the differences are systematic, not incidental: heavier wells, stiffer repulsive walls, pair-specific equilibrium distances, and a chain-aware stacking graph.

| Dimension | Legacy (`RNAFF.iConRNASystem`, `FFs.iConRNASystem`) | Current (`FFs.buildSystem`) |
|---|---|---|
| Stacking form | (10, 6) Mie | (12, 10) Mie |
| Stacking r0 | global 0.34 nm | per-pair, 0.35–0.43 nm (`r0s`) |
| eps_base | 2.05 kcal/mol (`RNAFF` reads `ffs['eps_base']`) | 3.4 kcal/mol, hard-coded |
| Strongest stacks | GA/GG/GC/GU = 1.0 | GA/GG = 1.1 |
| Pairing form | (10, 6) × step(−2cos³φ) | (12, 10) × step(−cos⁵φ) |
| Pairing well depths | ~0.8 / ~1.1 kcal/mol | ~3.0 / ~3.9 kcal/mol |
| Donor 3rd site (d3) | absent (`-1`) | registered (U:NA / C:NA) |
| G–U wobble | absent | scales defined, force block commented out |
| Stacking graph | no chain check | requires same `chain.id` for the bonded pair |
| Force groups | not set (`RNAFF`) / set (`FFs`) | unique group per force |
| modification hook | no (`RNAFF`) / yes (`FFs`) | yes |

> [!TIP]
> The (12, 10) stacking form places its minimum exactly at `r0` with depth `eps_stack` (the derivative `-60r⁻¹³ + 60r⁻¹¹` vanishes at `r = r0`). The legacy (10, 6) form does not: its minimum sits at `(50/36)^{1/4} · r0 ≈ 1.086 · r0` with an effective depth of ≈ 1.47 × `eps_stack`. If you calibrate against experimental stacking free energies, the two generations apply different effective depths per unit of `eps_base` — do not transfer fitted `eps_base` values between them.

> [!TIP]
> Chain-awareness of stacking is new in `buildSystem`: the group list carries `atom.residue.chain.id` and the bond loop skips pairs whose chain IDs differ. The legacy builders build stacking bonds purely from atom-order adjacency, so in a multi-chain system (e.g., packed LLPS condensates) the last residue of chain *k* and the first residue of chain *k+1* would silently receive a spurious stacking bond. If you run legacy `iConRNASystem` on multi-chain systems, verify stack counts in the `add N stacking pairs` log line.

Sources: [RNAFF.py](HyresBuilder/RNAFF.py#L76-L110), [FFs.py](HyresBuilder/FFs.py#L289-L323), [FFs.py](HyresBuilder/FFs.py#L503-L518)

## Runtime Integration and Observability

From the user's seat, these potentials are never constructed directly. A typical flow builds the CG structure from sequence, generates the PSF, then hands `params` to the setup utility, which computes solution-condition parameters (Debye length from salt, dielectric from temperature) and delegates to one of the builders above. The stacking/pairing forces land in the final `System` under stable names, and because `FFs` builders assign one `ForceGroup` per force, per-term energy decomposition is available for free during analysis.

```mermaid
flowchart LR
    SEQ["sequence string"] --> B["RNAbuilder.build<br/>-> CG PDB"]
    B --> P["GenPsf.genpsf<br/>-> PSF"]
    P --> S["utils.iConRNA_setup(params)<br/>cal_dh / cal_er -> DH params"]
    S --> FF["iConRNASystem or buildSystem<br/>adds StackingForce / AUpairForce / CGpairForce"]
    FF --> X["System XML + Simulation"]
    X --> E["energy decomposition<br/>groups = force index"]
```

The bundled `run_iConRNA.py` script exercises exactly this path — calling `utils.iConRNA_setup(params)`, serializing the system to XML (useful for diffing force tables across parameter changes), and printing every force name with its force group — so the three forces on this page appear as `StackingForce`, `AUpairForce`, and `CGpairForce` in that inventory. Note that solution conditions (salt, Mg²⁺, temperature) tune the Debye–Hückel electrostatics term only; `eps_base` and all scales/r0 tables on this page are static constants in the source, which is why sequence-level RNA thermology here is governed entirely by the values tabulated above.

Sources: [utils.py](HyresBuilder/utils.py#L29-L60), [scripts/run_iConRNA.py](scripts/run_iConRNA.py#L46-L69), [examples/test_RNA.py](examples/test_RNA.py#L1-L8)

## Where to Go Next

This page covered the potential forms and their construction logic. For the surrounding machinery: [Custom OpenMM Force Construction](14-custom-openmm-force-construction) explains the general replace-and-augment pattern these builders follow; [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions) details the screened-charge term that runs alongside stacking; [G-Quadruplex Force Field Extension](17-g-quadruplex-force-field-extension) extends pairing to G-G tetrads via `rG4sSystem`; [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files) documents the `top_RNA.inp` atom ordering that the NA-site index arithmetic depends on; and [iConRNA & DNA Model](8-iconrna-and-dna-model) gives the model-level perspective of the bead mapping used here.
