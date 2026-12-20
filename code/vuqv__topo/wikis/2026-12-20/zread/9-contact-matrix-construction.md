

The contact matrix is the structural heart of the TOPO force field: it decides *which* residue pairs attract (native contacts), *which* repel (non-native contacts), *how strongly*, and *at what distance*. This page dissects the construction pipeline implemented in `topo/utils/nonbonded.py`, from raw inputs (PDB structure, STRIDE H-bond output, `domain.yaml`) to the two dense matrices — `rmin_matrix` (well positions, nm) and `energy_matrix` (well depths, kJ/mol) — that `topo.core.models.buildCoarseGrainModel` feeds into OpenMM `CustomNonbondedForce` objects. It assumes familiarity with the energy landscape described in [Gō-like Energy Function](8-go-like-energy-function).

Sources: [nonbonded.py](topo/utils/nonbonded.py#L1-L30), [models.py](topo/core/models.py#L152-L171)

## The Contact Pipeline at a Glance

The module docstring defines a four-step workflow: (1) **hydrogen bonds** parsed from STRIDE output (0.75 kcal/mol per H-bond, capped at 1.5 kcal/mol per pair), (2) **backbone–sidechain (BS)** and **sidechain–sidechain (SS)** contacts detected geometrically at a 4.5 Å cutoff, with SS well depths drawn from the Betancourt–Thirumalai (BT) statistical potential and modulated by domain scaling, (3) **domain scaling** from YAML (`nscale` multipliers on intra/inter-domain SS contacts), and (4) **non-native repulsion** with per-residue Karanicolas–Brooks collision radii via the sum rule. All four channels merge into one symmetric `(n × n)` pair of matrices; distances are converted from Å to nm so OpenMM consumes them directly.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L8-L29)

```mermaid
flowchart TD
    PDB["PDB/CIF structure"] --> U["MDAnalysis Universe"]
    U --> RM["get_residue_mapping<br/>(chain, resid) → 0-based index"]
    STRIDE["STRIDE output (.dat)"] --> HB["parse_hydrogen_bonds<br/>DNR-only lines"]
    HB --> HBM["H-bond matrix<br/>0/1/2 (capped at 2)"]
    U --> BS["get_bs_contact_matrix<br/>directional bb→sc, 4.5 Å"]
    U --> SS["get_ss_contact_matrix<br/>sc–sc binary, 4.5 Å"]
    BT["bt_potential.csv"] --> SSE["get_ss_interaction_energy<br/>BT energies (kJ/mol)"]
    YAML["domain.yaml"] --> RY["read_yaml_config<br/>intra/inter nscale + disordered"]
    RY --> SM["SS scaling matrix"]
    SSE --> SE["SS energy × nscale"]
    SM --> SE
    HBM --> EN["energy_matrix"]
    BS --> EN
    SE --> EN
    U --> CA["CA–CA distances"]
    CA --> R2["calculate_rmin_2_values<br/>Karanicolas–Brooks radii"]
    R2 --> RM2["rmin_matrix (sum rule)"]
    EN --> OUT["build_nonbonded_interaction<br/>rmin_matrix + energy_matrix (nm, kJ/mol)"]
    RM2 --> OUT
    OUT --> F["OpenMM CustomNonbondedForce"]
```

The module exports a single entry point, `build_nonbonded_interaction(structure_file, domain_def, stride_output_file)`, which orchestrates every function above and returns the matrices plus optional per-residue radii and IDR metadata (the `return_rmin_2=True, return_idr=True` flags used by the model builder). Because the structure-based contact term is the *only* source of native attraction in the TOPO model, a failure inside this build is deliberately fatal — `models.py` wraps the call in a `try/except` that re-raises as `RuntimeError` rather than silently producing a force field with no contacts.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L23-L29), [models.py](topo/core/models.py#L152-L171)

## Foundation: Residue Indexing and Chain Safety

Every matrix in the pipeline is indexed by the 0-based order of residues in `universe.select_atoms("protein").residues`. The mapping is keyed by the tuple `(chain, resid)` rather than `resid` alone — a requirement for multi-chain structures where the same residue number repeats across chains. Before use, chain identifiers are normalized by `_norm_chain`: MDAnalysis may report a blank chain as `''` or `' '`, while STRIDE prints `'-'`; all forms collapse to the empty string so the two sources agree. `_residue_chain` prefers the PDB `chainID` and falls back to `segid` when absent, mirroring STRIDE's chain column semantics.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L109-L186)

This normalization is not cosmetic. The H-bond parser's regex captures the chain field explicitly (the original pattern matched only a literal `-`, causing chained structures to parse zero H-bonds and silently dropping all backbone hydrogen-bond energy — a documented regression in the code comments). Every contact-detection loop then keys residues by `(chain, resid)`, so all downstream matrices are multi-chain safe by construction.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L235-L256)

## The Four Contact Classes

Three channels detect *native* contacts (H-bond, BS, SS); the fourth defines what happens to *everything else* (non-native repulsion). Their detection rules, matrix semantics, and energy mappings differ — the table below is the authoritative comparison.

| Class | Source of truth | Detection rule | Matrix entry | Energy mapping |
|---|---|---|---|---|
| **H-bond** | STRIDE output file | `DNR` lines, pair canonicalized via `tuple(sorted(...))` | 0/1/2 = H-bond **count, capped at 2** | 0.75 kcal/mol per H-bond; 2+ → 1.5 kcal/mol total |
| **Backbone–sidechain (BS)** | Structure geometry | any bb atom within 4.5 Å of any sc atom; \|Δresid\| > 2 (same chain only) | 0/1/2 = number of realized **directions** (bb→sc and sc→bb) | linear in count: up to 2 × 0.37 kcal/mol |
| **Sidechain–sidechain (SS)** | Structure geometry | any sc atom within 4.5 Å of any sc atom; \|Δresid\| > 2 (same chain only) | binary 0/1 | BT potential value × domain `nscale` |
| **Non-native** | Structure geometry | all pairs with \|i−j\| > 2 that no native channel captured | per-residue Rmin/2 via sum rule | shallow repulsive well (`NON_NATIVE_KJ` ≈ 0.000132 kcal/mol) |

Sources: [nonbonded.py](topo/utils/nonbonded.py#L50-L62), [nonbonded.py](topo/utils/nonbonded.py#L8-L21)

### Hydrogen-bond matrix

`parse_hydrogen_bonds` reads only `DNR` (donor) lines from the STRIDE file. STRIDE writes every physical H-bond twice (`DNR` and `ACC`), so DNR-only parsing counts each bond exactly once, while genuinely double-bonded residue pairs (e.g., bidentate backbone H-bonds) correctly appear as two `DNR` lines. `build_hb_contact_matrix` aggregates canonical pairs into counts and stores `min(count, 2)` symmetrically — the cap encodes the model's rule that 2+ H-bonds between a pair earn a total of 1.5 kcal/mol, no more. Pairs referencing residues absent from the protein mapping (e.g., hetero residues STRIDE reported) are skipped with a warning rather than mis-placed into the wrong matrix cell.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L188-L314)

### Backbone–sidechain matrix

The BS matrix is the subtlest of the four. A BS contact is **directional**: the backbone belongs to one residue and the sidechain to the other, so a pair (i, j) admits two independent contacts — backbone of *i* touching sidechain of *j*, and vice versa. The implementation builds a set of directed `bb → sc` pairs, stores them in an **asymmetric** matrix where `M[i, j] = 1` means "backbone of i within cutoff of sidechain of j", then returns the symmetrized count `M + M.T`. Entry values are therefore 0, 1, or 2, and the energy is linear in that count: a count of 2 marks a mutually interdigitated pair earning twice the well depth.

> [!TIP]
> The BS "2" is a **structural maximum, not a cap** — fundamentally unrelated to the H-bond matrix's cap of 2 (which counts two STRIDE-reported bonds). Also note: glycine has no sidechain atoms, so it can only ever be the backbone partner, and any BS contact involving glycine caps at 1 by construction.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L394-L489)

Atom-selection hygiene matters here too. The MDAnalysis `backbone` keyword matches only N, CA, C, O, so terminal carboxyl oxygens (`OXT/OT1/OT2`) would otherwise fall into the sidechain set — creating spurious sidechain contacts for the C-terminal residue and giving glycine a fake sidechain. Both `get_bs_contact_matrix` and `get_ss_contact_matrix` explicitly exclude `OXT OT1 OT2` and hydrogens from their selections. Sequence-local exclusion (`|Δresid| ≤ LOCAL_SEPARATION = 2`) applies **only within the same chain**; inter-chain pairs are never excluded by sequence separation.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L456-L478), [nonbonded.py](topo/utils/nonbonded.py#L514-L532)

### Sidechain–sidechain matrix

The SS matrix is binary and symmetric: entry [i, j] = 1 if any sidechain atom pair is within 4.5 Å and the residues are non-local (same-chain rule as BS). The binary flag feeds the *native contact map*; the actual well depth comes from the BT potential lookup by residue *names*, not geometry — see the next section.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L491-L540)

## Energetics: BT Potential and Domain Scaling

Native SS well depths come from `load_bt_potential`, which reads `bt_potential.csv` (a residue-name × residue-name matrix) from the packaged `topo/parameters/data/` directory when given a bare filename, so the package works regardless of working directory. Raw CSV values are transformed as `KCAL_TO_KJ * |raw − BT_SHIFT_KCAL|` with `BT_SHIFT_KCAL = 0.6` — the shift is applied *before* conversion, making it a kcal/mol reference level rather than a kJ energy. `get_ss_interaction_energy` then expands this transferable lookup into an `(n × n)` matrix indexed by the universe's residue order.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L542-L614), [nonbonded.py](topo/utils/nonbonded.py#L64-L67)

Domain scaling enters through `domain.yaml`, parsed by `read_yaml_config`. The semantics are deliberate and worth internalizing: **`nscale` is a multiplier on the SS well depth, not an absolute energy** — contacts still interact at `nscale = 1.0`; scaling to 0.5 halves their depth. The YAML carries `n_residues` (required) plus three optional sections: `intra_domains` (residue lists + per-domain `nscale`), `inter_domains` (pairwise `A-B: 0.5`-style nscales, symmetrized internally), and `disordered` (IDR residue list plus the `idr_scale` and `eps_ev_kj` knobs, consumed by the IDR transform). The legacy `strength` key is still accepted with a one-time deprecation notice.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L690-L850)

Residues not assigned to any explicit domain fall into an auto-generated domain `'X'` with intra nscale 1.0 and inter nscale 1.0 to every other domain — this fallback is also what turns a YAML containing only a `disordered:` section into a legal single-domain build. `_scaling_matrix_from_config` converts the parsed config into an `(n × n)` multiplier matrix: same-domain pairs get the intra nscale, different-domain pairs get the registered inter nscale.

> [!TIP]
> Unspecified inter-domain pairs default to **1.0, not 0.0**. The scaling matrix only modulates contacts that already exist in the native map; an unregistered domain pair leaves its native contacts untouched rather than silently deleting them. To decouple two domains (e.g., during ladder optimization described in [nscale Ladder Optimizer](17-nscale-ladder-optimizer)), you must set the pair to 0.0 explicitly.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L809-L828), [nonbonded.py](topo/utils/nonbonded.py#L878-L925)

## Non-Native Repulsion: Karanicolas–Brooks Rmin/2

Every residue pair not captured by a native channel must still physically exclude each other. `calculate_rmin_2_values` derives per-residue collision radii from structure: for residue *i*, it collects CA–CA distances to all residues that are (1) not in contact with *i* and (2) farther than `LOCAL_SEPARATION` in sequence, takes the minimum, and computes

```
Rmin/2[i] = 0.5 × 2^(1/6) × min_noncontact_CA_distance[i]
```

The `2^(1/6)` factor (`RMIN_SCALE_FACTOR`) scales the closest-approach distance (LJ σ) to the full collision diameter Rmin, and the `0.5` yields the per-residue *radius*. Non-native pairs then combine by the **sum rule**: `Rmin_ij = Rmin/2[i] + Rmin/2[j]`. If a residue has no qualifying non-contact partner (pathological compactness), the radius falls back to 0.0. These same radii are stored on the model via `setParticlesRadii`, keeping the force-field dump consistent with the actual per-residue excluded volumes.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L927-L966), [models.py](topo/core/models.py#L177-L180), [nonbonded.py](topo/utils/nonbonded.py#L20-L21)

## The IDR Transform

When the YAML declares a `disordered:` section, `apply_disorder` runs at the very end of `build_nonbonded_interaction`, after the folded build is complete and everything is in nm. It overwrites **in place**, touching only entries involving a disordered residue — folded-folded pairs and every folded residue's K-B radius remain byte-identical to a folded-only run. Three invariants define the transform:

1. **Native contacts are stripped** from every pair touching an IDR bead (IDR-IDR and IDR-folded alike; the partner's status does not enter).
2. **Well depths become** `max(NON_NATIVE_KJ, idr_scale × eps_BT(i, j))`, where `idr_scale` defaults to 0.10 (calibrated on an 18-protein SAXS set, giving ν = 0.566 vs. experimental 0.551) and `eps_ev_kj` defaults to 0.8368 kJ/mol — the HPS/Dignon repulsive-core value.
3. **Radii switch to the transferable per-AA table** `IDR_RMIN_2_NM` (O'Brien per-residue radii), because structure-derived K-B radii are meaningless for arbitrary/disordered coordinates; both bead classes then carry the same quantity (an Rmin/2), keeping the sum rule coherent for cross pairs.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L69-L103), [nonbonded.py](topo/utils/nonbonded.py#L968-L996)

Note the deliberate unit-boundary discipline: the `2^(1/6)` σ conversion is *not* applied inside `apply_disorder` — it belongs inside the IDR force's own OpenMM expression (`sigma = 2^(-1/6) R_ij` recovers the van der Waals sum). The transform also handles YAML overlaps: a residue listed in both a domain and `disordered:` is treated as disordered, logged as info rather than error. Full IDR force-field details are covered in [Intrinsically Disordered Regions](15-intrinsically-disordered-regions).

Sources: [nonbonded.py](topo/utils/nonbonded.py#L830-L848), [nonbonded.py](topo/utils/nonbonded.py#L986-L996)

## From Matrices to OpenMM Forces

The model builder consumes the pipeline output and partitions the pair space across force objects. Without disorder, a single unrestricted `addCustomNonBondedForce(rmin_matrix, energy_matrix, use_pbc)` implements the combined native + non-native contact potential (the 12-10-6 form). With disorder, pairs are split **once, at build time**, across two forces with disjoint interaction groups: the 12-10-6 keeps `{folded} × {folded}` pairs (preserving the native contact and its desolvation barrier), while every pair touching an IDR bead goes to the Ashbaugh-Hatch 12-6 force. Neither force's groups are widened later.

Sources: [models.py](topo/core/models.py#L182-L198), [system.py](topo/core/system.py#L81-L87)

One last structural detail connects the matrices to bonded topology: the model's non-bonded exclusion index is **2**, meaning 1-2 and 1-3 bonded neighbors are excluded from the contact force — which is exactly why the contact-detection loops exclude `|Δresid| ≤ LOCAL_SEPARATION = 2` pairs. The two constants are coupled: native contacts survive in the matrices at sequence separation `|i − j| ≥ 3`, matching the pairs the force actually evaluates.

Sources: [system.py](topo/core/system.py#L61-L63), [nonbonded.py](topo/utils/nonbonded.py#L55)

```mermaid
flowchart LR
    subgraph Build["models.buildCoarseGrainModel"]
        NB["build_nonbonded_interaction"] --> R["rmin_matrix<br/>(nm)"]
        NB --> E["energy_matrix<br/>(kJ/mol)"]
        NB --> R2["rmin_2 list"]
        NB --> ID["idr metadata or None"]
        R2 --> PR["setParticlesRadii"]
        R & E --> F1["addCustomNonBondedForce<br/>folded × folded (12-10-6)"]
        ID -->|idr != None| F2["addIDRNonBondedForce<br/>IDR-involving (Ashbaugh-Hatch 12-6)"]
    end
    F1 --> SYS["mm.System"]
    F2 --> SYS
```

## Summary and Reading Path

The contact construction pipeline turns three inputs into one coherent force field in four channels: STRIDE-derived H-bonds (counted, capped), geometric BS contacts (directional, linear energy), geometric SS contacts flagged against the BT potential (scaled by domain), and sum-rule repulsion for everything else — optionally transformed for disorder at the end. The output contract is simple: symmetric `rmin_matrix` (nm) and `energy_matrix` (kJ/mol) of shape `(n_residues, n_residues)`, plus per-residue `rmin_2` and optional IDR metadata.

| Artifact | Consumed by | Related page |
|---|---|---|
| `energy_matrix` well depths | `CustomNonBondedForce` expression | [Gō-like Energy Function](8-go-like-energy-function) |
| `rmin_2` per-residue radii | `setParticlesRadii` / force-field dump | [Per-Residue Parameters](10-per-residue-parameters) |
| `idr` metadata | force partition + IDR force | [Intrinsically Disordered Regions](15-intrinsically-disordered-regions) |
| `nscale` scaling matrix | SS well-depth modulation | [nscale Ladder Optimizer](17-nscale-ladder-optimizer) |
| Native contact map | Q scoring at runtime | [Native Contact Q Analysis](25-native-contact-q-analysis) |

Sources: [nonbonded.py](topo/utils/nonbonded.py#L1-L30), [models.py](topo/core/models.py#L157-L180)

To continue, read how the matrices parametrize the potential in [Gō-like Energy Function](8-go-like-energy-function) and how per-residue masses, charges, and radii are assigned in [Per-Residue Parameters](10-per-residue-parameters).
