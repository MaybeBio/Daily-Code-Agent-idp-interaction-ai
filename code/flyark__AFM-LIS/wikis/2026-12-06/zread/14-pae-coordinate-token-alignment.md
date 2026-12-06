

This page explains the central contract of AFM-LIS's computation core: the **positional alignment between the PAE matrix's token axes and the coordinate list** parsed from the structure file. Every LIS-family metric is computed by pairing a PAE value at `[token_i, token_j]` with a spatial distance between coordinate `i` and coordinate `j` — so if index `i` means "residue 57 of chain B" on one side and "residue 58 of chain B" on the other, every downstream number is silently wrong. The codebase solves this not with key-based joins but with an **index-discipline architecture**: coordinate parsers are written as token emitters that reproduce PAE token granularity by construction.

## The Token Granularity Problem

A PAE matrix is an `N×N` array of token indices, but what a "token" is depends on the producing platform. AlphaFold2-era outputs (ColabFold, AlphaPulldown) emit one token per polymer residue. AlphaFold3 and its derivatives (Protenix, OpenFold3, Tamarind) use a finer tokenizer: one token per residue for polymers, but **one token per atom** for non-polymer HETATM species — ions, glycans, ligands. A dimer "A–B–glycan" therefore has a PAE axis whose glycan segment is many times longer than the same chain's residue count, and every chain positioned after a glycan in the complex is offset unless coordinates replicate the same atom-per-token rule. AFM-LIS states this invariant directly in its mmCIF parser: emitting one coordinate per HETATM atom "keeps the contact map aligned with the PAE tokens; otherwise every chain after a glycan loses its contact-based metrics (cLIS -> iLIS, actifpTM)".

Sources: [lis.py](lis.py#L1428-L1435), [lis.py](lis.py#L1351-L1354)

| Platform family | Polymer token | Non-polymer token | Chain layout source |
|---|---|---|---|
| AlphaFold3 / Protenix / OpenFold3 / Tamarind | 1 per residue | 1 per atom (ion, glycan, ligand) | `token_chain_ids` from PAE JSON |
| ColabFold / AlphaPulldown (AF2-Multimer) | 1 per residue | 1 per residue-token | Structure file counts |
| Boltz / Chai-1 / generic | 1 per residue | 1 per HETATM atom (mmCIF) | Structure file counts |

Sources: [lis.py](lis.py#L1478-L1486), [lis.py](lis.py#L2104-L2124), [lis.py](lis.py#L1674-L1730)

## Architecture: Index Discipline, Not Key Joins

The pipeline never matches residues to tokens by (chain, resnum) lookup. Instead, three producers independently enumerate the *same token sequence* — the coordinate parser, the chain-boundary counter, and the PAE matrix itself — and the analysis trusts that their positions coincide. This is a deliberate architectural choice: positional coupling is O(1) at analysis time (pure numpy slicing) and avoids the combinatorial complexity of auth-vs-label numbering, insertion codes, and ligand residue keys. The cost is that every producer must implement identical token-emission rules, which the code enforces through shared constants (`ION_NAMES`, `NUCLEIC_COMP`) and mirrored code paths. The `analyze_single_model` orchestrator then reconciles lengths defensively before any slicing occurs.

```mermaid
flowchart TD
    subgraph PAE_SIDE["PAE side"]
        A["extract_pae: JSON / npy / npz / pkl"] --> B["2D token x token matrix"]
        G["token_chain_ids in AF3 JSON"] --> H["chain names + sizes in token space"]
    end
    subgraph STRUCT_SIDE["Structure side"]
        C["parse_pdb_coords / parse_cif_coords"] --> D["Cb/P coords, 1 per HETATM atom"]
        E["parse_pdb_ca_coords / parse_cif_ca_coords"] --> F["CA coords + NaN HET placeholders"]
        I["get_chains_from_structure"] -. same counting rules .-> D
    end
    H --> J["starts / cum_sum boundaries"]
    I -. fallback when no token_chain_ids .-> J
    B --> K["truncate to n_total"]
    J --> K
    D --> L["compute_contact_map"]
    K --> M["per-chain-pair PAE blocks + contact blocks"]
    L --> M
```

Sources: [lis.py](lis.py#L2104-L2165), [lis.py](lis.py#L1506-L1508)

> [!TIP]
> Because alignment is positional, the invariant is "all producers enumerate the same token sequence in the same file order." Adding a new atom-emission rule to a coordinate parser without mirroring it in `get_chains_from_cif`/`get_chains_from_pdb` keeps total length parity but silently shifts **chain boundaries** — the worst failure mode, since per-chain metrics stay plausible-looking while being misattributed.

## Coordinate Parsers as Token Emitters

Each parser extracts one coordinate per PAE token using residue-representative atoms: **CB** for proteins (falling back to **CA** only for glycine), **P** for nucleic acids (with 5'-terminal **C4'** fallback). Non-polymer species emit one coordinate *per atom*, keyed as `ion:{chain}:{idx}` or `het:{chain}:{idx}` with a per-file `het_idx` counter. Records enter an `OrderedDict` in file order, so the resulting list's position axis mirrors the PAE axis as written by the platform. Both PDB and mmCIF variants implement identical rules, and the mmCIF reader tolerates Boltz's wrapped `pdbx_PDB_model_num` lines rather than enforcing strict column counts, because a dropped data line would break positional parity.

Sources: [lis.py](lis.py#L1441-L1486), [lis.py](lis.py#L1494-L1503), [lis.py](lis.py#L1357-L1395)

The CA-only parser pair exists for pDockQ2's calibrated interface definition and must stay index-compatible with the CB parser — so instead of dropping HETATM tokens, it emits **NaN-coordinate placeholders** for them, explicitly documented as keeping indices "1:1 aligned with parse_cif_coords and the PAE matrix."

| Parser | Polymer rule | HETATM rule | Consumer | Alignment mechanism |
|---|---|---|---|---|
| `parse_pdb_coords` / `parse_cif_coords` | CB, CA@GLY, P/C4' | 1 real coord per atom | contact map, distance matrix | real coord per token |
| `parse_pdb_ca_coords` / `parse_cif_ca_coords` | CA, P/C4' | NaN placeholder per token | pDockQ2 contact map | NaN keeps slot occupied |
| `_fill_residue_gaps` (opt-in) | NaN placeholder per missing residue | appended after polymers | all (env-gated) | gap stays 1 slot wide |

Sources: [lis.py](lis.py#L1506-L1508), [lis.py](lis.py#L1511-L1514), [lis.py](lis.py#L1556-L1559), [lis.py](lis.py#L1400-L1425)

## Chain Boundaries in Token Space

For `alphafold3`/`openfold3` models, `analyze_single_model` re-reads the PAE JSON and extracts `token_chain_ids` — the tokenizer's authoritative per-token chain assignment — then folds it into an ordered `chain → token-count` map. This defines chain boundaries **in token space**, which is the only definition that matches PAE block slices; the structure-derived chain table (`get_chains_from_cif`/`get_chains_from_pdb`) is used as the fallback and supplies chain *types*. The structure-side counters implement the identical emission rules — "one token per ion atom", "non-ion HETATM: one token per atom in AF3" — so both producers agree even without the AF3 metadata present.

Sources: [lis.py](lis.py#L2111-L2141), [lis.py](lis.py#L1628-L1633), [lis.py](lis.py#L1720-L1730)

The AF3 regression fixture makes this contract testable: its `confidences.json` carries `pae` (6×6 for 2 chains × 3 residues), `token_chain_ids = ['A','A','A','B','B','B']`, `token_res_ids`, and `atom_plddts` of length `n×5` — demonstrating that token arrays, not the CIF, define the PAE axis, and that `*_confidences.json` (never the PAE-free `*_data.json` input) is the alignment source.

Sources: [tests/make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L43-L57), [tests/test_local_af3.py](tests/test_local_af3.py#L32-L36)

## Dimension Reconciliation and Block Slicing

Before any metric runs, the orchestrator reconciles the three lengths in play: PAE dimension, token-space chain total, and parsed coordinate count. The reconciliation cascade is:

1. **PAE wins over chain tables**: if `pae_size != n_total`, `n_total` is reset to the PAE dimension (trusts the matrix both sides consume).
2. **Boundaries become slices**: `np.cumsum(sizes)` yields per-chain `starts`/`cum_sum` into token space.
3. **PAE truncation**: `transform_pae_matrix(pae[:n_total, :n_total], pae_cutoff)` restricts to the reconciled range.
4. **Coordinate clamp**: `n_use = min(n_total, n_coords)` bounds contact-based metrics; chain-pair loop slices clamp endpoints via `min(cum_sum[i], n_total)`.

Sources: [lis.py](lis.py#L2143-L2159), [lis.py](lis.py#L2195-L2199)

Downstream consumers slice symmetric blocks — `pae[si:ei, sj:ej]` and its transpose — and guard the element access with explicit bounds checks, substituting a sentinel `31.0` Å for out-of-range tokens; combined with the `pae_cutoff` gate, a sentinel token simply never passes the contact filter. The actifpTM path clips each block endpoint to `n_use` before reading, so a coordinate list shorter than the PAE axis degrades to a smaller interface rather than an exception.

Sources: [lis.py](lis.py#L2000-L2002), [lis.py](lis.py#L2023-L2049), [lis.py](lis.py#L2059-L2087)

## Defensive Failure Modes

Three misalignment vectors are handled explicitly, each converting a silent shift into a graceful degradation:

- **Missing residues ('X' output)**: ColabFold writes no atoms for unknown residues, so the raw coordinate list comes up short and "every residue after the gap (and every later chain) is shifted by one against the PAE matrix." The opt-in `--fill-residue-gaps` mode inserts NaN placeholders per missing residue number within each chain's numbering range, then appends HETATM tokens after all polymer chains; NaN coordinates yield NaN distances, "which never satisfy the contact cutoff."
- **HETATM granularity**: the per-atom emission rule prevents the glycan-shift cascade described earlier.
- **CA-parser parity**: NaN placeholders keep the pDockQ2 token axis identical to the primary parser's.

Sources: [lis.py](lis.py#L1400-L1425), [lis.py](lis.py#L1511-L1514), [lis.py](lis.py#L1432-L1435)

On the PAE-ingestion side, `extract_pae` accepts a deliberately generous key set — manifest `pae_key` first, then `pae` (nested-list or flat `√N×N` reshape), AlphaFold-DB list format, `predicted_aligned_error`, Boltz `pae_matrix`, Tamarind `pde`, Protenix `token_pair_pae`, plus `.npy`/`.npz` arrays and pickle-gated AF2 results — all normalized to a 2-D `float32` matrix so the alignment layer never sees format variance. Its only contract with alignment is shape: `extract_pae` validates squareness in the pickle path but otherwise leaves dimension reconciliation to the orchestrator, keeping ingestion and alignment decoupled.

Sources: [lis.py](lis.py#L1083-L1092), [lis.py](lis.py#L1174-L1223), [lis.py](lis.py#L1155-L1164), [tests/test_local_af3.py](tests/test_local_af3.py#L78-L79)

> [!TIP]
> When debugging implausible per-chain metrics on AF3-family inputs, check `token_chain_ids` against the CIF's `label_asym_id` sequence first: token-space boundaries override structure counts, so a mismatch (e.g., a ligand chain present in one but not the other) reallocates whole PAE blocks between chain pairs while every length check still passes.

## Where This Fits in the Pipeline

This alignment layer sits between parsing and metric math: [Structure Parsing: PDB and mmCIF Coordinates](13-structure-parsing-pdb-and-mmcif-coordinates) covers the file-format readers in depth, while the sliced PAE blocks produced here flow into [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math), where `transform_pae_matrix` and the contact map are combined into LIS/cLIS/iLIS. The paired fixture strategy that exercises these invariants end-to-end is documented in [Testing with AF3 Fixtures](19-testing-with-af3-fixtures).
