

Every score this pipeline emits — LIS, cLIS, iLIS, LIA, cLIA, iLIA, ipSAE, actifpTM, pDockQ, pDockQ2 and their LI- variants — reduces to arithmetic over exactly two derived matrices: a **transformed PAE confidence map** and a **physical-distance contact map**. This page documents how those two matrices are constructed, the algebra of their combination, and the auxiliary transforms (PAE decay, logistic calibrations) that feed the companion metrics. It assumes you have already read how coordinates and PAE rows are aligned; here we work on the aligned matrices themselves.

Sources: [lis.py](lis.py#L2-L12), [lis.py](lis.py#L19-L20)

## The Derivation Pipeline: Two Matrices Feed Everything

For each model, `analyze_single_model` computes the derived matrices **once** and then slices them per chain pair. The full PAE matrix is transformed with `transform_pae_matrix(pae[:n_total, :n_total], pae_cutoff)`, the Cb coordinate list is converted into a boolean contact map with `compute_contact_map(coords, cb_cutoff)`, and two auxiliary geometric structures are built: a CA-only contact map (hardcoded 8 Å) reserved for pDockQ2, and a full Euclidean distance matrix at a 15 Å working cutoff for ipSAE. No metric recomputes distances or transforms; they only consume slices of these precomputed products.

Sources: [lis.py](lis.py#L2104-L2165), [lis.py](lis.py#L2167-L2172)

```mermaid
flowchart LR
    PAE["Raw PAE matrix<br/>(JSON/NPZ/NPY/PKL)"] --> T["transform_pae_matrix<br/>linear ramp at pae_cutoff=12"]
    T --> CM["Transformed confidence map<br/>(asymmetric, N x N)"]
    ST["Structure PDB/mmCIF"] --> C["parse_structure_coords<br/>Cb (CA for GLY, P/C4')"]
    ST --> CA["parse_structure_ca_coords<br/>CA + NaN placeholders"]
    C -->|"pdist / squareform"| K["Contact map<br/>Cb-Cb &le; cb_cutoff=8&Aring;"]
    CA -->|"hardcoded 8&Aring;"| KC["CA contact map<br/>(pDockQ2 only)"]
    C -->|"cdist"| DM["Distance matrix<br/>15&Aring; cutoff (ipSAE)"]
    CM & K --> M["LIS / cLIS / iLIS<br/>LIA / cLIA / iLIA<br/>actifpTM"]
    CM & KC --> M2["pDockQ2 / LIpDockQ2"]
    PAE & DM --> M3["ipSAE"]
    K --> M4["pDockQ / LIpDockQ"]
```

The two cutoffs are the CLI's primary knobs: `--pae-cutoff` (default 12, in PAE units) and `--cb-cutoff` (default 8, in Ångströms). Everything downstream inherits from these two numbers.

Sources: [lis.py](lis.py#L14-L23), [lis.py](lis.py#L42-L43)

> [!TIP]
> The contact map is built on **Cb** coordinates (falling back to CA for glycine, P for nucleic phosphates, and 5′-terminal C4′ when P is absent) — not CA. Only the pDockQ2 path uses a CA-derived map, and that map is deliberately decoupled from `--cb-cutoff` so the fitted logistic constants are never invalidated by user settings.

## The PAE Confidence Transform: A Linear Ramp

The transform converts raw PAE values into a [0, 1] confidence scale via a **linear decay over the cutoff window**: a token pair with PAE 0 transforms to ≈1, PAE falls linearly as confidence degrades, and a cell exactly at the cutoff scores 0. The code makes this boundary behavior explicit: *"Confident cells are PAE <= cutoff. A cell exactly at the cutoff scores 0 but still counts, so the mask comes from the PAE itself, not from transformed > 0."* That distinction matters for the score denominators — the cutoff cell contributes 0 to the numerator but 1 to the count, which is why the confident-cell mask `t_pos = pae[si:ei, sj:ej] <= pae_cutoff` is derived from the **raw** PAE, never from the transformed values.

Sources: [lis.py](lis.py#L2153-L2154), [lis.py](lis.py#L2202-L2209)

Two structural properties of this transform shape the whole metric family. First, it is applied to the **entire N×N matrix at once** (`pae[:n_total, :n_total]`), after which chain-pair blocks are sliced out — so per-pair work is O(block²) array slicing, not O(N²) recompute. Second, the PAE matrix is **asymmetric**: PAE(i→j) asks how well token *i* is positioned given token *j*, so `transformed[si:ei, sj:ej]` and `transformed[sj:ej, si:ei]` are different matrices, and every directional metric is computed per-direction before symmetrization.

Sources: [lis.py](lis.py#L2143-L2154), [lis.py](lis.py#L2195-L2200)

## The Contact Map: Pure Geometry at a Physical Cutoff

`compute_contact_map` converts the parsed coordinate list into a pairwise Euclidean distance matrix (the module imports `pdist`/`squareform` from scipy for exactly this) and thresholds it: cell (a, b) is a contact iff distance ≤ `cb_cutoff`. The definition is **strictly geometric** — no PAE information enters. This is asserted repeatedly in the code: pDockQ's interface is described as *"pure geometric interface (Cb<8A, NO PAE at all)"*, and `calc_pdockq2_chain`'s docstring stresses that its `contact_block` comes from *"cb_cutoff physical distance, NOT a PAE cutoff."*

Sources: [lis.py](lis.py#L42-L43), [lis.py](lis.py#L2235-L2241), [lis.py](lis.py#L2526-L2528)

Coordinate parsing guarantees the contact map is **index-aligned with the PAE matrix**. Polymer residues contribute one Cb each (CA for GLY, P or 5′-terminal C4′ for nucleic acids), while non-polymer HETATM atoms contribute **one coordinate per atom** — because AlphaFold3 tokenizes every glycan/ligand atom separately, so the PAE matrix has one token per HETATM atom; collapsing them would shift every subsequent chain out of alignment and silently zero their contact-based metrics (cLIS → iLIS, actifpTM). The CA-only parser used for pDockQ2 inserts NaN placeholders at those token positions to preserve the same 1:1 alignment.

Sources: [lis.py](lis.py#L1351-L1397), [lis.py](lis.py#L1428-L1435), [lis.py](lis.py#L1511-L1514)

NaN safety is a designed property, not an accident: under `--fill-residue-gaps`, residues with no atoms in the PDB become NaN-coordinate placeholders so downstream rows stay aligned with the PAE matrix, and *"NaN distances never satisfy the contact cutoff"* — a gap residue simply cannot form a contact, rather than corrupting the map.

Sources: [lis.py](lis.py#L1400-L1413)

> [!TIP]
> Watch the transform-vs-mask trap: `transformed > 0` is **not** equivalent to `pae <= pae_cutoff`. The boundary cell (PAE exactly at cutoff) transforms to 0 but still counts in LIS's denominator — filtering on the transformed values instead of the raw PAE would shrink both numerator count and denominator by different amounts and shift scores upward for borderline interfaces.

## Five Interface Definitions, One Model

The pipeline intentionally maintains **multiple, mutually independent interface definitions** — each metric consumes the mask whose calibration it was fitted against. Mixing them would silently break score comparability.

| Mask | Definition | Consumed by | Controlled by |
|---|---|---|---|
| PAE-confidence | PAE ≤ `pae_cutoff` (both directions) | LIS, LIA, LIR | `--pae-cutoff` (12) |
| Contact-filtered | PAE ≤ cutoff **AND** Cb-contact | cLIS, cLIA, cLIR, LIpLDDT, LIpDockQ | both cutoffs |
| Geometric (Cb) | Cb–Cb ≤ `cb_cutoff`, no PAE | pDockQ (original Bryant et al. interface) | `--cb-cutoff` (8 Å) |
| Geometric (CA) | CA–CA ≤ **hardcoded 8 Å** | pDockQ2 / LIpDockQ2 | none — frozen by design |
| Distance matrix | full cdist matrix, 15 Å working cutoff | ipSAE | none — method-internal |

Sources: [lis.py](lis.py#L2161-L2172), [lis.py](lis.py#L2235-L2241), [lis.py](lis.py#L2266-L2290)

The pDockQ2 decoupling deserves emphasis: the code states outright that its own CA-CA interface is *"hardcoded 8A regardless of --cb-cutoff -- its fitted logistic constants are only valid for the exact interface definition they were calibrated against."* The same logic applies in reverse for LIpDockQ: it reuses the file's own `either_contact` (PAE-cutoff AND contact) cells rather than rebuilding a mask from the cLIR residue sets, because *"a row x col outer product of those two sets would admit (row,col) pairs that individually never had a confident contact."*

Sources: [lis.py](lis.py#L2161-L2165), [lis.py](lis.py#L2280-L2294)

## From Blocks to Scores: LIS, cLIS, and the Count Family

For each ordered chain pair (i, j), the four block quantities are computed by masking and summing:

- **LIS** = Σ transformed[si:ei, sj:ej] over cells with PAE ≤ cutoff ÷ count of those cells — the mean transformed confidence of the PAE-confident interface.
- **cLIS** = same numerator, but the mask is intersected with the contact block (`t_pos & contact_block`) — the mean transformed confidence restricted to *physically plausible* contacts.
- **LIA** = count of cells with PAE ≤ cutoff in the (i,j) block plus the (j,i) block — a raw cell count, no transform applied.
- **cLIA** = the same count further filtered by contact (`(pae_ij_c <= cutoff) & contact_block`).

The composite metrics are geometric means: **iLIS = √(LIS · cLIS)**, **iLIA = √(LIA · cLIA)**, and **iLISA = iLIS · iLIA**. LIR/cLIR residue sets are built cell-wise: a residue joins LIR if *either* PAE direction is confident on any of its cells (`either_pos = t_pos | (pae[sj:ej, si:ei].T <= pae_cutoff)`), and cLIR adds the contact intersection.

Sources: [lis.py](lis.py#L2202-L2234), [lis.py](lis.py#L2251-L2264), [lis.py](lis.py#L2300-L2302), [lis.py](lis.py#L2332-L2335)

Symmetrization then merges (i, j) and (j, i) into one CSV row, and the aggregation rule is metric-specific — a detail that matters if you extend the pipeline:

| Quantity | Symmetrization rule |
|---|---|
| LIS, cLIS, ipTM | arithmetic mean of the two directions |
| ipSAE, actifpTM | **max** of the two directions |
| LIA, cLIA | taken from one direction only (each already sums AB + BA) |
| LIR/cLIR sets | chain-preserved union (`lirI ∪ reverse lirJ`) |
| iLIS / iLIA / iLISA | recomputed from the symmetrized components |

Sources: [lis.py](lis.py#L2380-L2424)

## Companion Transforms: PAE Decay and Fitted Logistics

Two nonlinear transforms coexist with the linear ramp. **pDockQ2** (Zhu et al. 2023) continuously downweights each interface contact's pLDDT by a PAE-decay factor **1/(1 + (PAE/d₀)²) with d₀ = 10 Å** — a residue near the interface but poorly aligned contributes less rather than being all-or-nothing. The implementation reproduces the authors' exact calibration constants and, critically, their **averaging order**: PAE-decay values are averaged, pLDDT values are averaged separately, and only then are the two means multiplied — not a per-contact product averaged afterward. Row indices are repeated once per True contact cell, so a residue with more interface contacts contributes proportionally more to the mean, matching the reference `af2_scores` implementation.

```
x            = mean(1/(1+(PAE/10)²)) over contacts × mean(pLDDT over those rows)
pDockQ2_i    = 1.31034849 / (1 + exp(−0.07471577·(x − 84.73262390))) + 0.00501886
```

Sources: [lis.py](lis.py#L2517-L2550), [lis.py](lis.py#L2562-L2564)

**pDockQ** (Bryant, Pozzati & Elofsson 2022) is the harder-edged ancestor: interface membership is a hard cutoff (no PAE decay), and the score is a logistic on `x = avg_interface_pLDDT · log10(N)`:

```
pDockQ = 0.724 / (1 + exp(−0.052·(x − 152.611))) + 0.018
```

where N is the **count of contact pairs** (cells in the boolean block), not the count of unique interface residues — the code warns explicitly that passing a residue count or the LIA/cLIA double-counted sum *"silently produces a pDockQ/LIpDockQ pair that isn't on the same scale."* The same formula is reused for **LIpDockQ** by feeding it the cLIR-qualifying cell count (`LIpDockQN`) instead of the geometric one — the same relationship cLIS has to LIS, applied to pDockQ.

Sources: [lis.py](lis.py#L2490-L2514), [lis.py](lis.py#L2615-L2624)

Two further PAE-based companions complete the set. **ipSAE** is computed per chain pair from raw PAE submatrices via `calc_ipsae(pae, si, ei, sj, ej, 10)`, consuming the 15 Å distance matrix built earlier for its geometry; **actifpTM** via `calc_actifptm(pae, contact, n_use, si, ei, sj, ej)` restricts a pTM-style computation to contact-map positions. When a platform ships no per-chain-pair ipTM (Boltz2, AlphaPulldown, generic layouts), a fallback derives the chain-pair ipTM matrix directly from the PAE (`calc_pae_chain_pair_iptm`) for 3+-chain complexes — documented as underbiased by ~0.01–0.07 versus ground truth but ranking-preserving.

Sources: [lis.py](lis.py#L2167-L2172), [lis.py](lis.py#L2178-L2185), [lis.py](lis.py#L2320-L2330)

## Computational Cost Profile

The design concentrates all O(N²) work in four per-model allocations: the raw PAE (N×N, from `extract_pae`), the transformed map (N×N, one pass), the Cb distance/contact computation (pdist/squareform), and the ipSAE distance matrix (cdist). Memory is therefore Θ(N²) in token count per model; everything in the chain-pair loop is block slicing and masked reductions over already-computed matrices. For a complex with C chains, the loop visits C(C−1) ordered pairs — 2× the reported pairs — because directional metrics (LIS, pDockQ2_i/j, per-chain ipTM lookups) must be evaluated per direction before symmetrization.

Sources: [lis.py](lis.py#L1083-L1099), [lis.py](lis.py#L2153-L2172), [lis.py](lis.py#L2195-L2198)

`extract_pae` itself is the format-absorption layer that makes the math uniform downstream: it normalizes `.npy` (Chai-1, taking `arr[0]` if 3-D), `.npz` (Boltz/Chai-1, `pae` key or first ≥2-D array), gated `.pkl` (AF2/Multimer result pickles, `--allow-pickle` only), and a JSON key cascade (`pae` → AlphaFold-DB list-of-dict → `predicted_aligned_error` → `pae_matrix` → Tamarind/OpenFold3 `pde` → Protenix-v2 `token_pair_pae`), including flat-array payloads reshaped via √len when square. Every variant lands as the same float32 N×N array the transform expects.

Sources: [lis.py](lis.py#L1083-L1223)

## Where This Sits in the Pipeline

The math on this page is the midpoint of the computation chain: upstream, [Structure Parsing: PDB and mmCIF Coordinates](13-structure-parsing-pdb-and-mmcif-coordinates) and [PAE-Coordinate Token Alignment](14-pae-coordinate-token-alignment) guarantee the two matrices are index-aligned; downstream, the geometric means feed [LIS and LIA: Original Dual-Metric Framework](6-lis-and-lia-original-dual-metric-framework) and [iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean), while the logistic companions are interpreted in [Companion Metrics: ipSAE and actifpTM](8-companion-metrics-ipsae-and-actifptm) and serialized in [CSV Output Column Reference](17-csv-output-column-reference). For validation of the transform behavior against real AF3 outputs, see [Testing with AF3 Fixtures](19-testing-with-af3-fixtures).
