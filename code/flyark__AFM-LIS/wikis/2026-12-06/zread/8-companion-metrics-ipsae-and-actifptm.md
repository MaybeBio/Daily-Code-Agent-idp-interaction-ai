

Beyond its own LIS/iLIS framework, `lis.py` computes two published, interface-aware companion metrics on every chain pair: **ipSAE** (Dunbrack et al., 2025) and **actifpTM** (Varga & Ovchinnikov, 2025). They occupy CSV columns 9–10, immediately after the iLIS block and before LIS — a deliberate schema position that frames them as third-party reference points against which the LIS family can be cross-benchmarked in the same row. This page explains their mathematics, their asymmetry-handling semantics (which differ from the LIS family), and the exact integration mechanics inside the per-pair scoring loop. Prerequisite context: the PAE transform and contact map machinery they reuse is covered in [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math), and the motivation for interface-local scoring over global ipTM in [Why Global Metrics Fail on Flexible Interfaces](5-why-global-metrics-fail-on-flexible-interfaces).

Sources: [lis.py](lis.py#L65-L72), [README.md](README.md#L190-L215)

## Where They Sit in the Output Schema

The CSV header declares `ipSAE` and `actifpTM` as first-class columns, and the README identifies ipSAE as the "interaction prediction Score from Aligned Errors ([Dunbrack, 2025](https://www.biorxiv.org/content/10.1101/2025.02.10.637595))". Both metrics are computed **per chain pair**, not pooled per chain — a design decision the codebase states explicitly as a house convention: every metric in the file (LIS, ipSAE, actifpTM, pDockQ/LIpDockQ) is reported per-pair rather than per-chain-pooled, so multi-chain complexes get one row per chain pair with each row's companion scores describing only that pair.

| Column | Family | Origin | Primary input | Geometry involved |
|--------|--------|--------|---------------|-------------------|
| `ipSAE` | Companion (external) | Dunbrack d0res, 2025 | PAE block only | None — PAE cutoff only, no distance filter |
| `actifpTM` | Companion (external) | Varga & Ovchinnikov, 2025 | PAE block + Cβ contact map | Cβ–Cβ distance cutoff (shared `--cb-cutoff`) |
| `ipTM` | Global baseline | Evans et al., 2021 (caller-supplied or PAE fallback) | `chainPairIptm` / global scalar / PAE | None |
| `LIS`/`cLIS`/`iLIS` | LIS family (native) | Kim et al., 2024/2026 | Transformed PAE + contact map | PAE ≤ 12 Å, Cβ ≤ 8 Å |

Sources: [lis.py](lis.py#L65-L72), [README.md](README.md#L200), [lis.py](lis.py#L2539-L2542)

## ipSAE: The Dunbrack d0res Implementation

`calc_ipsae` implements the **d0res** variant of ipSAE: for each residue *r* in chain *i*, every partner residue *s* whose PAE from *r*→*s* is strictly below a cutoff contributes a TM-score-like term `1/(1 + PAE²/d0²)`; the residue's score is the mean over those contributing terms, and the pair's directional ipSAE is the **maximum over residues**. The critical divergence from the LIS family is twofold. First, the mask is a **strict** `PAE < cutoff` — the LIS family uses `<=`, and the docstring flags this asymmetry deliberately to match Dunbrack's own `ipsae.py`. Second, `d0` is **per-residue**, derived from that residue's own count of confident partner contacts: `d0 = max(1.0, 1.24·(max(count, 27) − 15)^⅓ − 1.8)`, clamped to at least 1.0 and with the count floored at 27 so short contact lists don't collapse `d0`. Residues with zero qualifying partners are excluded, and a fully unqualified direction scores 0.0. The final value is the max of the two directional scores (i→j vs j→i).

```mermaid
flowchart TD
    A["PAE block (rows=chain i residues, cols=chain j residues)"] --> B["mask: PAE &lt; 10 (strict, hardcoded at call site)"]
    B --> C["good_counts = confident partners per residue"]
    C --> D["d0 per residue = max(1, 1.24*(max(count,27)-15)^(1/3) - 1.8)"]
    D --> E["TM terms: 1/(1 + PAE^2/d0^2), masked cells -> 0"]
    E --> F["per-residue mean over confident cells"]
    F --> G["directional ipSAE = max over residues"]
    G --> H["pair ipSAE = max(i->j, j->i)"]
```

A subtle but consequential integration detail: the call site passes a **hardcoded cutoff of 10**, not the CLI's `--pae-cutoff` (default 12). This decoupling means ipSAE's interface definition is frozen to Dunbrack's calibration regardless of how the user loosens or tightens the LIS family's PAE gate — the two metric families can therefore disagree about what "confident" means without either being wrong.

Sources: [lis.py](lis.py#L1967-L2002), [lis.py](lis.py#L2320-L2324)

A second variant, `calc_ipsae_d0chn`, implements Dunbrack's **d0chn** alternative: `d0` scales with the summed chain-pair length (`max(len_i + len_j, 27)`) instead of per-residue contact counts, and every out-of-bounds PAE lookup defaults to 31.0 Å (effectively never passing the cutoff). It shares the per-residue mean → max-over-residues → max-over-directions aggregation but is not invoked by the production pair loop, which calls `calc_ipsae` only — it ships as the alternate Dunbrack formulation available to anyone importing the module.

Sources: [lis.py](lis.py#L2005-L2051), [lis.py](lis.py#L2320-L2322)

## actifpTM: The Varga & Ovchinnikov PAE Approximation

`calc_actifptm` approximates the **actual interface pTM** — the ipTM that would be computed if only real interface residues existed — from a PAE matrix plus the binary Cβ contact map, explicitly *without* distogram logits (which the original method uses but generic prediction outputs don't ship). Its structure mirrors ipSAE's aggregation skeleton with two decisive input differences. The `d0` is **global, not per-residue**: computed once from the full complex length, clipped to a minimum of 19 residues (`d0 = 1.24·(max(N, 19) − 15)^⅓ − 1.8`), matching the official implementation's convention. And the weighting is **geometric**: only cells where the Cβ–Cβ contact map fires contribute TM terms `1/(1 + PAE²/d0²)`, each residue's score is its sum of TM terms divided by its own contact count, and the directional score is the max over residues that have **at least one contact**. A direction with no contacting residues scores 0.0.

```mermaid
flowchart TD
    A["Cβ contact block (from shared contact map, --cb-cutoff)"] --> B["weight_sums = contacts per residue"]
    B --> C{"any residue with &gt;0 contacts?"}
    C -- "no" --> Z["direction scores 0.0"]
    C -- "yes" --> D["d0 = 1.24*(max(N_complex,19)-15)^(1/3) - 1.8 (global, once)"]
    D --> E["TM terms on contacting cells: 1/(1 + PAE^2/d0^2)"]
    E --> F["per-residue: sum(T)/contact_count"]
    F --> G["directional actifpTM = max over contacting residues"]
    G --> H["pair actifpTM = max(i->j, j->i)"]
```

Because actifpTM consumes the **shared** contact map produced by `compute_contact_map` under the user's `--cb-cutoff` (unlike ipSAE's purely PAE-based, cutoff-frozen interface), actifpTM's interface sensitivity is coupled to CLI configuration while ipSAE's is not — a distinction that matters when reproducing published thresholds.

Sources: [lis.py](lis.py#L2054-L2087), [lis.py](lis.py#L2156-L2158)

## Directionality and Symmetrization: max vs mean

The most architecturally significant design choice is how these metrics survive the per-direction → per-pair collapse. `analyze_single_model` computes every metric for both orderings (i,j) and (j,i) — PAE is inherently asymmetric — then merges them in the symmetrization pass. Here the LIS family and the companion metrics **deliberately part ways**: `LIS`, `cLIS`, and `ipTM` are combined by **arithmetic mean** (they are interface-wide averages, so both directions describe the same interface and averaging removes directional noise), while `ipSAE` and `actifpTM` are combined by **max** (lines 2398–2399). The max is semantically consistent with each metric's internal aggregation — both are already max-statistics over residues within a direction — so taking the max across directions preserves the "best-anchored residue" interpretation end-to-end. Averaging a max-statistic would fabricate a value that no single residue actually achieves, silently changing the metric's calibration relative to its published thresholds. Note that when only one direction exists in `pairs` (no reverse counterpart), the value passes through unchanged via the `val_copy` path, so the max-collapse only applies where two genuine directional measurements exist.

```mermaid
flowchart LR
    subgraph PerDirection["Per-direction loop: (i,j) and (j,i)"]
        LJ["LIS / cLIS (averaged transform)"] --> M1["pairs dict"]
        II["ipSAE (max over residues, dir)"] --> M1
        AA["actifpTM (max over residues, dir)"] --> M1
    end
    M1 --> S{"reverse direction exists?"}
    S -- "yes" --> AVG["LIS, cLIS, ipTM: arithmetic mean"]
    S -- "yes" --> MAX["ipSAE, actifpTM: max"]
    S -- "no" --> PASS["pass through unchanged"]
    AVG --> OUT["one symmetric CSV row per chain pair"]
    MAX --> OUT
    PASS --> OUT
```

Sources: [lis.py](lis.py#L2191-L2196), [lis.py](lis.py#L2380-L2430)

> [!TIP]
> When comparing your CSV's ipSAE/actifpTM against numbers computed with the authors' original standalone scripts, remember the asymmetry collapse: this pipeline reports max(i→j, j→i) per pair, whereas a per-direction run would give you two smaller values. A mismatch here is a semantics difference, not a bug.

## Integration Mechanics, Failure Modes, and Edge Cases

Both companion calls are individually wrapped in `try/except` that degrades to **0.0** rather than aborting the model — consistent with the pipeline's "one bad value never kills a batch" philosophy (see [Parallel Processing and Resumable Output](12-parallel-processing-and-resumable-output)). Upstream, the PAE matrix is sanitized once before analysis with `np.nan_to_num(pae, nan=31.0)`: since 31 Å exceeds both the strict 10 Å ipSAE cutoff and any plausible actifpTM contact filter, NaN cells are silently excluded from both metrics rather than poisoning them. Row emission writes both at 4-decimal precision, with `actifpTM` defaulting to 0 when absent from the pair dict. One archaeological detail: the pair loop precomputes a full `cdist` distance matrix annotated "Distance matrix for ipSAE (15Å cutoff)", but the shipped `calc_ipsae` signature accepts no distance input and its docstring states "No distance filter" — the active scoring path is PAE-cutoff-only, and the matrix is a vestige of an earlier distance-filtered variant. Do not assume 15 Å geometry filtering is in effect for the ipSAE column.

| Behavior | ipSAE | actifpTM |
|----------|-------|----------|
| PAE mask comparison | Strict `<` (Dunbrack convention) | Contact map gates membership; PAE enters continuously via TM transform |
| PAE cutoff at call site | Hardcoded 10 Å (independent of `--pae-cutoff`) | No PAE cutoff — all contacting cells contribute |
| Geometry dependence | None | Shared contact map → follows `--cb-cutoff` |
| d0 basis | Per-residue confident-contact count (floor 27) | Full complex length (floor 19), computed once |
| Exception fallback | 0.0 | 0.0 (and 0.0 default at CSV write) |
| Cross-direction merge | max | max |
| CSV precision | `%.4f` | `%.4f` |

Sources: [lis.py](lis.py#L2320-L2330), [lis.py](lis.py#L2739), [lis.py](lis.py#L2630-L2634), [lis.py](lis.py#L2167-L2172)

> [!TIP]
> ipSAE's hardcoded 10 Å cutoff and actifpTM's `--cb-cutoff` dependence mean the same complex can shift between the two companion metrics when you re-run with different CLI flags — ipSAE stays fixed, actifpTM moves. Use this asymmetry diagnostically: if ipSAE is stable but actifpTM collapses under a tighter `--cb-cutoff`, the predicted interface is PAE-confident but geometrically diffuse.

## Reading Them Alongside the LIS Family

Conceptually, the three families answer escalating questions about the same pair: **ipTM** asks "how confident is the whole complex's mutual alignment" (dilutable by flexible appendages — see [Why Global Metrics Fail on Flexible Interfaces](5-why-global-metrics-fail-on-flexible-interfaces)); **ipSAE/actifpTM** ask "how confident is the best-anchored residue's view of the partner" (interface-aware but geometry-blind, or geometry-gated in actifpTM's case); **iLIS** asks "is the broad confident interface also a physical contact interface, everywhere" (a geometric-mean gate — see [iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean)). A high ipSAE with a near-zero iLIS is the signature of a sparse, contact-free high-confidence pairing — exactly the false-positive class iLIS was built to eliminate, and precisely the situation where the companion columns earn their place in the row.

| Scenario | ipTM | ipSAE / actifpTM | iLIS | Interpretation |
|----------|------|------------------|------|----------------|
| Compact, rigid, well-ordered interface | High | High | High | Confident consensus across all families |
| Flexible/IDR-mediated interface | Low | Moderate–High | Moderate | Companion metrics rescue what global ipTM dilutes |
| Confident but non-contacting pairs | Any | High (ipSAE) / Low (actifpTM, if Cβ far) | ≈ 0 | iLIS's contact gate fires; ipSAE alone would mislead |
| No coherent interface | Low | ≈ 0 | 0 | Consistent rejection |

For threshold interpretation of the LIS-side columns, continue to [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds); for the full column-by-column CSV schema including these two, see [CSV Output Column Reference](17-csv-output-column-reference); for the transform and contact-map primitives both companions reuse, see [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math).
