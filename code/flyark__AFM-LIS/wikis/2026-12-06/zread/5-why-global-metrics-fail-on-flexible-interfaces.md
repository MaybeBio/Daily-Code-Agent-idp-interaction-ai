

This page explains the core motivating problem of the AFM-LIS project: the failure mode of whole-complex confidence metrics — **ipTM**, **pTM**, and **pDockQ** — when scoring protein-protein interactions mediated by flexible regions such as SLiMs (Short Linear Motifs) and intrinsically disordered regions (IDRs). We trace the failure to its mathematical root (averaging evidence over all residue pairs), show how the failure is amplified in higher-order complexes, and sketch how the local, contact-restricted LIS family solves it. Verification here is code-level: every claim is anchored in `lis.py` and the repository README.

![Figure1_FlyPredictome](<https://github.com/flyark/AFM-LIS>/blob/main/Figure1_FlyPredictome.svg?raw=true)

## What Global Metrics Actually Measure

To understand the failure, first be precise about what a "global" score aggregates. **ipTM** (interface predicted TM-score, Evans et al., 2021) is a whole-complex number derived from the PAE matrix: in the AlphaFold formulation mirrored by this codebase, the score applies a TM-style transform `1/(1+(PAE/d0)²)` to inter-chain PAE values and aggregates them — the per-chain-pair variant is documented in the code as "for each residue i in chain_a ∪ chain_b compute row average of TM-score over the OPPOSITE chain only; iPTM = max row" with `d0 = 1.24·(max(N, 19) − 15)^(1/3) − 1.8` [lis.py](lis.py#L1915-L1964). **pDockQ** is similarly global in spirit: it is a logistic function of just two pooled quantities — mean pLDDT over interface residues and the count of inter-chain contact pairs (`x = avg_if_plddt * log10(n_if_contacts)`), with calibrated constants `0.724, 0.052, 152.611, 0.018` [lis.py](lis.py#L2490-L2514). In both cases, one number summarizes evidence pooled across the *entire* interface, with no mechanism to isolate a small, confident binding site from its uncertain surroundings.

The README states the consequence directly: "Standard AlphaFold metrics (like ipTM) often fail on flexible interactions because non-interacting disordered regions can 'dilute' the global score" [README.md](README.md#L25-L34). The LIS framework exists precisely because global confidence misses transient and flexible interactions involving SLiMs or IDRs [README.md](README.md#L1-L9).

## The Anatomy of Dilution

Consider the canonical failing case: a short, rigid SLiM binding into a groove on a folded partner, with both chains carrying long disordered tails. The PAE matrix contains a small pocket of strongly confident inter-chain cells (low PAE) at the binding site, surrounded by a vast ocean of near-uniform uncertainty (PAE near the 31 Å ceiling) for the disordered regions, which can occupy many alternative relative placements. Because ipTM averages the TM-transformed PAE over *all* inter-chain residue pairs, the hundreds of uncertain tail-tail cells drown out the dozens of confident binding-site cells. The signal is present in the data — it is the *aggregation function* that destroys it. A global metric cannot distinguish "a small interface predicted with high confidence" from "no interface at all," which is exactly the distinction that matters for transient PPI discovery.

This is not a hypothetical failure mode; the repository documents experimentally-verified positive PPIs that exhibit exactly this signature — decent LIS and LIA but **low ipTM** [README.md](README.md#L32-L34), and the same pattern holds for the newer iLIS metric [README.md](README.md#L51-L53). The README's schematic of the iLIS calculation and benchmark (Figure 1 of the FlyPredictome paper) visualizes how the local LIA map, filtered by direct contacts, recovers these positives [README.md](README.md#L12-L21).

## Failure Amplifier #1: Higher-Order Complexes

Averaging hurts twice in complexes with three or more chains. A single global ipTM scalar must summarize *every* chain pair simultaneously, so the score reported for pair (A, B) is contaminated by evidence (or its absence) from pairs (A, C) and (B, C). The `lis.py` implementation comments on this explicitly when deciding whether to use the platform's global ipTM: "For 2-chain complexes per-pair == global so we skip; for 3+ chains the global value is misleading on every row" [lis.py](lis.py#L2174-L2185). The code's remedy is to replace the scalar with a per-chain-pair ipTM matrix — read from AF3/OpenFold3 `chainPairIptm` when available [lis.py](lis.py#L2304-L2318), or reconstructed from the PAE matrix via `calc_pae_chain_pair_iptm` when the platform only ships a global scalar (Boltz2, AlphaPulldown, generic outputs), accepting a known, small Jensen's-inequality underbias (mean −0.01 to −0.03, max |Δ| ≈ 0.06 versus AF3 ground truth) because it is "ranking-preserving and useful for screening" [lis.py](lis.py#L1915-L1929).

> [!TIP]
> The misleading-global-scalar problem is so acute that `lis.py` never emits the raw global ipTM for a 3+ chain complex when a per-pair value can be computed — the fallback in `calc_pae_chain_pair_iptm` silently substitutes pair-specific scores on every CSV row. This is why the CSV's `ipTM` column is trustworthy for pair-level filtering even on platforms that ship only a global scalar.

## Failure Amplifier #2: Geometry-Only Interface Definitions

pDockQ fails differently: it defines the interface *purely geometrically* (Cβ–Cβ ≤ 8 Å contacts, no PAE at all — the code deliberately keeps its pDockQ interface "deliberately independent of this file's own PAE-gated LIR/cLIR" to match Bryant et al.'s reference implementation) [lis.py](lis.py#L2235-L2241), [lis.py](lis.py#L2490-L2514). A floppy IDR that wraps a partner with poorly-resolved local geometry produces few well-ordered contacts and depressed interface pLDDT, so the pooled `avg_if_plddt × log10(N)` input collapses and the sigmoid returns a low score — even when the PAE matrix contains clear evidence of a specific, confident binding site. The evidence of local PAE confidence that ipTM dilutes and pDockQ's logistic ignores is precisely what the local metrics preserve.

## The Local Alternative: Restrict Evidence to the Confident Interface

The LIS family inverts the aggregation strategy. Instead of averaging over everything, it first *selects* the interface and only then averages — and averages only over the selected cells. The pipeline in `analyze_single_model` operates on the chain-pair sub-block of the PAE matrix (`transformed[si:ei, sj:ej]`), masks cells with PAE ≤ 12 Å, and defines LIS as the mean of the linear transform `1 − PAE/12` over exactly those confident cells [lis.py](lis.py#L2199-L2215), [lis.py](lis.py#L2300). The PAE transform itself is asymmetric and per-direction, so `PAE[i,j]` and `PAE[j,i]` contribute independently before the two directions are averaged in the symmetrization step [lis.py](lis.py#L1901-L1912), [lis.py](lis.py#L2380-L2424). Interface *size* is measured separately as LIA — the count of confident residue pairs across both directions (LIA = `count_AB + count_BA`) [lis.py](lis.py#L2251-L2255), [lis.py](lis.py#L2332-L2333). Because the normalization domain is the confident region itself, a small but sharply-predicted interface scores high no matter how much disordered sequence surrounds it — the dilution problem is eliminated by construction, not by tuning.

```mermaid
flowchart TB
    subgraph G["Global aggregation — one number per complex"]
        PAE["Full N×N PAE matrix"] --> AVG["Average TM-transformed PAE<br/>over ALL inter-chain pairs"]
        AVG --> IPTM["ipTM"]
        GEO["Geometric contacts +<br/>mean interface pLDDT"] --> PDQ["pDockQ (sigmoid of pooled stats)"]
    end
    subgraph L["Local aggregation — one number per chain pair"]
        BLK["Chain-pair PAE block<br/>transformed[si:ei, sj:ej]"] --> MASK["Keep cells: PAE ≤ 12 Å"]
        MASK --> LIS["LIS = mean(1 − PAE/12)<br/>over confident cells only"]
        CM["Contact map: Cβ–Cβ ≤ 8 Å"] --> INT
        MASK --> INT["Confident ∩ Physical contact"]
        INT --> CLIS["cLIS = mean(1 − PAE/12)<br/>over contacting cells"]
        LIS --> GM["iLIS = √(LIS × cLIS)"]
        CLIS --> GM
    end
    IPTM -. disordered tails dilute the average .-> FN["Flexible interface scored FALSE NEGATIVE"]
    PDQ -. floppy geometry collapses pooled stats .-> FN
    GM -. evidence restricted to the interface .-> TP["Same interface scored TRUE POSITIVE"]
```

## The Residual Failure Mode: Confident but Not Contacting

Restricting to the PAE-confident region solves dilution, but introduces LIS's own weakness, documented from the original 2024 framework: LIS "could assign a high score to a few residue pairs that were confidently predicted but physically distant and not in actual contact" [README.md](README.md#L25-L34). A low-PAE cell asserts relative-position confidence, not physical touch — the network can be confident about two segments sitting 20 Å apart. The original framework handled this by pairing LIS with LIA (area as a second gate); the current iLIS metric solves it by intersecting the confident mask with the physical contact map (PAE ≤ 12 Å **AND** Cβ–Cβ ≤ 8 Å) to form cLIS, then combining: `iLIS = √(LIS × cLIS)` [README.md](README.md#L37-L49), [lis.py](lis.py#L2217-L2234), [lis.py](lis.py#L2300-L2302).

> [!TIP]
> The choice of a *geometric* (not arithmetic) mean is the load-bearing detail: if no direct physical contacts are confidently predicted, `cLIS = 0` forces `iLIS = 0`, categorically eliminating the entire class of "PAE-confident but physically distant" false positives — in the code, `ilis_val = math.sqrt(lis_val * clis_val)` inherits this zero-propagation for free [lis.py](lis.py#L2300-L2302).

## Global vs Local Metrics: Side-by-Side

The table below contrasts the metric families as implemented in this repository, to make the trade-offs explicit.

| Metric | Evidence aggregated | Interface definition | Behavior on flexible interfaces |
|--------|--------------------|--------------------|--------------------------------|
| ipTM (global) | Mean TM-transformed PAE over all inter-chain pairs, one scalar | Implicit (all pairs) | Diluted by disordered regions; misleading for every pair in 3+ chain complexes |
| ipTM (per-pair, fallback) | Max row-average of TM transform within one chain pair | Explicit chain pair | Ranking-preserving local alternative when platforms ship only a global scalar |
| pDockQ | Sigmoid of pooled interface pLDDT × log10(contact count) | Pure geometry (Cβ ≤ 8 Å), no PAE | Floppy IDR geometry depresses both inputs; confident local evidence unused |
| LIS | Mean(1 − PAE/12) over PAE-confident cells only | PAE ≤ 12 Å (LIR) | Immune to dilution; but can score distant non-contacting pairs |
| cLIS | Same, restricted to contacting confident cells | PAE ≤ 12 Å ∧ Cβ ≤ 8 Å (cLIR) | Physically grounded; zero when no true contacts |
| iLIS | Geometric mean √(LIS × cLIS) | Broad LIA ∧ contact filter | Robust single metric; hard-zeroes non-contact false positives |
| ipSAE | Max per-residue mean of TM-transformed PAE over confident pairs (`d0res`) | Per-residue confident PAE (< cutoff) | Local, max-based — a single well-predicted residue can anchor the score |
| actifpTM | Contact-weighted per-residue TM transform, max | Binary CB contacts, d0 from full complex | Interface-restricted actual pTM; local max instead of global mean |

Sources: [lis.py](lis.py#L1915-L1964), [lis.py](lis.py#L1971-L2002), [lis.py](lis.py#L2059-L2087), [lis.py](lis.py#L2490-L2514), [lis.py](lis.py#L2199-L2302), [README.md](README.md#L190-L215)

## Practical Consequences for Screening

The failure mode dictates the operating thresholds. Because positives with flexible regions routinely present *low ipTM* alongside usable local scores, global-only filters would discard them; the validated cutoffs instead operate on the local family — **iLIS ≥ 0.223** for the recommended single-metric framework, or the original dual gate (Best LIS ≥ 0.203 AND Best LIA ≥ 3432, or Average LIS ≥ 0.073 AND Average LIA ≥ 1610), all derived from large-scale yeast, fly, and human Y2H reference sets [README.md](README.md#L56-L76). Every metric lands as one row per model per chain pair in the CSV output — never pooled across partners — which is what makes pair-level filtering with these thresholds sound even in higher-order complexes [lis.py](lis.py#L65-L72), [lis.py](lis.py#L2104-L2110).

## Where This Leads

Understanding *why* averaging fails explains the entire architecture of the LIS ecosystem: the PAE-transform and contact-map math behind the local restriction is developed in [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math); the original two-metric system is detailed in [LIS and LIA: Original Dual-Metric Framework](6-lis-and-lia-original-dual-metric-framework); the single-metric successor in [iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean); and the other interface-restricted companions (ipSAE, actifpTM) in [Companion Metrics: ipSAE and actifpTM](8-companion-metrics-ipsae-and-actifptm). For the practical side — turning these scores into accept/reject decisions — continue with [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds).
