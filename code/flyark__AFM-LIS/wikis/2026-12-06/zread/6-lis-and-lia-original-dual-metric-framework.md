

This page explains the two metrics that started it all: **LIS (Local Interaction Score)** and **LIA (Local Interaction Area)**. Together they form the original 2024 dual-metric system for judging protein-protein interactions predicted by AlphaFold-family models. LIS answers *"how confident is the predicted interface?"* while LIA answers *"how large is it?"* — and the framework's decision rule requires a positive answer to both questions. Everything here is grounded in the production implementation in `lis.py`, with the notebook-era reference implementation in `lis_analysis_colabfold.py` shown alongside.

Sources: [README.md](README.md#L7-L9), [lis.py](lis.py#L1901-L1912), [lis_analysis_colabfold.py](lis_analysis_colabfold.py#L120-L133)

## Why One Number Was Not Enough

Global AlphaFold metrics such as ipTM summarize an entire complex, so a confidently predicted binding core can be diluted by disordered or non-interacting regions elsewhere in the chain. LIS was designed to fix exactly this by looking only at the confidently predicted interface region. But LIS alone introduced its own failure mode: a handful of residue pairs can be confidently *placed* by the model yet remain physically far apart — a high score over a phantom interface. The 2024 solution was to keep LIS as the confidence readout and pair it with LIA, a raw measure of interface size, so that a "confident but tiny" or "confident but non-contacting" prediction fails at least one axis.

Sources: [README.md](README.md#L26-L34)

```mermaid
flowchart LR
    subgraph INPUTS["Per-model inputs"]
        PAE["PAE matrix<br/>(asymmetric NxN)"]
        PAE2["PAE transpose<br/>(opposite direction)"]
    end
    subgraph TRANSFORM["PAE transform (cutoff = 12 Å)"]
        T["conf(i,j) = 1 − PAE/12<br/>if PAE ≤ 12, else 0"]
    end
    subgraph CHAINPAIR["Chain-pair block M(A,B)"]
        BLK["rows = chain A tokens<br/>cols = chain B tokens"]
    end
    subgraph DUAL["The dual readout"]
        LIS["LIS = mean(conf) over<br/>confident cells → confidence"]
        LIA["LIA = count(PAE ≤ 12) in M(A,B)<br/>+ count(PAE ≤ 12) in M(B,A) → area"]
    end
    PAE --> T --> BLK
    PAE2 --> LIA
    BLK --> LIS
    BLK --> LIA
```

## The Interface Region: The LIA Map

Both metrics are defined over the same object: the **LIA map**. Take the raw PAE matrix and zero out (or transform) every cell where PAE exceeds the cutoff — **12 Å by default**. What remains is a binary region marking "residue pairs the model aligns confidently." In the ColabFold reference script this is explicit: `lia_map = (transformed_pae > 0).astype(int)`, where the transformed value is `1 − PAE/cutoff` for PAE below the cutoff and 0 elsewhere. In the production `lis.py` CLI, the same region is derived directly from the PAE: cells with `PAE ≤ pae_cutoff` (defaults `--pae-cutoff 12`, `--cb-cutoff 8`).

Sources: [lis_analysis_colabfold.py](lis_analysis_colabfold.py#L67-L74), [lis_analysis_colabfold.py](lis_analysis_colabfold.py#L175-L181), [lis.py](lis.py#L19-L20), [lis.py](lis.py#L2202-L2206)

> [!TIP]
> The confident-region mask comes from the **raw PAE**, not from `transformed > 0`. A cell with PAE exactly at the cutoff scores 0 but still counts as part of the interface — `lis.py` comments on this boundary deliberately: the mask is `pae <= pae_cutoff`. Older notebook code used strict `< cutoff`, so boundary cells can shift counts by a few cells between implementations.

## LIS: The Confidence Axis

For a chain pair (A, B), LIS is the **mean transformed confidence over the confident cells** of the interface block. First, each PAE cell is converted to a per-direction confidence score `1 − PAE/12` (0 outside the cutoff); the PAE matrix is asymmetric, so PAE[i,j] and PAE[j,i] are transformed independently. Then, inside the chain-pair block (`transformed[si:ei, sj:ej]`), the implementation sums the transformed values over confident cells and divides by the number of such cells:

```
LIS(A,B) = Σ conf(i,j) over cells with PAE ≤ 12  /  |{cells with PAE ≤ 12}|
```

The ColabFold reference expresses the same idea as "mean of non-zero values in the submatrix" (`calculate_mean_lis`). LIS therefore ranges from 0 to 1: it is 1 when every confident cell sits at PAE ≈ 0, and decays as the aligned error grows toward the cutoff.

Sources: [lis.py](lis.py#L1901-L1912), [lis.py](lis.py#L2202-L2209), [lis.py](lis.py#L2300-L2302), [lis_analysis_colabfold.py](lis_analysis_colabfold.py#L99-L115)

## LIA: The Area Axis

LIA is simply the **size of the LIA map for that chain pair** — the count of confident residue-pair cells. The production implementation counts confident cells in *both* PAE directions and adds them:

```
LIA(A,B) = |{(i∈A, j∈B) : PAE_ij ≤ 12}|  +  |{(i∈B, j∈A) : PAE_ji ≤ 12}|
```

Because it is a count of PAE-matrix cells (not residues), LIA scales roughly with the square of interface size — which is why the original thresholds are large integers (thousands) rather than 0–1 fractions. The reference script computes the same quantity per direction and later averages the symmetric `(A,B)`/`(B,A)` rows during its group-by step.

Sources: [lis.py](lis.py#L2251-L2255), [lis.py](lis.py#L2332-L2333), [lis_analysis_colabfold.py](lis_analysis_colabfold.py#L196-L203), [lis_analysis_colabfold.py](lis_analysis_colabfold.py#L249-L259)

> [!TIP]
> The double-direction sum is intentional: a cell confident only in one PAE direction still counts, so LIA is lenient by design. The code comments warn that downstream `cLIA` inherits this "double-counting" scale — do not compare LIA against pDockQ-style *pair* counts, which count each cell once.

## Directionality and Symmetrization

Because PAE is asymmetric, every chain pair is evaluated twice — as (A→B) and (B→A) — and the two views are merged into one CSV row per unordered pair. The merge rules differ per metric, and understanding them prevents subtle misreadings of the output:

| Aspect | LIS | LIA |
|---|---|---|
| Per-direction value | Mean confidence over that direction's confident cells | Count of that direction's confident cells |
| Merge across (A,B)/(B,A) | Arithmetic mean of the two directions | Taken once from a single direction — it already sums both AB and BA counts |
| Rationale | PAE asymmetry makes the two means genuinely different | Both directional counts already live in one number |

Sources: [lis.py](lis.py#L2380-L2424), [lis.py](lis.py#L2395), [lis.py](lis.py#L2400-L2402), [lis_analysis_colabfold.py](lis_analysis_colabfold.py#L241-L259)

## Reading the Two Numbers Together

The original framework's decision rule exploits the orthogonality of the axes. A true but flexible interaction (e.g., via SLiMs or IDRs) typically shows a *decent LIS with modest LIA and a low ipTM* — precisely the regime where global metrics fail. A false positive tends to fail one axis: a phantom interface has high LIS but tiny LIA; a diffuse weak groove may have large LIA but low LIS.

The validated thresholds from the 2024 reference sets (fly, Tang et al. 2023; human, Braun et al. 2009) combine both axes:

| Strategy | LIS criterion | LIA criterion |
|---|---|---|
| Best-ranked model | Best LIS ≥ 0.203 **AND** | Best LIA ≥ 3432 |
| Average over models | Average LIS ≥ 0.073 **AND** | Average LIA ≥ 1610 |

A positive PPI is suggested if *either* row is satisfied. The CSV produced by `lis.py` carries both metrics per chain pair — columns `LIS` and `LIA` (plus their contact-filtered siblings `cLIS`, `cLIA`, and the integrated `iLIS`, `iLIA`, `iLISA`) — so both strategies can be evaluated from one run.

Sources: [README.md](README.md#L68-L76), [lis.py](lis.py#L65-L72), [lis.py](lis.py#L2344-L2357)

## Where the Framework Goes Next

The dual-metric rule worked, but it forced you to read two numbers per pair. Its successor compresses the same idea into one score: **iLIS = √(LIS × cLIS)**, where cLIS is LIS recomputed only over residue pairs in *direct physical contact* (PAE ≤ 12 Å **and** Cβ–Cβ ≤ 8 Å). The geometric mean forces iLIS to zero when no real contacts exist, eliminating the phantom-interface failure mode without a second threshold. That contact-filtered machinery is documented on the next page.

| | LIS + LIA (2024) | iLIS (2026) |
|---|---|---|
| Readout | Two numbers, joint threshold | Single score, single threshold (≥ 0.223) |
| Contact awareness | Implicit (via LIA size) | Explicit (cLIS filter inside the formula) |
| Failure mode covered | Confident-but-distant pairs caught by LIA | Same, but zeroed automatically by the geometric mean |

To continue: learn how contact filtering changes the math in [iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean); see the motivation in terms of disorder-dilution in [Why Global Metrics Fail on Flexible Interfaces](5-why-global-metrics-fail-on-flexible-interfaces); for practical cutoff tables, see [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds); for the raw math of the transform and contact maps, see [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math).
