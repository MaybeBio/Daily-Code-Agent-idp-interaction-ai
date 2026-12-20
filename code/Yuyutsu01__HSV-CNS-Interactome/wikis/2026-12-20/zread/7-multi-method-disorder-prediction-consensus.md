

This page documents the Phase 1 disorder prediction engine — the analytical foundation on which every downstream stage of the HSV-CNS Interactome pipeline rests. Because Short Linear Motif (SLiM) discovery depends on motility-prone, solvent-exposed regions, the pipeline must first decide, **per residue**, which segments of 11 HSV-1 proteins (3 neurovirulence targets, 8 negative controls) are intrinsically disordered. Rather than trusting a single predictor, the codebase implements a **multi-method voting consensus** that triangulates three independent physical rationales: energy estimation, sequence composition, and structural confidence.

Sources: [disorder_prediction.py](phase1/disorder_prediction.py#L1-L9), [phase1_complete.py](phase1/phase1_complete.py#L1-L6)

## Architectural Position in the Pipeline

Disorder prediction sits at the junction between dataset construction and motif discovery. Its outputs — per-residue binary consensus labels plus contiguous IDR boundaries — are consumed by the SLiM discovery engine (Phase 2) for motif exposure filtering and by the structural context stage (Phase 3) for accessibility estimation. The consensus architecture follows a classic ensemble pattern: three predictors with orthogonal failure modes each vote independently, and a majority rule collapses their disagreement into a single robust label.

```mermaid
flowchart LR
    subgraph Inputs["Sequence Inputs"]
        FASTA["FASTA files<br/>sequences/targets + controls"]
        IUPRED["Curated IUPred3 scores<br/>iupred3_data/*.txt"]
    end

    subgraph Methods["Three Orthogonal Predictors"]
        M1["Method 1<br/>IUPred3 energy<br/>threshold > 0.5"]
        M2["Method 2<br/>Composition scale<br/>threshold > 0.5"]
        M3["Method 3<br/>pLDDT / Complexity<br/>threshold < 50 or > 0.5"]
    end

    subgraph Consensus["Aggregation Layer"]
        VOTE["Majority vote<br/>≥ 2/3 agree"]
        IDR["IDR extraction<br/>runs ≥ 20 aa"]
        TIER["Confidence tiers<br/>per residue"]
    end

    subgraph Outputs["Artifacts"]
        CSV["per_residue.csv"]
        JSON["disorder_summary.json"]
        ANN["annotation matrix"]
    end

    FASTA --> M1
    FASTA --> M2
    FASTA --> M3
    IUPRED --> M1
    M1 --> VOTE
    M2 --> VOTE
    M3 --> VOTE
    VOTE --> IDR --> TIER
    TIER --> CSV
    TIER --> JSON
    TIER --> ANN
```

Sources: [disorder_prediction.py](phase1/disorder_prediction.py#L138-L154), [phase1_complete.py](phase1/phase1_complete.py#L217-L242), [integrate_iupred3.py](phase1/integrate_iupred3.py#L139-L147)

## The Evolution of the Method Stack

A critical reading insight: this pipeline was not written once — it iterated through three documented generations, each visible in the repository as a separate script with progressively different method compositions. The final production consensus (in `phase1_complete.py`) combines curated IUPred3 scores, a Dunker-scale composition predictor, and a sequence-complexity predictor into a three-method vote, while the earlier `disorder_v2.py` used a locally-implemented IUPred-like energy model plus ESMFold pLDDT.

| Iteration | Script | Method 1 | Method 2 | Method 3 | Consensus Rule | Signature Output |
|---|---|---|---|---|---|---|
| v1 | `disorder_prediction.py` | IUPred3 REST API | TOP-IDP composition | AlphaFold2 pLDDT (B-factor) | ≥ 2/3; fallback to 2/2 if AF2 missing | `disorder_summary.json` |
| v2 | `disorder_v2.py` | Local IUPred-like energy | TOP-IDP composition | ESMFold pLDDT (chunked) | ≥ 2/3 | `disorder_summary_v2.json` + tiers |
| v3/final | `integrate_iupred3.py` + `phase1_complete.py` | Curated IUPred3 (offline) | TOP-IDP composition (v3) / Dunker scale (final) | Sequence complexity (Shannon entropy) | v3: strict 2/2; final: ≥ 2/3 | `disorder_summary_v3.json` + annotation matrix |

Sources: [disorder_prediction.py](phase1/disorder_prediction.py#L32-L224), [disorder_v2.py](phase1/disorder_v2.py#L1-L10), [integrate_iupred3.py](phase1/integrate_iupred3.py#L1-L4), [phase1_complete.py](phase1/phase1_complete.py#L173-L210)

> [!TIP]
> The v3 consensus in `integrate_iupred3.py` is deliberately **stricter** than the v1/v2 rule: it requires *both* surviving methods to agree (2/2 AND logic) rather than a 2-of-3 majority, because only two methods (real IUPred3 + composition) remained. The final `phase1_complete.py` restores the 3-method ≥2/3 vote by substituting the retired pLDDT proxy with the sequence-complexity predictor.

## The Three Prediction Methods

### Method 1: IUPred3 Energy Estimation

The authoritative predictor in the stack is IUPred3, which estimates disorder from the physical principle that disordered regions cannot form enough stabilizing pairwise interactions. The pipeline obtains these scores through a resilient multi-channel retrieval strategy: first a direct POST to the IUPred3 CGI endpoint with `iupred_type: "long"` and `anchor_type: "anchor2"` ([disorder_prediction.py](phase1/disorder_prediction.py#L32-L51)), then a fallback GET by accession ([disorder_prediction.py](phase1/disorder_prediction.py#L55-L69)), and ultimately a browser-flow replication that mimics the web interface — POSTing the accession to `/plot`, fetching `/plot_api`, and parsing the embedded Bokeh JSON to extract the x/y curve data ([fetch_iupred3.py](phase1/fetch_iupred3.py#L33-L109)). The final production path reads pre-fetched scores from tab-separated files in `iupred3_data/`, skipping comment lines and parsing `position / residue / score` triplets ([integrate_iupred3.py](phase1/integrate_iupred3.py#L73-L94), [phase1_complete.py](phase1/phase1_complete.py#L132-L148)).

An important variant exists in `disorder_v2.py`: when the API was unavailable, the team implemented a **local IUPred-like energy estimator** combining four windowed features — normalized Kyte-Doolittle hydropathy (weight −0.35), net charge per residue (+0.20), fraction of disorder-promoting residues (+0.30), and normalized Shannon entropy (+0.15) — smoothed with an 11-residue convolution and calibrated via a sigmoid centered at 0.15 ([disorder_v2.py](phase1/disorder_v2.py#L50-L126)).

Sources: [disorder_prediction.py](phase1/disorder_prediction.py#L32-L69), [fetch_iupred3.py](phase1/fetch_iupred3.py#L38-L88), [disorder_v2.py](phase1/disorder_v2.py#L50-L126)

### Method 2: Composition-Based Prediction

The second vote derives from the well-established correlation between amino acid composition and disorder. All iterations use a **21-residue sliding window** averaging a per-residue propensity scale, followed by a sigmoid transform (`1 / (1 + exp(-10·score))`) that maps the raw scale onto a 0–1 probability where the 0.5 decision boundary corresponds to a raw propensity of 0 ([disorder_prediction.py](phase1/disorder_prediction.py#L72-L113), [integrate_iupred3.py](phase1/integrate_iupred3.py#L97-L109)). The scale choice varied across generations: TOP-IDP (Campen et al. 2008) in v1–v3 versus the Dunker et al. disorder-promoting scale in the final consolidated script ([disorder_v2.py](phase1/disorder_v2.py#L34-L39), [phase1_complete.py](phase1/phase1_complete.py#L92-L98)).

### Method 3: Structure-Confidence Proxy

The third vote exploits an inverse relationship: structure predictors assign **low confidence to regions they cannot fold**. Two implementations exist. In v1, AlphaFold2 pLDDT values were extracted from the B-factor column of CA atoms in downloaded PDB models, with disorder declared when pLDDT < 50 ([disorder_prediction.py](phase1/disorder_prediction.py#L116-L135)). In v2, ESMFold was chosen because it accepts arbitrary viral sequences, with a chunking strategy for proteins longer than the ~400-residue API limit — overlapping 50-residue windows, per-chunk prediction, and overlap-region averaging ([disorder_v2.py](phase1/disorder_v2.py#L146-L217)). In the final script, this structural proxy was replaced entirely by a **sequence-complexity predictor** combining low Shannon entropy (×0.3), charged-residue fraction (×0.3), and low mean hydrophobicity (×0.4) per 21-residue window ([phase1_complete.py](phase1/phase1_complete.py#L177-L210)).

### Method Comparison

| Dimension | IUPred3 (energy) | Composition (TOP-IDP/Dunker) | pLDDT proxy / Complexity |
|---|---|---|---|
| Physical rationale | Insufficient pairwise interaction energy | Enrichment of disorder-promoting residues | Structure predictor uncertainty / low sequence complexity |
| Window | Server-side (long disorder) | 21 residues | 21 residues |
| Score direction | Higher = more disordered | Higher = more disordered | **Lower** pLDDT = more disordered |
| Decision threshold | > 0.5 | > 0.5 | < 50 (pLDDT) or > 0.5 (complexity) |
| Failure handling | API fallback → local estimator → curated files | Always available (pure sequence) | Returns `None`; consensus degrades gracefully |

Sources: [disorder_prediction.py](phase1/disorder_prediction.py#L86-L113), [disorder_v2.py](phase1/disorder_v2.py#L111-L124), [phase1_complete.py](phase1/phase1_complete.py#L155-L210)

## The Consensus Decision Logic

The aggregation layer is a per-residue majority vote with an **asymmetric third rule**: while IUPred3 and composition votes fire on scores above 0.5, the pLDDT vote fires on scores *below* 50, reflecting the inverted semantics of structure confidence. A residue is labeled disordered when at least two of three votes fire ([disorder_prediction.py](phase1/disorder_prediction.py#L138-L154), [disorder_v2.py](phase1/disorder_v2.py#L234-L251)). The system degrades gracefully: if pLDDT is unavailable, consensus falls back to requiring both sequence-based methods to agree ([disorder_prediction.py](phase1/disorder_prediction.py#L230-L237)); if a method is entirely absent, the v2 implementation simply omits that vote from the tally ([disorder_v2.py](phase1/disorder_v2.py#L244-L250)).

```mermaid
flowchart TD
    S["Per-residue scores<br/>iupred3, composition, pLDDT/complexity"] --> V1{"iupred3 > 0.5?"}
    S --> V2{"composition > 0.5?"}
    S --> V3{"pLDDT < 50 OR<br/>complexity > 0.5?"}
    V1 -->|yes| C1["vote +1"]
    V2 -->|yes| C2["vote +1"]
    V3 -->|yes| C3["vote +1"]
    C1 --> T{"votes >= 2?"}
    C2 --> T
    C3 --> T
    T -->|yes| D["consensus = 1<br/>(disordered)"]
    T -->|no| O["consensus = 0<br/>(ordered)"]
    D --> R{"contiguous run >= 20 aa?"}
    R -->|yes| IDR["IDR boundary<br/>(1-indexed, inclusive)"]
    R -->|no| DROP["filtered out"]
```

Binary labels alone are insufficient for motif work — the pipeline needs **coordinates**. `extract_idr_boundaries` scans the consensus array for contiguous runs of ≥ 20 disordered residues, emitting 1-indexed inclusive `(start, end)` tuples, including runs that terminate at the sequence C-terminus ([disorder_prediction.py](phase1/disorder_prediction.py#L157-L170), [phase1_complete.py](phase1/phase1_complete.py#L231-L241)). This 20-residue floor suppresses single-residue noise from the vote boundary while remaining short enough to preserve compact regulatory motifs. From these boundaries the per-protein `idr_fraction` is computed as total IDR residues divided by sequence length ([disorder_prediction.py](phase1/disorder_prediction.py#L242-L251)).

Sources: [disorder_prediction.py](phase1/disorder_prediction.py#L138-L170), [phase1_complete.py](phase1/phase1_complete.py#L217-L242)

> [!TIP]
> Watch the index conventions when extending this code: consensus arrays are 0-indexed internally, but every persisted IDR boundary is converted to **1-indexed, inclusive** coordinates (`(start + 1, i)`) — matching UniProt and IUPred3 conventions so downstream SLiM coordinates align without off-by-one translation.

## Per-Residue Confidence Tiers

The final iteration goes beyond binary consensus by grading the *evidence strength* behind each label. `assign_confidence_tiers` counts the number of predictors voting "disordered" per residue and maps that count to a three-tier scheme: **Tier 1 (High)** when all three methods agree on either state (3/3 disordered or 3/3 ordered), **Tier 2 (Medium)** when exactly 2/3 vote disordered, and **Tier 3 (Low)** when only 1/3 does ([phase1_complete.py](phase1/phase1_complete.py#L412-L435)). Protein-level tiers were also assigned in v2 based on external evidence — ICP34.5 earned Tier 1 by matching UniProt-annotated disorder, US3 Tier 2 via consensus plus virulence-variant mapping, and pUL37 Tier 3 ([disorder_v2.py](phase1/disorder_v2.py#L270-L279)).

These tiers materialize in the per-residue annotation matrix, a flat CSV joining all method scores, the binary consensus, the tier/state pair, plus secondary-structure, accessibility, and charge columns for every residue of every protein ([phase1_complete.py](phase1/phase1_complete.py#L442-L467)).

| Tier | Vote Pattern | Meaning | Visualization Color |
|---|---|---|---|
| Tier 1 (High) | 3/3 agree (either state) | All methods concur — no ambiguity | Green |
| Tier 2 (Medium) | 2/3 disordered | Majority disordered — one dissenting predictor | Orange |
| Tier 3 (Low) | 1/3 disordered | Weak evidence — excluded from IDR extraction | Red |
| — | 0/3 disordered | High-confidence ordered | Gray |

Sources: [phase1_complete.py](phase1/phase1_complete.py#L412-L467), [disorder_v2.py](phase1/disorder_v2.py#L270-L279)

## Validation Against External Annotations

Because fully automated consensus can drift, the pipeline benchmarks itself against **UniProt-annotated disorder regions** as an external ground truth. The curated annotation map records known disordered segments — e.g., ICP34.5 residues 1–129 and 149–174, US3 residues 12–63, pUL37 residues 1–27 and 1047–1123 — and overlays them as red spans beneath the predicted IDR map (blue spans) in the three-panel disorder profile plots ([integrate_iupred3.py](phase1/integrate_iupred3.py#L66-L70), [integrate_iupred3.py](phase1/integrate_iupred3.py#L210-L220)). Visual agreement between blue and red spans in the generated profiles serves as a qualitative sanity check before IDR boundaries are released to Phase 2.

![Disorder comparison summary — per-protein IDR fractions and boundary maps](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase1/plots/disorder_comparison_summary.png?raw=true)

Sources: [integrate_iupred3.py](phase1/integrate_iupred3.py#L66-L70), [integrate_iupred3.py](phase1/integrate_iupred3.py#L210-L244)

## Outputs and Downstream Interfaces

The consensus engine emits a layered artifact set: per-protein JSON records containing full score arrays and IDR boundaries, per-residue CSVs for plotting and joins, and versioned summary files aggregating the eleven-protein dataset ([disorder_v2.py](phase1/disorder_v2.py#L328-L360), [integrate_iupred3.py](phase1/integrate_iupred3.py#L333-L350)).

| Artifact | Path | Contents | Primary Consumer |
|---|---|---|---|
| Per-protein JSON | `phase1/disorder_predictions/{name}_disorder.json` | Full score arrays, consensus, IDR boundaries | Archival / debugging |
| Per-residue CSV | `phase1/disorder_predictions/{name}_per_residue.csv` | Position, residue, per-method scores, consensus bit | Plotting, SLiM overlap checks |
| Summary v3 | `phase1/results/disorder_summary_v3.json/csv` | Per-protein IDR fractions, IUPred3 means, boundaries | Cross-phase integration |
| Annotation matrix | `phase1/results/per_residue_annotation_matrix.csv` | All methods + tiers + SS + accessibility per residue | Phase 2/3 feature joins |
| Annotation plots | `phase1/results/{name}_annotation.png` | 5-panel per-residue visualization | Manuscript figures |

Sources: [disorder_v2.py](phase1/disorder_v2.py#L347-L360), [integrate_iupred3.py](phase1/integrate_iupred3.py#L333-L350), [phase1_complete.py](phase1/phase1_complete.py#L442-L467)

The final consensus numbers quantify the pipeline's central biological claim — that neurovirulence targets carry systematically more disorder than matched controls. In the v3 summary, ICP34.5 leads with **64.9%** IDR content across 3 regions (dominated by the 1–66 and 73–132 N-terminal segments), US3 shows **26.6%** across 4 regions, and pUL37 **12.9%** concentrated in its terminal tails ([disorder_summary_v3.json](phase1/results/disorder_summary_v3.json#L1-L80)). Controls behave as expected for folded proteins: the ssDNA-binding ICP8 scores just **3.5%** ([disorder_summary_v3.json](phase1/results/disorder_summary_v3.json#L81-L97)). The integration script explicitly computes the target/control IDR-fraction ratio as a summary statistic, framing this dataset for the statistical hypothesis tests performed later in the pipeline ([integrate_iupred3.py](phase1/integrate_iupred3.py#L378-L384)).

## Where to Go Next

The consensus IDR boundaries are the raw material for everything downstream. To see how the same proteins' global charge composition is quantified — including the CIDER metrics visible in the annotation plots — continue to [Charge Patterning and Composition Analysis](8-charge-patterning-and-composition-analysis). To understand how these disordered, accessible windows are mined for regulatory motifs, proceed to [ELM Motif Regex Database](9-elm-motif-regex-database) and then [Composite SLiM Scoring Framework](10-composite-slim-scoring-framework). For how per-residue disorder feeds AlphaFold-based structural exposure estimates in Phase 3, see [AlphaFold pLDDT Accessibility Estimation](12-alphafold-plddt-accessibility-estimation).
