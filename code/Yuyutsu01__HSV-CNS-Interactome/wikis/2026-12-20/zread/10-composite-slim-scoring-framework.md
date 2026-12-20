

Every regex match against the ELM database is a hypothesis, not a discovery — a short degenerate pattern like `[ST]..[DE]` fires dozens of times per proteome by chance. The Composite SLiM Scoring Framework is the repo's answer to this false-positive problem: a multi-signal weighted scoring system that converts raw regex hits into a single ranked `composite_score` in [0, 1], combining four independent evidence channels — **CNS relevance**, **disorder context**, **ortholog conservation**, and **molecular mimicry**. The framework evolved through three implementation generations (`slim_discovery.py` → `slim_filtering.py` → `slim_refined.py`), each documented below with exact weight semantics and normalization contracts.

Sources: [slim_discovery.py](/phase2/slim_discovery.py#L1-L8), [slim_refined.py](/phase2/slim_refined.py#L1-L12)

## Three-Stage Scoring Architecture

The scoring framework is not one module but a three-stage refinement chain, where each stage consumes the previous stage's CSV artifacts and re-scores the surviving hits with progressively richer evidence:

```mermaid
flowchart TD
    A["Phase 1 artifacts<br/>disorder_summary_v3.json<br/>*_per_residue.csv"] --> B
    D["ELM regex database<br/>~100 motif classes"] --> B["Stage 1: slim_discovery.py<br/>regex scan gated to IDR boundaries"]
    B --> C1["Disorder context scorer<br/>iupred3_mean / composition_mean"]
    B --> S1["slim_hits_all.csv"]
    S1 --> C2["Stage 2: slim_filtering.py<br/>CNS relevance scorer<br/>log1p(TPM) × pathway weight"]
    C1 --> C3["Composite v1<br/>0.5·CNS + 0.3·disorder + 0.2·IDR"]
    C2 --> C3
    C3 --> S2["slim_hits_scored.csv<br/>slim_cns_summary.json"]
    S2 --> C4["Stage 3: slim_refined.py<br/>+ conservation scorer<br/>+ mimicry scorer"]
    C4 --> C5["Composite v2<br/>0.35·CNS + 0.20·disorder<br/>+ 0.25·conservation + 0.20·mimicry"]
    C5 --> S3["slim_hits_refined.csv<br/>slim_hits_high_confidence.csv<br/>slim_refined_summary.json"]
```

The stage separation follows a deliberate evidence-tiering logic: Stage 1 answers "does a plausible motif exist in a disordered region?", Stage 2 answers "does its host target matter in the brain?", and Stage 3 answers "is it conserved and does it look like a real host motif?". Each question has its own module and its own output artifact, so intermediate results remain auditable.

Sources: [slim_discovery.py](/phase2/slim_discovery.py#L452-L494), [slim_filtering.py](/phase2/slim_filtering.py#L400-L410), [slim_refined.py](/phase2/slim_refined.py#L186-L207)

## Component 1: Disorder Context Scoring

The disorder component anchors every SLiM to Phase 1's per-residue predictions. For each regex hit spanning residues `start..end`, `score_slim_disorder()` slices the per-residue DataFrame over exactly that interval and computes two means: the **IUPred3 disorder score** and the **composition-based score** from the CIDER pipeline ([Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus)):

```python
region = per_residue_df.iloc[start_idx:end_idx]
iupred_mean = region["iupred3"].mean()
comp_mean   = region["composition"].mean()
```

The implementation defines a defensive default: if per-residue data is missing, both means fall back to `0.5` — a neutral midpoint that prevents missing data from silently rewarding or punishing a hit. Note that in Stage 1 this component is stored as *context metadata* (`iupred3_mean`, `composition_mean` columns) rather than being folded into a composite; the fold-in happens only at Stage 2.

Sources: [slim_discovery.py](/phase2/slim_discovery.py#L370-L382), [slim_refined.py](/phase2/slim_refined.py#L210-L216)

## Component 2: CNS Relevance Scoring

The CNS component is the framework's domain-specific differentiator — it asks whether the motif's *host target proteins* are actually present in the tissue the study cares about. It fuses two hand-curated lookup tables: **GTEx brain TPM values** per host gene (e.g., `YWHAG`: 350, `GABARAP`: 180, `CDK5`: 65 with an explicit "neuron-specific" annotation), and **pathway neurovirulence weights** where autophagy and axonal transport rate 3.0, apoptosis and phosphatase signaling 2.5, while post-mitotic-irrelevant cell cycle motifs are downweighted to 0.5:

```python
cns_score = np.log1p(mean_tpm) * pathway_weight
```

The `log1p` transform compresses the ~350× TPM dynamic range into a logarithmic scale (ln(351) ≈ 5.86 max), preventing one hyper-expressed target from dominating. The function computes both `mean_tpm` (used in the score) and `max_tpm` (retained as an audit column `max_brain_tpm`), so a motif targeting one strongly-expressed plus one weakly-expressed partner is scored by its average exposure.

Sources: [slim_filtering.py](/phase2/slim_filtering.py#L193-L218), [slim_filtering.py](/phase2/slim_filtering.py#L39-L160), [slim_filtering.py](/phase2/slim_filtering.py#L163-L190)

> [!TIP]
> The normalization cap `min(cns_score / 15, 1.0)` is calibrated to the theoretical maximum: log1p(180) ≈ 5.2 × the top pathway weight 3.0 (autophagy/GABARAP) ≈ 15.6. This means the highest-weight CNS motifs saturate the normalized term at 1.0, while 14-3-3 motifs (weight 1.5, even at 350 TPM → score ≈ 8.8) plateau around 0.59 — the cap encodes an implicit judgment that autophagy hijacking is the ceiling of CNS relevance.

## Component 3: Ortholog Conservation Scoring

Conservation scoring is the refined pipeline's answer to the "is this motif under selective constraint?" question. Because only two viral targets have verified ortholog alignments — `pUL37` (HSV-2, PRV) and `US3` (PRV) — the component is built around a sparse `ORTHOLOG_MAP` and an explicit missing-data contract:

```python
if protein_name not in ORTHOLOG_MAP:
    return None, "no_orthologs"
```

For proteins that do have orthologs, `simple_pairwise_identity()` extracts the viral motif substring and slides it across a ±50-residue window of the ortholog sequence, computing ungapped positional identity and keeping the **best window** — a localization-tolerant strategy appropriate when ortholog full-length alignment is unavailable. The final `conservation_score` is the mean identity across all available ortholog files. The full methodology, alignment caveats, and filtering consequences are covered in [Ortholog Conservation Filtering](11-ortholog-conservation-filtering); here the architectural point is that the scorer returns a `(score, status)` tuple so downstream code can distinguish "computed" from "no_orthologs" and "file_missing".

Sources: [slim_refined.py](/phase2/slim_refined.py#L259-L292), [slim_refined.py](/phase2/slim_refined.py#L126-L134)

## Component 4: Molecular Mimicry Scoring

Mimicry scoring quantifies the molecular-mimicry hypothesis directly: how closely does the viral motif instance resemble the *human consensus* for that motif class? A curated `HUMAN_MOTIF_CONSENSUS` table maps 16 key motif classes to validated human exemplars — e.g., `LIG_LIR_Gen_1` → consensus `"DWEEV"` with SQSTM1/NBR1/OPTN reference instances, `LIG_PP1_RVXF_1` → `"KRVXF"`:

```python
matches = sum(1 for a, b in zip(viral_seq[:min_len], consensus[:min_len]) if a == b)
identity = matches / min_len
```

The comparison is positional and truncated to `min_len(consensus, viral_seq)` — a pragmatic ungapped alignment that works because both strings come from the same motif-class consensus family. Classes absent from the table return `(0.0, "no_data")`, meaning mimicry contributes zero rather than being imputed — an asymmetry worth noting: unlike conservation, missing mimicry data *is* penalized in the composite.

Sources: [slim_refined.py](/phase2/slim_refined.py#L299-L312), [slim_refined.py](/phase2/slim_refined.py#L104-L121)

## The Composite Formulas: v1 vs v2

The framework's two composite variants differ in both weight allocation and component inventory, reflecting what evidence each stage had access to:

| Component | Normalization | v1 weight (`slim_filtering`) | v2 weight (`slim_refined`) | Missing-data policy |
|---|---|---|---|---|
| CNS relevance | `min(score/15, 1.0)` | **0.50** | **0.35** | 0.0 |
| Disorder (`iupred3_mean`) | already [0, 1] | **0.30** | **0.20** | default 0.5 |
| IDR containment | binary flag | **0.20** | — (removed) | — |
| Conservation | raw identity [0, 1] | — | **0.25** | prior 0.3 |
| Mimicry | raw identity [0, 1] | — | **0.20** | 0.0 |

```python
# v1 — slim_filtering.py
composite = 0.5 * cns_norm + 0.3 * disorder_norm + 0.2 * in_idr_flag

# v2 — slim_refined.py
composite = 0.35 * cns_norm + 0.20 * disorder_norm
          + 0.25 * cons_norm + 0.20 * mimicry_norm
```

The v1→v2 reallocation tells a coherent design story: once the refined scanner enforces IDR containment *at scan time* (hits outside IDR boundaries are discarded before scoring), the binary IDR term becomes a constant 1.0 across all hits — a degenerate feature consuming 20% of weight for zero discriminative power. That budget was redistributed to the two new evidence channels, with conservation receiving the larger share (0.25) and a **0.3 neutral prior** for proteins lacking orthologs — a slightly conservative default (below the 0.5 midpoint) that avoids inflating scores for the 9 of 11 targets with no alignment data.

Sources: [slim_filtering.py](/phase2/slim_filtering.py#L221-L232), [slim_refined.py](/phase2/slim_refined.py#L415-L428), [slim_refined.py](/phase2/slim_refined.py#L194-L196)

## Downstream Ranking and Output Artifacts

Scored hits flow through a deterministic ranking chain. In Stage 2, the scoring loop annotates every hit with `cns_score`, `max_brain_tpm`, and `composite_score`, then aggregates per-protein summaries containing `total_cns_score`, `mean_composite`, and `cns_weighted_density` (total CNS score per 100 IDR residues) — the latter being the CNS-normalized analog of the raw `slim_density` metric from Stage 1:

```mermaid
flowchart LR
    H["all scored hits"] --> P["per-protein groupby<br/>nlargest(10, composite_score)<br/>→ top_hits"]
    P --> E["CNS-weighted enrichment<br/>targets vs controls"]
    P --> T["global target ranking<br/>sort by composite desc → top 25"]
    T --> CSV["slim_hits_scored.csv"]
    P --> JSON["slim_cns_summary.json"]
```

The refinement stage repeats this pattern and adds a statistical layer: Fisher's exact test (one-sided, greater) per pathway with Benjamini-Hochberg correction at α = 0.1, plus a 10,000-permutation density-enrichment test seeded at `rng(42)` for reproducibility. Notably, the composite score also controls *visual salience*: in the refined SLiM architecture plots, motif bars with `composite_score > 0.3` are rendered at alpha 0.9 versus 0.5 for weaker candidates, and a dedicated composite-score track panel visualizes score geography along each protein.

Sources: [slim_filtering.py](/phase2/slim_filtering.py#L412-L444), [slim_filtering.py](/phase2/slim_filtering.py#L490-L532), [slim_refined.py](/phase2/slim_refined.py#L351-L408), [slim_refined.py](/phase2/slim_refined.py#L503-L512)

## Validation Guards

Two guard mechanisms protect the composite against systematic failure. **Positive-control recovery** checks whether known validated HSV-1 SLiMs (`KNOWN_HSV1_SLIMS`, e.g., the ICP34.5 eIF2α pathway motifs) are re-discovered by the scanner, matching by coordinate overlap or pathway fallback — this validates the entire regex-plus-scoring stack end-to-end. **Control-protein enrichment** compares composite-weighted density between neurovirulence targets and control herpesvirus proteins, converting the framework from a ranking tool into a testable hypothesis instrument (flagged `***` when the target/control ratio exceeds 2×). These guards connect the scoring layer to the statistical inference machinery described in [Statistical Hypothesis Testing](20-statistical-hypothesis-testing).

Sources: [slim_refined.py](/phase2/slim_refined.py#L319-L344), [slim_discovery.py](/phase2/slim_discovery.py#L423-L449), [slim_filtering.py](/phase2/slim_filtering.py#L456-L469)

> [!TIP]
> The conservation scorer's docstring claims a "Needleman-Wunsch-like alignment", but the implementation is actually an ungapped sliding-window identity scan (line 259-273). For motif-length windows (4-10 aa) in a ±50-residue search space this is defensible, but any extension to longer divergent orthologs should replace it with a true aligner — window-scan identity degrades rapidly with even a single indel inside the motif.

## Design Rationale Summary

The framework embodies three recurring normalization contracts that advanced developers should internalize before modifying weights. First, **every component is forced into [0, 1]** before weighting — the `/15` CNS cap, the identity ratios, and the already-normalized disorder scores make the weights semantically interpretable as evidence-budget fractions. Second, **missing data is handled per-component, not globally**: conservation imputes a 0.3 prior, mimicry and CNS impute 0, disorder imputes 0.5 — each choice shifts rankings differently and should be re-evaluated if the ortholog coverage expands. Third, **degenerate features are retired**: the v1 IDR flag existed to reward the gating criterion explicitly; once gating moved into the scanner, the flag was removed rather than left as dead weight. The result is a scoring system where every basis point of the composite is attributable to a distinct, documented biological question.

Sources: [slim_filtering.py](/phase2/slim_filtering.py#L221-L232), [slim_refined.py](/phase2/slim_refined.py#L415-L428), [slim_refined.py](/phase2/slim_refined.py#L1-L12)

## Where to Go Next

To trace inputs and outputs of this framework: the regex patterns being scored are documented in [ELM Motif Regex Database](9-elm-motif-regex-database), and the disorder predictions feeding Component 1 originate from [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus). To continue forward through the SLiM Discovery Engine, proceed to [Ortholog Conservation Filtering](11-ortholog-conservation-filtering), which expands the conservation component covered here, and then [AlphaFold pLDDT Accessibility Estimation](12-alphafold-plddt-accessibility-estimation), which adds a structural exposure dimension in Phase 3 that this Phase 2 framework deliberately does not yet consider.
