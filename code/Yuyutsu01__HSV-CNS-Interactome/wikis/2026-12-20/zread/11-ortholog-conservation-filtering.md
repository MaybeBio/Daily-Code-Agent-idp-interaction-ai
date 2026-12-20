

A regex scan against the ELM database will happily match any 4–8 residue degenerate pattern buried in a low-complexity viral sequence — the expected number of chance hits grows combinatorially with motif degeneracy. The ortholog conservation filter is the pipeline's evolutionary arbitration layer: it asks whether each candidate SLiM shows purifying selection across alphaherpesvirus orthologs, converting regex noise into ranked, evolution-grounded candidates. This page documents both implementations — the lightweight inline scorer in `slim_refined.py` and the standalone deep-analysis module `conservation_analysis.py` — their alignment strategy, metric stack, classification rules, and output contracts. For upstream context, see [ELM Motif Regex Database](9-elm-motif-regex-database) and [Composite SLiM Scoring Framework](10-composite-slim-scoring-framework).

Sources: [conservation_analysis.py](phase2/conservation_analysis.py#L1-L6), [slim_refined.py](phase2/slim_refined.py#L1-L12)

## Why Evolutionary Conservation Guards Against Regex False Positives

The discovery engine scans sequences with ELM regular expressions and retains only hits falling inside IDRs (`scan_protein` enforces `in_idr` containment), which already constrains the candidate pool to disorder-enriched regions. But IDR localization alone does not establish function — short linear motifs evolve under weak, localized purifying selection precisely because they are short and degenerate. Conservation across orthologous proteins provides an orthogonal evidence channel: a motif conserved in identity or conservative substitutions across HSV-2, PRV, VZV, BoHV-1, and EHV-1 is far more likely to be under functional constraint than one unique to HSV-1. The refined module's docstring explicitly lists "Conservation filtering via ortholog alignments (where available)" as refinement #3 over the initial phase.

```mermaid
flowchart LR
    A["ELM Regex Scan<br/>scan_protein()"] --> B["Candidate SLiM Hits<br/>slim_hits_refined.csv"]
    C["Reference FASTAs<br/>phase1/sequences/targets/"] --> D["Pairwise Needleman-Wunsch<br/>Alignment"]
    E["Ortholog FASTAs<br/>phase1/sequences/orthologs/"] --> D
    D --> F["Per-Position Metrics<br/>identity / BLOSUM62 / dN-dS proxy"]
    B --> G["Motif-Region Scoring<br/>± 10-residue flanks"]
    F --> G
    G --> H["Conservation Classes<br/>high / moderate / weak / none"]
    H --> I["slim_conservation.csv<br/>per_position_conservation.csv<br/>conservation_analysis.json"]
```

Sources: [slim_refined.py](phase2/slim_refined.py#L186-L207), [slim_refined.py](phase2/slim_refined.py#L1-L12), [conservation_analysis.py](phase2/conservation_analysis.py#L1-L6)

## Ortholog Panel Design and Coverage Constraints

The ortholog panel is deliberately asymmetric: conservation evidence exists only where orthology is verifiable. The `ORTHOLOG_MAP` in `conservation_analysis.py` covers the three high-value regulatory targets — ICP34.5 (one ortholog, HSV-2 RL1), US3 (five orthologs spanning HSV-2, PRV, VZV ORF66, BoHV-1, and EHV-1), and pUL37 (three orthologs, including VZV ORF21) — while the eight control proteins have no mapped orthologs at all. The `slim_refined.py` map is stricter still, restricted to "only verified correct orthologs" (pUL37 vs HSV-2/PRV; US3 vs PRV), reflecting a conservative stance on divergent alphaherpesvirus homologs like VZV ORF66. This asymmetry is handled explicitly in code: `compute_conservation_score` returns the sentinel pair `(None, "no_orthologs")` for unmapped proteins and `(None, "file_missing")` when a FASTA is absent, so downstream scoring degrades gracefully rather than fabricating a zero that would masquerade as evidence.

| Target | Orthologs in `conservation_analysis.py` | Orthologs in `slim_refined.py` | Controls |
|---|---|---|---|
| ICP34.5 | HSV-2 RL1 | — (not mapped) | No orthologs → skipped / `no_orthologs` |
| US3 | HSV-2, PRV, VZV ORF66, BoHV-1, EHV-1 | PRV only | Same |
| pUL37 | HSV-2, PRV, VZV ORF21 | HSV-2, PRV | Same |

Sources: [conservation_analysis.py](phase2/conservation_analysis.py#L19-L43), [slim_refined.py](phase2/slim_refined.py#L124-L134), [slim_refined.py](phase2/slim_refined.py#L276-L292)

## Implementation Architecture: Two Complementary Layers

The filtering logic exists at two granularities, and understanding their division of labor is key to reading the results correctly. **Layer 1** is the inline scorer in `slim_refined.py`: during candidate scoring, `simple_pairwise_identity` slides a window of the motif's length across a ±50-residue region of each ortholog and records the best local identity — cheap, ungapped, and adequate for ranking. **Layer 2** is the standalone `conservation_analysis.py` pass, which runs after refined hits exist (it reads `slim_hits_refined.csv` as input), performs proper global alignment, computes the full metric stack per residue, and produces the definitive motif-level conservation table. Layer 2 therefore both validates and deepens Layer 1's approximations.

| Aspect | Layer 1: `slim_refined.py` | Layer 2: `conservation_analysis.py` |
|---|---|---|
| Trigger | Inline during candidate scoring | Standalone pass over refined hits |
| Alignment | Ungapped sliding-window local identity (±50 aa) | Global NW + star-MSA aggregation |
| Metrics | Mean local identity only | Identity + BLOSUM62 + dN/dS proxy + flank ratio |
| Coverage | pUL37 (HSV-2, PRV); US3 (PRV) | ICP34.5, US3, pUL37 full panels |
| Output | Conservation field inside refined hit records | Dedicated JSON/CSV artifacts + plots |

Sources: [slim_refined.py](phase2/slim_refined.py#L259-L292), [conservation_analysis.py](phase2/conservation_analysis.py#L454-L530)

## Alignment Strategy: Needleman–Wunsch with a Star-MSA Wrapper

Because no pre-computed MSA exists in the repository, the module builds its own. Each reference-ortholog pair is aligned with a global Needleman–Wunsch implementation using a linear gap penalty of −2 for sequences up to 500 residues; longer sequences fall back to Biopython's `pairwise2.align.globalms` with affine parameters (match 2, mismatch −1, gap-open −5, gap-extend −0.5) — a pragmatic performance escape hatch for proteins like pUL37. The `star_msa` wrapper then treats the HSV-1 reference as the star center, merging per-ortholog pairwise alignments into reference-coordinate space. Critically, `compute_per_position_conservation` walks each aligned column, increments the reference position counter only on non-gap reference characters, and accumulates scores at the mapped reference index — this gap-aware coordinate mapping is what keeps motif start/end coordinates from the regex scan valid against alignment output.

```mermaid
flowchart TD
    S["Load slim_hits_refined.csv + IDR boundaries"] --> T{"Protein in ORTHOLOG_MAP?"}
    T -- "No" --> X["Skip — no conservation evidence"]
    T -- "Yes" --> U["Load reference + ortholog FASTAs"]
    U --> V["NW pairwise alignment per ortholog"]
    V --> W["Aggregate per-position scores<br/>identity + BLOSUM62-normalized"]
    W --> Y{"SLiM hits for this protein?"}
    Y -- "Yes" --> Z["Score each motif region ± 10-residue flanks"]
    Y -- "No" --> AA["IDR-region conservation only"]
    Z --> AB["Classify motifs by mean identity"]
    AA --> AB
    AB --> AC["Emit JSON + CSVs + 3-panel plot"]
```

Sources: [conservation_analysis.py](phase2/conservation_analysis.py#L128-L171), [conservation_analysis.py](phase2/conservation_analysis.py#L175-L199), [conservation_analysis.py](phase2/conservation_analysis.py#L245-L277)

## The Conservation Metric Stack

Per-position conservation is quantified with a layered metric stack rather than a single score. **Sequence identity** is the raw fraction of exact matches per position across orthologs, and it drives the final classification. **BLOSUM62-normalized conservation** divides each substitution score by the reference residue's self-score (`s(a,b)/s(a,a)`), averaging over all aligned orthologs — this rewards conservative substitutions (e.g., K→R at a phospho-acceptor-adjacent basic position) instead of punishing them as mutations. Two column-level utilities, `shannon_entropy` (gap-excluded column entropy) and `valdar_conservation` (weighted pairwise normalized BLOSUM scoring), are defined in the module as MSA-column metrics, while the executed per-position path uses the pairwise-averaged formulation. Finally, the **dN/dS proxy** approximates evolutionary rate without codon alignment: substitutions are classified as conservative (weight 0.3, "synonymous-like") or radical (weight 1.0, "non-synonymous-like") using six biochemical groups (AILMV, FWY, DE, RKH, STNQ, CGP), then smoothed over a 30-residue window — values below the neutral baseline indicate constraint, elevated values indicate diversifying pressure.

| Metric | Implementation | Range | Role |
|---|---|---|---|
| Sequence identity | Exact matches / aligned orthologs per position | 0–1 | Primary classification driver |
| BLOSUM62 conservation | `s(a,b)/s(a,a)` averaged over orthologs | Can be negative | Conservative-substitution credit |
| Shannon entropy | Gap-excluded column entropy (utility) | 0–log₂(k) | MSA-column diversity |
| Valdar score | Weighted pairwise normalized BLOSUM (utility) | 0–1 | Substitution-aware similarity |
| dN/dS proxy | Weighted radical/conservative ratio, 30-aa window | ≈0.3–1.0+ | Evolutionary-rate estimate |

> [!TIP]
> Because BLOSUM62-normalized scores are ratios of signed values, a position fixed for a biochemically radical substitution can yield **negative** conservation values — visible in the output as `min_conservation = -1.0` or a `conservation_ratio` of −5.163 for MOD_PIKK_1. Do not interpret negative values as a bug; they encode "substituted with a dissimilar residue," which is stronger anti-conservation evidence than a zero.

Sources: [conservation_analysis.py](phase2/conservation_analysis.py#L205-L242), [conservation_analysis.py](phase2/conservation_analysis.py#L245-L277), [conservation_analysis.py](phase2/conservation_analysis.py#L332-L383), [slim_conservation.csv](phase2/results/slim_conservation.csv#L11-L16)

## Motif-Level Scoring and the Flanking-Ratio Signal

Per-position metrics are aggregated into motif-level evidence by `compute_slim_conservation`. For each hit, it slices the region `[start, end)`, computes mean/minimum conservation and mean identity, then extracts a ±10-residue flanking window and reports the **conservation ratio** — region mean divided by flank mean (with a 0.001 epsilon guarding division by zero). A ratio substantially above 1.0 is the key discriminator: it indicates the motif itself is more constrained than its IDR neighborhood, distinguishing motif-specific purifying selection from generally conserved folded regions. Classification uses four identity thresholds, applied uniformly regardless of ortholog panel size.

| `conservation_class` | `mean_identity` threshold |
|---|---|
| `highly_conserved` | ≥ 0.8 |
| `moderately_conserved` | ≥ 0.5 |
| `weakly_conserved` | ≥ 0.2 |
| `not_conserved` | < 0.2 |

The committed results make the discrimination concrete: the ICP34.5 `DOC_CASP_3` motif at positions 75–78 scores identity 1.0 with ratio 1.912 (`highly_conserved`), the N-terminal `TRG_NLS_MonoExtC_4` is perfectly conserved (ratio 1.686), whereas the overlapping duplicate `DOC_CASP_3` hit at 81–85 falls to identity 0.25 (`weakly_conserved`) and the `MOD_PIKK_1` site collapses to `not_conserved` with a −5.163 ratio — exactly the pattern expected when one instance of a motif class is functional and its neighbors are stochastic matches.

Sources: [conservation_analysis.py](phase2/conservation_analysis.py#L280-L325), [slim_conservation.csv](phase2/results/slim_conservation.csv#L1-L30)

## dN/dS Proxy: Interpretation and Limits

The proxy's design deserves explicit reading because it is not a true dN/dS. The docstring states plainly that codon-level alignment would be required for the real statistic; instead, protein-level substitutions are weighted by biochemical severity — a conservative swap inside one of the six similarity groups contributes 0.3 ("synonymous-like") while a radical cross-group swap contributes 1.0 ("non-synonymous-like"). The ratio is then smoothed over ±15 residues to stabilize sparse substitution counts, and positions with zero substitutions report 0.0, explicitly encoding "perfectly conserved" rather than "no data." On the per-protein plots, this appears as a filled area against a dashed neutral reference line at 1.0, letting a reader spot IDR segments evolving under relaxation (ICP34.5's C-terminal disordered tail) versus conserved functional windows. Treat the value as a rank-order evolutionary-rate indicator, not an absolute selection coefficient.

Sources: [conservation_analysis.py](phase2/conservation_analysis.py#L332-L383), [conservation_analysis.py](phase2/conservation_analysis.py#L412-L421)

## Visualization: The Three-Panel Conservation Profile

Each analyzed protein gets a 150-dpi three-panel figure. Panel 1 overlays BLOSUM62 conservation (red) and identity (blue) along the reference, with amber shading marking Phase 1 IDR boundaries — connecting this page to [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus). Panel 2 plots the smoothed dN/dS proxy against the neutral line. Panel 3 is a binary heatmap discretizing conservation into green (≥ 0.7), orange (0.4–0.7), and red (< 0.4) bands, with blue IDR spans, providing the at-a-glance motif-placement context used when eyeballing refined SLiM maps.

![ICP34.5 conservation profile](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase2/results/ICP34.5_conservation.png?raw=true)

Sources: [conservation_analysis.py](phase2/conservation_analysis.py#L390-L447)

## Output Contract and Downstream Consumers

The module commits three machine-readable artifacts with distinct granularities. `conservation_analysis.json` holds per-protein summaries (ortholog count, global means, IDR-region conservation) with the bulky per-position arrays deliberately stripped. `slim_conservation.csv` is the motif-level table — 10 columns including the ratio and class — and is the natural join key for ranking in the composite scoring framework. `per_position_conservation.csv` is a long-format table of every residue's three metrics, written explicitly "for annotation matrix integration," where it merges with Phase 1 disorder predictions and Phase 3 structural exposure into the per-residue evidence matrix consumed by the switch-candidate logic downstream.

| Artifact | Granularity | Key columns / contents | Primary consumer |
|---|---|---|---|
| `conservation_analysis.json` | Per protein + per IDR | n_orthologs, mean metrics, IDR conservation | Cross-phase integration |
| `slim_conservation.csv` | Per motif (64 rows) | ratio, class, region means | Scoring/ranking |
| `per_position_conservation.csv` | Per residue | blosum62_conservation, identity, dnds_proxy | Annotation matrix |
| `{protein}_conservation.png` | Per protein figure | 3-panel profile | Manuscript figures |

> [!TIP]
> The input/output cycle is intentional: `conservation_analysis.py` *consumes* `slim_hits_refined.csv` (produced by the scan-and-score pass) rather than re-scanning. If you re-run the ELM scan with an expanded database, re-run the conservation pass afterward — the motif coordinates it slices are only valid against the refined hit file they were built from.

Sources: [conservation_analysis.py](phase2/conservation_analysis.py#L561-L602), [conservation_analysis.py](phase2/conservation_analysis.py#L581-L602), [slim_conservation.csv](phase2/results/slim_conservation.csv#L1-L2)

## Where This Fits in the Pipeline

Conservation is the third evidence pillar, standing alongside disorder context and CNS relevance in the composite scoring framework — the inline Layer-1 scores feed the refined ranking, while Layer-2 outputs supply per-residue and per-motif granularity for the annotation matrix and structural exposure analysis in [AlphaFold pLDDT Accessibility Estimation](12-alphafold-plddt-accessibility-estimation). With evolutionary evidence established, the natural next step is examining how conserved motifs translate into physical interaction surfaces: continue to [AlphaFold pLDDT Accessibility Estimation](12-alphafold-plddt-accessibility-estimation), then [Domain-Motif Interaction Mapping](13-domain-motif-interaction-mapping).
