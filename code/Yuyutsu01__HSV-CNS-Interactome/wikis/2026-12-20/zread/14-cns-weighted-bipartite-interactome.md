

The CNS-weighted bipartite interactome is the central data structure of the HSV-CNS-Interactome pipeline: a `networkx.Graph` in which HSV-1 proteins and human host proteins occupy two disjoint partitions, and every edge represents a SLiM-mediated domain-motif interaction weighted by central nervous system (CNS) relevance. This page documents how Phase 3 constructs the base graph, how Phase 4 rebuilds it on the expanded SLiM dataset, the exact weighting mathematics, the node/edge attribute schema, and how the serialized outputs feed every downstream network analysis. Prerequisites: familiarity with the scoring fields produced by the SLiM discovery engine ([Composite SLiM Scoring Framework](10-composite-slim-scoring-framework)) and the target-to-host mapping from [Domain-Motif Interaction Mapping](13-domain-motif-interaction-mapping).

Sources: [interactome_builder.py](/phase3/interactome_builder.py#L1-L11), [phase4_complete.py](/phase4/phase4_complete.py#L1-L11)

## Bipartite Architecture: Two Partitions, One Edge Semantics

The graph is strictly bipartite by construction convention: viral proteins are inserted with `bipartite=0, node_type="viral"`, and host genes with `bipartite=1, node_type="host"`. Viral nodes carry phenotype metadata (`category` = target or control, `idr_fraction`, `length`) pulled from Phase 1 disorder summaries, while host nodes carry CNS relevance metadata (`brain_tpm`, `cns_specificity`, `cns_go_score`, `go_terms`). An edge is created only when a Phase 2 SLiM hit on a viral protein declares one or more host targets, so every edge semantics is "viral SLiM → host binding domain," not a generic protein-protein association. Before reading the data-flow diagram: rectangles below are code artifacts, the center block is the in-memory graph object, and solid arrows show which reference layer annotates which graph element.

```mermaid
flowchart LR
    subgraph IN["Pipeline Inputs"]
        P1["phase1/results/<br/>disorder_summary_v3.json"]
        P2A["phase2/results/<br/>slim_hits_refined.csv"]
        P2B["phase2/results/<br/>slim_hits_high_confidence.csv<br/>(627 hits)"]
    end
    subgraph REF["Curated Reference Layers (phase3 module)"]
        DMI["DOMAIN_MOTIF_MAP<br/>ELM class → Pfam domain"]
        EXP["CNS_EXPRESSION<br/>GTEx v8 brain TPM"]
        GO["GO_ANNOTATIONS +<br/>CNS_GO_TERMS"]
    end
    subgraph G["Bipartite Graph"]
        V["Viral partition<br/>bipartite=0"]
        E["Edge: cns_edge_weight"]
        H["Host partition<br/>bipartite=1"]
    end
    P1 --> V
    P2A --> E
    P2B --> E
    DMI --> E
    EXP --> H
    GO --> H
    V --- E
    E --- H
```

Sources: [interactome_builder.py](/phase3/interactome_builder.py#L383-L401), [phase4_complete.py](/phase4/phase4_complete.py#L43-L81)

## The CNS Weighting Formula

Each edge weight decomposes into two multiplicative factors computed at build time. The first is **CNS specificity**, a log-scaled expression prior: `cns_specificity = np.log1p(brain_tpm) / np.log1p(350)`, where `brain_tpm` comes from the hardcoded `CNS_EXPRESSION` dictionary annotated as "brain TPM from GTEx v8". The second factor is the motif confidence score — `composite` from the refined dataset in Phase 3, or `ml_score` from the high-confidence dataset in Phase 4. The resulting weight is stored as `cns_edge_weight = round(score × cns_specificity, 4)`, so an edge to a highly brain-expressed host factor carries up to full motif confidence, while an identical motif targeting a poorly expressed gene is down-weighted proportionally.

Host nodes additionally receive a `cns_go_score`: for each annotated GO term, if its ID appears in `CNS_GO_TERMS`, the code takes the **maximum** term weight (ranging 1.0 for generic signal transduction to 3.0 for nervous system development, synaptic transmission, and axo-dendritic transport). Note this score is a node-level attribute only — it annotates host proteins but does not enter the edge weight.

> [!TIP]
> The normalization constant `log1p(350)` is anchored to the highest TPM value in `CNS_EXPRESSION` (YWHAG at 350 TPM). This makes `cns_specificity` a min-max-style normalization bounded to (0, 1] across the entire curated host set — if you extend `CNS_EXPRESSION` with a gene exceeding 350 TPM, host nodes can silently exceed specificity 1.0 and distort weight comparisons.

| Component | Formula / Source | Stored On | Range |
|---|---|---|---|
| CNS specificity | `log1p(brain_tpm) / log1p(350)` | host node: `cns_specificity` | 0–1.0 |
| Motif confidence (Phase 3) | `composite_score` from `slim_hits_refined.csv` | edge: `max_composite` | dataset-dependent |
| Motif confidence (Phase 4) | `ml_score` from `slim_hits_high_confidence.csv` | edge: `max_ml_score` | dataset-dependent |
| Edge weight | `score × cns_specificity`, rounded to 4 decimals | edge: `cns_edge_weight` | 0–score_max |
| CNS GO score | max weight among matched `CNS_GO_TERMS` | host node: `cns_go_score` | 0–3.0 |

Sources: [interactome_builder.py](/phase3/interactome_builder.py#L403-L421), [interactome_builder.py](/phase3/interactome_builder.py#L430-L440), [phase4_complete.py](/phase4/phase4_complete.py#L63-L100), [interactome_builder.py](/phase3/interactome_builder.py#L272-L311)

## Edge Aggregation: Converging SLiMs on One Viral–Host Pair

Because a viral protein can contain multiple SLiMs that bind domains on the same host protein, the builder deduplicates at the pair level using `G.has_edge()` and aggregates rather than overwrites. On first encounter, the edge is created with `n_slims=1`, the current motif class appended to a `motif_classes` list, and the pathway added to a `pathways` set. On subsequent hits between the same pair, `n_slims` increments, `motif_classes` grows, `pathways` accumulates as a set, and the confidence field (`max_composite` or `max_ml_score`) retains only the running maximum. This aggregation design means the multiplicity signal (how many distinct motifs connect a pair) lives in `n_slims`, while edge confidence is deliberately conservative — dominated by the single best-scoring motif rather than summed across hits.

Sources: [interactome_builder.py](/phase3/interactome_builder.py#L423-L440), [phase4_complete.py](/phase4/phase4_complete.py#L83-L100)

## Curated Reference Data Layers

The interactome builder depends on five module-level dictionaries, all defined in `phase3/interactome_builder.py` and re-exported into Phase 4 via an explicit `sys.path.insert` + `from interactome_builder import ...` pattern — Phase 4 never duplicates this data. `DOMAIN_MOTIF_MAP` is the binding bridge: roughly 80 ELM motif classes each mapped to a host domain name, Pfam ID, and binding mode (e.g., `LIG_PP1_RVXF_1` → PP1c, PF00149, RVxF groove), with provenance credited to 3did, ELM annotations, and literature. The other layers supply expression priors and functional labels for enrichment analysis.

| Layer | Size / Scope | Purpose in the Graph |
|---|---|---|
| `DOMAIN_MOTIF_MAP` | ~80 ELM classes → Pfam domain + binding mode | Edge attributes `domain`, `binding_mode` |
| `CNS_EXPRESSION` | ~100 host genes, brain TPM (GTEx v8) | Host node `brain_tpm`; input to `cns_specificity` |
| `GO_ANNOTATIONS` | Curated GO BP terms for key host genes | Host node `go_terms`; enrichment background |
| `CNS_GO_TERMS` | 16 GO terms with weights 1.0–3.0 | Host node `cns_go_score` |
| `REACTOME_PATHWAYS` | 16 pathways with Reactome IDs and gene sets | Edge `pathways` set; per-viral enrichment |

Sources: [interactome_builder.py](/phase3/interactome_builder.py#L67-L149), [interactome_builder.py](/phase3/interactome_builder.py#L233-L270), [phase4_complete.py](/phase4/phase4_complete.py#L35-L40)

## Node and Edge Attribute Schema

The following tables consolidate the full attribute contract. Downstream scripts and any external Cytoscape import rely on these exact keys.

**Viral nodes** (`bipartite=0`): `category` (target/control — the phenotype label driving all comparisons), `idr_fraction` and `length` from Phase 1. **Host nodes** (`bipartite=1`): `brain_tpm`, `cns_specificity`, `cns_go_score`, `go_terms`.

| Edge Attribute | Type | Semantics |
|---|---|---|
| `n_slims` | int | Count of distinct SLiM hits connecting the pair |
| `max_composite` / `max_ml_score` | float | Best motif confidence across aggregated hits |
| `cns_edge_weight` | float | The CNS-weighted edge weight (see formula above) |
| `motif_classes` | list → string | ELM classes involved, `"; ".join`-ed on export |
| `pathways` | set → string | Reactome pathway names, `"; ".join`-ed on export |
| `domain` | str | Host binding domain from `DOMAIN_MOTIF_MAP` |
| `binding_mode` | str | Structural binding mode (e.g., `hydrophobic_groove`, `pY_pocket`) |

Sources: [interactome_builder.py](/phase3/interactome_builder.py#L433-L440), [phase4_complete.py](/phase4/phase4_complete.py#L93-L100)

## Base vs Expanded: The Two Interactome Implementations

The interactome exists in two released versions. Phase 3's `build_interactome` consumes `slim_hits_refined.csv` (composite-scored hits) and targets are parsed by splitting on `";"`. Phase 4's `build_expanded_interactome` consumes `slim_hits_high_confidence.csv` — explicitly documented as "627 high-confidence hits, expanded ELM + ML scoring" — scores edges with `ml_score`, and splits targets on `","`. Beyond the data source, Phase 4's metric pass upgrades the topology computation with closeness and eigenvector centrality (with convergence-failure fallback) and adds a `n_host_targets` field per viral node. Functionally the two builders are near-identical twins; the expansion roughly doubles the graph, growing the base network of 95 nodes (11 viral + 84 host) and 310 edges to 190 nodes (11 viral + 179 host) and 614 edges.

> [!TIP]
> The target-list delimiter differs between the two builders (`";"` in Phase 3 at line 391, `","` in Phase 4 at line 51). This reflects a schema change in the Phase 2 output files, not a style choice — if you feed `slim_hits_refined.csv` into the Phase 4 builder (or vice versa), multi-target motifs will silently parse into single malformed gene names instead of raising an error.

| Dimension | Phase 3 (base) | Phase 4 (expanded) |
|---|---|---|
| Input SLiM file | `slim_hits_refined.csv` | `slim_hits_high_confidence.csv` (627 hits) |
| Confidence field | `composite_score` | `ml_score` |
| Target delimiter | `";"` | `","` |
| Node count | 95 (11 viral / 84 host) | 190 (11 viral / 179 host) |
| Edge count | 310 | 614 |
| Centrality metrics | degree, betweenness | degree, betweenness, closeness, eigenvector |
| GraphML artifact | `interactome.graphml` | `interactome_expanded.graphml` |

![CNS Interactome Network](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase3/plots/cns_interactome_network.png?raw=true)

Sources: [interactome_builder.py](/phase3/interactome_builder.py#L854-L861), [phase4_complete.py](/phase4/phase4_complete.py#L43-L101), [phase3_summary.json](/phase3/results/phase3_summary.json#L1-L10), [phase4_complete_summary.json](/phase4/results/phase4_complete_summary.json#L1-L14)

## Serialization: CSV Edge Lists and Cytoscape-Ready GraphML

Each phase exports the graph in two complementary formats. The CSV edge list normalizes orientation so `viral_protein` and `host_protein` columns are unambiguous regardless of internal node insertion order, and flattens the aggregated `motif_classes` list and `pathways` set into semicolon-joined strings. For interactive exploration, the graph is copied, its non-primitive attributes stringified the same way, and written via `nx.write_graphml` — Phase 3 annotates this artifact explicitly "for Cytoscape". GraphML cannot natively serialize Python lists or sets, which is precisely why the export path performs the copy-and-flatten dance instead of writing `G` directly.

Sources: [interactome_builder.py](/phase3/interactome_builder.py#L950-L981), [interactome_builder.py](/phase3/interactome_builder.py#L1022-L1029), [phase4_complete.py](/phase4/phase4_complete.py#L835-L882)

## Derived Statistics and Downstream Consumers

The interactome is not a terminal artifact — it is the substrate from which all network biology statistics derive. The pivotal derived quantity is `cns_weighted_degree`: for each viral node, the sum of `cns_edge_weight` across all its host neighbors, computed in both metric passes alongside `mean_host_cns_specificity` (mean of neighbor host specificities) and `n_pathways` (size of the union of edge pathway sets). These three per-protein statistics are exactly the ingredients of the composite H1 score in the hypothesis test, while the full centrality vector (degree, betweenness, and in Phase 4 closeness/eigenvector) feeds hub/bottleneck classification. The graph object itself is then consumed unchanged by community detection, heat-diffusion perturbation, and robustness analyses — documented separately in the Network Biology section.

```mermaid
flowchart TB
    G["CNS-Weighted Bipartite Graph"] --> M["compute_network_metrics<br/>cns_weighted_degree,<br/>mean_host_cns_specificity,<br/>n_pathways"]
    G --> H1["Hypothesis Test H1<br/>composite = 0.4·CNS-WD + 0.3·density·CNS-frac + 0.3·diversity"]
    G --> NET["Network Biology Methods<br/>communities · heat diffusion · robustness"]
    G --> EXP["Pathway Enrichment<br/>Fisher exact vs in-graph background"]
    M --> H1
```

Boundary note: the statistical treatment of H1 (Mann-Whitney U, permutation p-values, effect sizes) is covered in [Statistical Hypothesis Testing](20-statistical-hypothesis-testing); the graph-analytic methods consuming this interactome are detailed in [Louvain Community and Hub Analysis](15-louvain-community-and-hub-analysis), [Heat Diffusion Perturbation Modeling](16-heat-diffusion-perturbation-modeling), and [Network Robustness Analysis](17-network-robustness-analysis).

Sources: [interactome_builder.py](/phase3/interactome_builder.py#L445-L493), [interactome_builder.py](/phase3/interactome_builder.py#L588-L614), [phase4_complete.py](/phase4/phase4_complete.py#L104-L157)

## Reading Path

You arrived here from [Domain-Motif Interaction Mapping](13-domain-motif-interaction-mapping), which explains where the viral-protein → host-target assignments on each edge originate; [AlphaFold pLDDT Accessibility Estimation](12-alphafold-plddt-accessibility-estimation) covers the structural plausibility layer that precedes edge creation. The natural next step is [Louvain Community and Hub Analysis](15-louvain-community-and-hub-analysis), the first consumer of the expanded graph, followed by the statistical interpretation pipeline beginning at [Statistical Hypothesis Testing](20-statistical-hypothesis-testing). For artifact provenance, the edge lists produced here surface again in the integration layer described in [Cross-Phase Integration and Reporting](22-cross-phase-integration-and-reporting).
