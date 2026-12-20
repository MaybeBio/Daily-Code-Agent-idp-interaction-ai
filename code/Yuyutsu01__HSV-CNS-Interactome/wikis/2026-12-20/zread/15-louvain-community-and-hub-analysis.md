

This page documents the two **network topology analyses** implemented in Phase 4 of the HSV-CNS-Interactome pipeline: modularity-based community detection and hub/bottleneck identification. Both operate on the CNS-weighted bipartite interactome — 190 nodes (11 viral, 179 host) connected by 614 SLiM-mediated edges derived from the 627 high-confidence Phase-2 motif hits — and both are implemented in a single module, `phase4/phase4_complete.py`, executed as steps `[3]` and `[5]` of the `main()` orchestration. Together they answer two complementary structural questions: *which nodes concentrate connectivity and information flow* (hub analysis), and *which functional modules has the virus partitioned into* (community detection).

A precision note for advanced readers: although this analysis belongs to the Louvain modularity-optimization family, the implementation uses **networkx's greedy modularity maximization (Clauset–Newman–Moore)** cross-validated with **label propagation**, not the multi-level local-moving Louvain heuristic. The module docstring states this explicitly. The distinction matters for reproducibility and complexity expectations on larger graphs.

Sources: [phase4_complete.py](/phase4/phase4_complete.py#L1-L11), [phase4_complete_summary.json](/phase4/results/phase4_complete_summary.json#L1-L19)

## Position in the Phase 4 Dataflow

Both analyses consume the same in-memory `networkx.Graph` object `G` built by `build_expanded_interactome()`, where every edge carries a `cns_edge_weight = ml_score × cns_specificity` (CNS specificity is `log1p(brain_tpm)/log1p(350)`, normalized against a 350 TPM ceiling). The shared metric substrate — degree, betweenness, closeness, and eigenvector centrality plus CNS-weighted degree — is computed once in `compute_network_metrics()` and reused by the hub classifier. Community detection then reads the same graph independently, so the two analyses are **parallel consumers of one graph, not sequential stages**:

```mermaid
flowchart TD
    A["slim_hits_high_confidence.csv<br/>(627 Phase-2 SLiM hits)"] --> B["build_expanded_interactome()<br/>Bipartite G: 190 nodes / 614 edges<br/>edge weight = ml_score × cns_specificity"]
    B --> C["compute_network_metrics()<br/>degree · betweenness · closeness ·<br/>eigenvector + CNS-weighted degree"]
    C --> D["hub_bottleneck_analysis()<br/>per-partition 75th-percentile thresholds"]
    C --> E["community_detection()<br/>greedy modularity (CNM)<br/>+ label propagation cross-check"]
    D --> F["hub_bottleneck_analysis.json<br/>6 classification buckets"]
    E --> G["community_detection.json<br/>4 communities, Q = 0.2381"]
    C --> H["network_metrics_expanded.csv"]
    B --> I["interactome_expanded.graphml"]
```

Sources: [phase4_complete.py](/phase4/phase4_complete.py#L43-L101), [phase4_complete.py](/phase4/phase4_complete.py#L757-L782)

## The Centrality Substrate

Before either classification runs, `compute_network_metrics()` (lines 104–157) computes four canonical centrality measures over the **unweighted** graph topology: raw degree, normalized degree centrality, betweenness centrality, closeness centrality, and eigenvector centrality (via power iteration with `max_iter=500`). Eigenvector centrality is the only measure with a failure path — a `PowerIterationFailedConvergence` exception is caught and every node falls back to `0.0`, which downstream consumers must treat as "undefined" rather than "peripheral."

For viral nodes only, the metric record is augmented with bipartite-projected quantities: `cns_weighted_degree` (sum of `cns_edge_weight` across host neighbors), `mean_host_cns_specificity`, `n_pathways` (union of pathway labels over incident edges — the pathway diversity term later reused by Hypothesis H1), and `n_host_targets`. Host nodes instead carry expression-derived attributes (`brain_tpm`, `cns_specificity`, `cns_go_score`). This asymmetric enrichment is deliberate: only viral proteins are scored as *actors* targeting host machinery.

> [!TIP]
> All four centralities run on the unweighted graph — `cns_edge_weight` never enters degree or betweenness computation. CNS weighting lives exclusively in `cns_weighted_degree`. If you need weight-aware topological measures, you must pass the `weight` parameter explicitly; none of the Phase 4 topology calls do.

Sources: [phase4_complete.py](/phase4/phase4_complete.py#L104-L157), [phase4_complete.py](/phase4/phase4_complete.py#L110-L113)

## Hub and Bottleneck Classification Logic

`hub_bottleneck_analysis()` (lines 160–203) implements the Yu–Gerstein-style operational definitions: **hubs** are nodes of high degree, **bottlenecks** are nodes of high betweenness, and proteins occupying both classes are the highest-value perturbation targets. Classification is threshold-based — a node qualifies when its degree (or betweenness) is at or above the **75th percentile** of its own partition.

The per-partition thresholding is architecturally essential rather than incidental. In a bipartite SLiM interactome, viral proteins are connector nodes bridging dozens of host targets (degrees 65–120), while host proteins connect only to viral partners (degrees ≤ 10). A single global percentile would mechanically promote every viral protein to hub status and classify essentially no host protein. Partitioning the percentile computation — separate `deg_threshold_viral`/`deg_threshold_host` and `betw_threshold_viral`/`betw_threshold_host` values — keeps both classifications biologically meaningful.

```mermaid
flowchart TD
    N["Node n (partition: viral | host)"] --> Q1{"degree ≥ P75<br/>of own partition?"}
    Q1 -- "yes" --> Q2{"betweenness ≥ P75<br/>of own partition?"}
    Q2 -- "yes" --> HB["hub_bottlenecks<br/>(highest-priority targets)"]
    Q2 -- "no" --> H["hubs"]
    Q1 -- "no" --> Q3{"betweenness ≥ P75<br/>of own partition?"}
    Q3 -- "yes" --> B["bottlenecks"]
    Q3 -- "no" --> X["unclassified"]
```

Each qualifying entry records `protein`, `degree`, `betweenness`, plus `category` for viral nodes and `brain_tpm` for host nodes, and the six result buckets are sorted by descending degree before serialization. Notably, an empty bucket is preserved (e.g., `host_bottlenecks: []` in the output), so consumers can distinguish "no qualifying nodes" from missing data.

> [!TIP]
> Thresholds are computed from the passed-in `metrics` dict, which is ordered by insertion over `G.nodes(data=True)` — deterministic on CPython 3.7+, so percentile results are reproducible run-to-run. If you re-run with a modified graph build, viral/host degree distributions shift and the P75 cutoffs move with them; hub labels are not stable across interactome versions.

Sources: [phase4_complete.py](/phase4/phase4_complete.py#L160-L203)

## Observed Viral Hub Structure

The viral partition yields a clean four-way split. Two control-category regulatory proteins — **ICP22_US1** and **ICP27_UL54** — qualify as dual hub-bottlenecks, with ICP22 dominating the topology (degree 120, betweenness 0.3831, roughly 2.2× the betweenness of any other viral node). **UL42** qualifies as a hub alone, and **VP16_UL48** as a bottleneck alone — the latter is the canonical example of a node that routes flow (high betweenness) without concentrating raw connectivity.

| Viral protein | Degree | Betweenness | Classification |
|---|---|---|---|
| ICP22_US1 | 120 | 0.3831 | hub + bottleneck |
| ICP27_UL54 | 84 | 0.1845 | hub + bottleneck |
| UL42 | 70 | 0.1464 | hub only |
| VP16_UL48 | 65 | 0.1725 | bottleneck only |

On the host side, hubs at the ≤10-degree ceiling include antigen-presentation machinery (**TAP1/TAP2**, degree 6), the casein-kinase family (**CSNK1A1/D/E**, degree 5), and matrix metalloproteinases (**MMP2/9/14**, degree 5), while the hub-bottleneck bucket is led by **PRKCA** and **PIN1** (degree 10, betweenness 0.0124) and **CASP3** (degree 9). The empty `host_bottlenecks` bucket reflects the star-topology of the bipartite projection: host nodes lack alternative shortest paths to intermediate on.

Sources: [hub_bottleneck_analysis.json](/phase4/results/hub_bottleneck_analysis.json#L1-L31), [hub_bottleneck_analysis.json](/phase4/results/hub_bottleneck_analysis.json#L32-L100)

## Community Detection: Two Complementary Methods

`community_detection()` (lines 279–325) runs two independent partitioners on the full graph and reports both counts, treating greedy modularity as the primary result:

- **Greedy modularity maximization** (`nx.community.greedy_modularity_communities`) — the Clauset–Newman–Moore agglomeration that repeatedly merges community pairs yielding the largest modularity gain. This is the method whose partition is fully characterized and serialized.
- **Label propagation** (`nx.community.label_propagation_communities`) — a near-linear-time randomized method used as a structural sanity check.

The headline result: greedy modularity resolves **4 communities** with modularity **Q = 0.2381** (moderately modular — real substructure but far from a decomposable graph), while label propagation collapses the entire network into **1 community**. This divergence is informative: the interactome is a single connected, densely cross-linked component, and the four greedy partitions are coarse modularity-optimal groupings rather than sharply separated modules.

For each greedy community, the summary aggregates: total size, sorted viral and host membership, the **union of pathway labels** harvested from all intra-community viral–host edges, and `mean_cns_specificity` averaged over host members. Communities are sorted by descending size.

Sources: [phase4_complete.py](/phase4/phase4_complete.py#L279-L325), [community_detection.json](/phase4/results/community_detection.json#L1-L5)

## Observed Community Structure

The four communities form a functionally coherent, nearly evenly split partition of the 190-node network. Every viral protein appears in exactly one community, and the pathway aggregates suggest each module corresponds to a distinct manipulation program:

| Community | Size | Viral members | Host count | Mean CNS specificity | Dominant pathway themes |
|---|---|---|---|---|---|
| 0 | 59 | ICP27_UL54, ICP34.5, VP11_12_UL46, VP22_UL49 | 55 | 0.332 | MAPK, PI3K/Akt, PKC, Ras/Rho, autophagy, apoptosis, inflammasome |
| 1 | 57 | ICP22_US1, UL42 | 55 | 0.217 | 14-3-3, JAK/STAT, calcium/CaMK, chromatin, synaptic adhesion, interferon |
| 2 | 41 | VP16_UL48, pUL37 | 39 | 0.195 | Ubiquitin/HECT E3 ligases, Hippo, TGF-β, AMPK, innate immunity, vesicle trafficking |
| 3 | 33 | ICP8_UL29, US3, gD_US6 | 30 | 0.170 | NF-κB, TLR, antigen presentation, Notch, Wnt, glycosylation, translation |

Two patterns deserve attention. First, **mean CNS specificity decreases monotonically with community rank by size** (0.332 → 0.217 → 0.195 → 0.170): the largest community — anchored by the immune-evasion proteins ICP34.5 and ICP27 — is also the most CNS-enriched, consistent with neurotropic targeting concentrated in one module. Second, communities 1 and 2 jointly contain all four dual-role hub/bottleneck-adjacent proteins identified above, confirming that the highest-centrality viral nodes are the structural bridges whose removal would fragment the community map (verified behaviorally by the removal experiments covered in [Network Robustness Analysis](17-network-robustness-analysis)).

Sources: [community_detection.json](/phase4/results/community_detection.json#L6-L98), [community_detection.json](/phase4/results/community_detection.json#L99-L261), [community_detection.json](/phase4/results/community_detection.json#L262-L326)

## Serialization and Output Artifacts

Both analyses persist through the step-`[10]` save block. One deliberate asymmetry exists: the full `community_map` (node → community index dict) is computed in memory but **filtered out before JSON serialization** (`{k: v for k, v in communities.items() if k != "community_map"}`), keeping the artifact file focused on aggregate summaries. Node-level membership must be reconstructed from the sorted `viral_proteins`/`host_proteins` arrays in `community_detection.json`. The exported GraphML likewise carries no community attribute, since `community_detection()` never annotates `G` in place.

| Artifact | Content | Producer |
|---|---|---|
| `community_detection.json` | Method names, `n_communities_greedy`=4, `n_communities_lpa`=1, `modularity_greedy`=0.2381, per-community membership/pathways/CNS means | `community_detection()` |
| `hub_bottleneck_analysis.json` | Six buckets: `{viral,host} × {hubs, bottlenecks, hub_bottlenecks}` with degree/betweenness per entry | `hub_bottleneck_analysis()` |
| `network_metrics_expanded.csv` | Per-node centrality vector + CNS-derived metrics (list fields joined with `;`) | `compute_network_metrics()` |
| `interactome_expanded.graphml` | Full annotated graph; edge `pathways`/`motif_classes` serialized as joined strings | `main()` export block |
| `phase4_complete_summary.json` | Digest: network cardinality, community count + Q, plus H1 statistics | `main()` summary block |

Sources: [phase4_complete.py](/phase4/phase4_complete.py#L865-L882), [phase4_complete.py](/phase4/phase4_complete.py#L884-L899), [phase4_complete_summary.json](/phase4/results/phase4_complete_summary.json#L16-L19)

## Where This Fits in the Analysis Chain

Hub/bottleneck labels feed forward in two directions: the centrality fields (`betweenness_centrality`, `eigenvector_centrality`) enter the per-protein feature vectors consumed by the expanded Hypothesis H1 test, and the same degree/betweenness rankings drive the targeted-removal strategies in [Network Robustness Analysis](17-network-robustness-analysis). The community partition, meanwhile, provides the module-level functional context that Phase 5 uses when asking whether individual SLiMs act as intra-module or inter-module "switches" — see [Heat Diffusion Perturbation Modeling](16-heat-diffusion-perturbation-modeling) for how seeded heat spreads through these same weighted edges, and [Competitive Switch Decision Tree](18-competitive-switch-decision-tree) for the downstream classification.