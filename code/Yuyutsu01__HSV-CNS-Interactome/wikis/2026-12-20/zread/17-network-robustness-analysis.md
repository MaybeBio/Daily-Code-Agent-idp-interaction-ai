

Network robustness analysis answers a structural question about the CNS-weighted interactome: *how much of the network survives when its most important nodes are knocked out?* This page documents the implementation in `phase4/phase4_complete.py`, which simulates three removal strategies — degree-targeted attack, betweenness-targeted attack, and random failure — and tracks the collapse of the largest connected component (LCC) as up to 50% of nodes are deleted. The analysis runs as step [6] of the Phase 4 pipeline and produces `phase4/results/network_robustness.json` plus the publication figure `network_robustness.png` (manuscript Figure S2).

Sources: [phase4_complete.py](phase4/phase4_complete.py#L1-L11), [phase4_complete.py](phase4/phase4_complete.py#L784-L789)

## Position in the Phase 4 Pipeline

The robustness analysis consumes the expanded CNS-weighted bipartite interactome built earlier in the same run: 627 high-confidence SLiM hits from Phase 2 are assembled into a graph of 190 nodes (11 viral, 179 host) and 614 edges. Before robustness is measured, the pipeline has already computed per-node metrics (degree, betweenness, eigenvector centrality), hub/bottleneck rankings, heat diffusion, and communities — so robustness is the fourth structural lens applied to the identical graph object `G`. Because it reads only topology (no edge weights), it is the cheapest analysis in the module and serves as a topology-only sanity check on hub dependency.

```mermaid
flowchart LR
    A["phase2/results/slim_hits_high_confidence.csv<br/>(627 hits)"] --> B["build_expanded_interactome<br/>190 nodes · 614 edges"]
    C["phase1/results/disorder_summary_v3.json"] --> B
    B --> S2["steps 2-5:<br/>metrics · hubs · heat · communities"]
    B --> D["network_robustness(G)<br/>step 6"]
    D --> E["results/network_robustness.json"]
    D --> F["plots/network_robustness.png"]
```

Sources: [phase4_complete.py](phase4/phase4_complete.py#L728-L741), [phase4_complete_summary.json](phase4/results/phase4_complete_summary.json#L2-L8), [manuscript_draft.md](manuscript/manuscript_draft.md#L95-L97)

## The Robustness Metric: Residual Largest Connected Component

The single response variable is `largest_component_fraction`: the size of the largest connected component divided by the number of nodes *remaining in the graph*. This distinction matters for interpretation — the denominator is the post-removal node count, not the original 190, so the metric measures the internal cohesion of the surviving subgraph rather than how much of the original network is still interconnected. A guard clause returns 0 for an empty graph, which is reachable at high removal fractions on the residual components. For this interactome the intact graph is fully connected (`original_lcc_fraction = 1.0`), so every curve starts at 1.0 by construction.

> [!TIP]
> Because the metric normalizes by surviving nodes, a value of 0.0197 at 20% removal means the surviving 152 nodes retain a largest component of only ~3 nodes — near-total fragmentation. Reading these numbers as "2% of the network lost" would invert their meaning.

Sources: [phase4_complete.py](phase4/phase4_complete.py#L330-L336), [network_robustness.json](phase4/results/network_robustness.json#L54)

## Three Attack Strategies Compared

The function `network_robustness(G)` (lines 328-375) contrasts targeted attack against random failure, the canonical experiment for detecting hub-dependent (scale-free-like) topology. Degree-targeted removal deletes the highest-degree nodes first — hubs whose loss severs the most edges. Betweenness-targeted removal deletes bridge nodes that carry many shortest paths, typically fragmenting the network by cutting inter-module connections. Random removal samples uniform node sets as a null model. All rankings are computed **once** on the intact graph and applied as static prefix slices; betweenness is obtained via a single `nx.betweenness_centrality(G)` call (NetworkX Brandes algorithm, O(V·E)) rather than recomputed after each deletion.

| Strategy | Ranking basis | Adaptive re-ranking | Trials per fraction | Determinism |
|---|---|---|---|---|
| Targeted (degree) | `G.degree(n)` descending | No — static ranking | 1 | Deterministic |
| Targeted (betweenness) | `nx.betweenness_centrality` descending | No — static ranking | 1 | Deterministic |
| Random | Uniform choice, no replacement | n/a | 20, averaged | Seeded (`RandomState(42)`) |

Sources: [phase4_complete.py](phase4/phase4_complete.py#L338-L367), [manuscript_draft.md](manuscript/manuscript_draft.md#L95-L97)

## Algorithm Walkthrough

The sweep iterates over `np.arange(0, 0.55, 0.05)` — eleven fractions from 0.00 to 0.50. At each fraction, `n_remove = int(frac * 190)` nodes are deleted from three independent deep copies of the graph (`G.copy()`), so attack strategies never contaminate each other. Targeted strategies slice the precomputed rankings; the random strategy draws 20 independent removal sets and averages the resulting LCC fractions. The emitted dictionary serializes the four parallel arrays plus the baseline LCC fraction, rounded to 4 decimals.

```mermaid
flowchart TD
    R0["Precompute on intact graph:<br/>degree sort + betweenness centrality"] --> FR["For each fraction f in 0.00 .. 0.50 step 0.05"]
    FR --> T1["Copy G → remove top n = f·N by degree<br/>→ residual LCC fraction"]
    T1 --> T2["Copy G → remove top n by betweenness<br/>→ residual LCC fraction"]
    T2 --> T3["20 trials: remove n random nodes<br/>seed 42 → mean residual LCC fraction"]
    T3 --> AGG["Assemble three 11-point curves"]
    AGG --> OUT["network_robustness.json + network_robustness.png"]
```

| Parameter | Value | Code |
|---|---|---|
| Removal fractions | 0.00–0.50, step 0.05 (11 points) | `np.arange(0, 0.55, 0.05)` |
| Random trials | 20 per fraction, averaged | `for _ in range(20)` |
| Random seed | 42 (`np.random.RandomState`) | re-instantiated per fraction |
| Overflow guard | `min(n_remove, G.number_of_nodes())` | random-removal sizing |

> [!TIP]
> The `RandomState(42)` instance is created *inside* the fraction loop, so the first random trial of every fraction draws from the same stream position — results are exactly reproducible, and trial 1 shares a sampling prefix across all eleven fractions. This is intentional determinism, not a statistical flaw, but be aware of it if you extend the trial count.

Sources: [phase4_complete.py](phase4/phase4_complete.py#L342-L375)

## Reading the Results: Hub-Driven Collapse

The stored curves show the classic fragile-hub signature. Removing just 5% of nodes under either targeted strategy collapses the residual LCC from 1.0 to 0.1215, while random removal barely dents it (0.9804). By 20% removal, targeted attacks have shattered the network (residual LCC ≈ 0.02, i.e., components of a few nodes), whereas random failure leaves over 91% of surviving nodes still connected. The two targeted curves are *identical* through 20% removal — in this bipartite graph the top-degree hubs (the viral proteins and their best-connected host partners) are also the top-betweenness bridges — and only diverge beyond 25%, where the static betweenness ranking loses destructive power faster than the degree ranking. Random degradation stays graceful even at 50% removal (0.7853).

| Fraction removed | Targeted (degree) | Targeted (betweenness) | Random (20-trial mean) |
|---|---|---|---|
| 0.05 | 0.1215 | 0.1215 | 0.9804 |
| 0.10 | 0.0409 | 0.0409 | 0.9573 |
| 0.20 | 0.0197 | 0.0197 | 0.9145 |
| 0.30 | 0.0075 | 0.0226 | 0.8861 |
| 0.50 | 0.0105 | 0.0316 | 0.7853 |

The manuscript interprets this as confirmation that the interactome's connectivity is concentrated in a small set of central nodes, with targeted removal of high-centrality nodes degrading the largest component far more rapidly than random loss. Note the methodological nuance: the `main()` runner prints the 20%-removal checkpoint (`robustness['...'][4]`) as a quick console sanity check after every run.

![Network Robustness: Targeted vs Random Attack — manuscript Figure S2](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/manuscript/figures/FigureS2_network_robustness.png?raw=true)

Sources: [network_robustness.json](phase4/results/network_robustness.json#L15-L53), [manuscript_draft.md](manuscript/manuscript_draft.md#L155-L157), [phase4_complete.py](phase4/phase4_complete.py#L785-L789)

## Output Artifacts

Two artifacts land in `phase4/`: the JSON result and the matplotlib figure. The plot draws all three curves on one axes — red circles for degree attack, blue squares for betweenness attack, and a green dashed triangle line for the random mean — with the y-axis fixed to (0, 1.05) so runs are visually comparable, saved at 200 dpi. The JSON schema is a flat mapping of four parallel 11-element arrays plus a scalar baseline, dumped with `json.dump(..., indent=2, default=str)`.

| JSON key | Type | Meaning |
|---|---|---|
| `fractions_removed` | `float[11]` | Sweep grid, 0.00 → 0.50 |
| `lcc_targeted_degree` | `float[11]` | Residual LCC under degree attack |
| `lcc_targeted_betweenness` | `float[11]` | Residual LCC under betweenness attack |
| `lcc_random_avg` | `float[11]` | Mean residual LCC over 20 random trials |
| `original_lcc_fraction` | `float` | LCC fraction of intact graph (1.0 — fully connected) |

Sources: [phase4_complete.py](phase4/phase4_complete.py#L369-L375), [phase4_complete.py](phase4/phase4_complete.py#L612-L627), [phase4_complete.py](phase4/phase4_complete.py#L872-L873)

## Reproducibility and Implementation Notes

All stochastic components are pinned to seed 42, consistent with the project-wide reproducibility policy (fixed seeds for every stochastic procedure). Computational cost is dominated by the single betweenness computation — negligible at 190 nodes but worth noting if the pattern is reused on larger graphs, where adaptive (recompute-after-each-removal) attack models are the more rigorous alternative and materially change results on assortative networks. The static-ranking design here trades that rigor for a single O(V·E) pass and clean prefix-slice semantics, and graph deep copies per strategy keep each fraction's measurement independent of prior deletions.

Sources: [phase4_complete.py](phase4/phase4_complete.py#L339-L367), [manuscript_draft.md](manuscript/manuscript_draft.md#L119-L122)

## Related Analyses and Next Steps

Robustness complements the other two network-perturbation views in Phase 4: hub identification tells you *who* the attack targets are before they are removed, and heat diffusion models *where* the influence of a node removal spreads. To continue the deep dive, read [Louvain Community and Hub Analysis](15-louvain-community-and-hub-analysis) for the centrality rankings that feed the targeted attacks, [Heat Diffusion Perturbation Modeling](16-heat-diffusion-perturbation-modeling) for the weighted, diffusion-based counterpart, and [CNS-Weighted Bipartite Interactome](14-cns-weighted-bipartite-interactome) for how the underlying graph and its `cns_edge_weight`s are constructed. The downstream hypothesis pipeline that consumes this interactome continues in [Statistical Hypothesis Testing](20-statistical-hypothesis-testing).
