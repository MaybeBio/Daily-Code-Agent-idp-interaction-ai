

Heat diffusion perturbation modeling is Phase 4's network-perturbation engine — a simplified HotNet2-style analysis that injects unit "heat" at each viral protein in the CNS-weighted bipartite interactome, propagates it across CNS-conductance-weighted edges for a fixed number of diffusion steps, and then asks a single statistical question: *does the terminal heat distribution concentrate in the CNS-annotated host compartment more than chance would predict?* It complements the topology-based analyses (hubs, communities, robustness) with a flow-based, pathway-aware view of viral perturbation pressure.

Sources: [phase4_complete.py](phase4/phase4_complete.py#L1-L11), [phase4_complete.py](phase4/phase4_complete.py#L206-L211)

## Position in the Phase 4 Pipeline

Within `phase4/phase4_complete.py`, heat diffusion is step `[4]` of a ten-step main routine. It consumes the expanded bipartite interactome built in step `[1]` from Phase 2's 627 high-confidence SLiM hits, and its per-seed rankings are promoted into the phase-level summary under the key `perturbation_top_cns_viral`. Unlike the hypothesis test (step `[8]`), which scores viral proteins by composite network properties, heat diffusion scores them by where their perturbation *energy lands* after diffusion through the shared host layer.

```mermaid
flowchart TD
    A["Phase 2 output<br/>slim_hits_high_confidence.csv<br/>(627 SLiM hits)"] --> B["[1] build_expanded_interactome<br/>bipartite graph + cns_edge_weight"]
    B --> C["[2] compute_network_metrics"]
    B --> D["[3] hub_bottleneck_analysis"]
    B --> E["[4] heat_diffusion_perturbation<br/>α=0.5, 10 steps, 1000 permutations"]
    E --> F["results/heat_diffusion_perturbation.json"]
    E --> G["plots/heat_diffusion.png"]
    B --> H["[5] community_detection"]
    B --> I["[6] network_robustness"]
    B --> J["[8] hypothesis_test_expanded (H1)"]
    F --> K["phase4_complete_summary.json<br/>perturbation_top_cns_viral (top 5)"]
```

The function is invoked once with the full graph and a `n_permutations=1000` budget, and its console report prints one row per viral protein sorted by descending CNS heat fraction.

Sources: [phase4_complete.py](phase4/phase4_complete.py#L764-L772), [phase4_complete.py](phase4/phase4_complete.py#L885), [phase4_complete.py](phase4/phase4_complete.py#L897-L900)

## Physical Model: Weighted Diffusion on an Undirected Bipartite Graph

The diffusion engine `diffuse_heat` implements a classic discrete-time heat kernel with retention. Each viral seed starts with heat `h = 1.0`; all other nodes start at `0.0`. At every one of the `n_steps = 10` iterations, each node updates as:

```
h'(n) = α·h(n)  +  (1−α) · Σ_{m ∈ N(n)} h(m) · w(n, m) / W(m)

where  α = 0.5  (retention coefficient)
       w(n, m) = cns_edge_weight of edge (n, m), fallback 0.01
       W(m)    = Σ_{k ∈ N(m)} w(m, k)   (total conductance around neighbor m)
```

Each node therefore **retains half its heat locally** and redistributes the other half to its neighbors in proportion to each incident edge's share of the neighbor's total conductance. Critically, after every step the entire heat vector is **L1-renormalized to sum to 1.0** (`heat = {n: v / total ...}`), which makes heat a conserved probability mass rather than a dissipating physical quantity — the fraction lost to rounding is absorbed and the total is pinned at unity regardless of step count.

> [!TIP]
> Because mass is renormalized to 1.0 at every step, absolute heat values are directly comparable **across seeds** (all distributions live on the same simplex), and `cns_heat_fraction` is the only scale-free summary statistic. With α = 0.5, only 0.5¹⁰ ≈ 0.1% of the seed's own heat remains local after 10 steps, so the terminal distribution is dominated by multi-hop flow through the shared host layer — effectively a smoothed, CNS-weighted neighborhood ranking.

Sources: [phase4_complete.py](phase4/phase4_complete.py#L212-L213), [phase4_complete.py](phase4/phase4_complete.py#L215-L240), [phase4_complete.py](phase4/phase4_complete.py#L226-L234), [phase4_complete.py](phase4/phase4_complete.py#L235-L239)

## Edge Conductivity: The `cns_edge_weight` Substrate

Heat does not flow uniformly — every edge carries a conductance precomputed at graph construction time as the product of two orthogonal Phase 2/Phase 3 signals:

```
cns_edge_weight = ml_score × cns_specificity
cns_specificity = log1p(brain_tpm) / log1p(350)
```

`ml_score` is the composite SLiM score from the expanded ELM + ML scoring pipeline, and `brain_tpm` is GTEx v8 brain expression (e.g., YWHAG at 350 TPM saturates `cns_specificity ≈ 1.0`). The log1p compression with a fixed 350-TPM ceiling maps expression onto a [0, 1] scale, so conductance is high only where a **strong motif prediction meets a highly expressed host**. Edges shared by multiple SLiM hits accumulate `n_slims` and take the maximum `ml_score`, meaning conductance reflects the best-supported interaction channel rather than raw motif multiplicity.

Sources: [phase4_complete.py](phase4/phase4_complete.py#L83-L100), [phase4_complete.py](phase4/phase4_complete.py#L66-L67), [interactome_builder.py](phase3/interactome_builder.py#L272-L280)

## The CNS / Non-CNS Compartment Partition

After diffusion terminates, the host layer is partitioned into two compartments using the node attribute `cns_go_score`, computed at node creation as the **maximum** CNS-GO weight over the host's annotated biological processes:

```python
cns_host     = [n for n in host_nodes if G.nodes[n].get("cns_go_score", 0) >= 2.0]
non_cns_host = [n for n in host_nodes if G.nodes[n].get("cns_go_score", 0) <  2.0]
```

The `CNS_GO_TERMS` scale imported from the Phase 3 interactome builder assigns curated weights per GO term:

| Weight tier | GO terms (representative) | Biological scope |
|---|---|---|
| 3.0 | GO:0007399, GO:0007268, GO:0050804, GO:0008088 | Nervous system development, synaptic transmission, axo-dendritic transport |
| 2.5 | GO:0006914, GO:0000045, GO:0016236, GO:0010506 | Autophagy and autophagosome assembly family |
| 2.0 | GO:0006915, GO:0043066, GO:0097194, GO:0045087, GO:0032481, GO:0043123 | Apoptosis, innate immunity, interferon, NF-κB signaling |
| 1.5 | GO:0006470 | Protein dephosphorylation |
| 1.0 | GO:0007165 | Generic signal transduction |

The ≥ 2.0 cutoff admits the neuro-developmental, autophagy, apoptosis, and immune tiers into the "CNS compartment" while excluding generic signaling (1.0) and dephosphorylation (1.5).

> [!TIP]
> The compartment is defined by **GO annotation**, not by expression — these are two deliberately orthogonal CNS metrics. This produces a counterintuitive but verifiable consequence in the results: YWHAG, a top-3 heat recipient in every seed, is annotated only with signal transduction (score 1.0) and therefore counts as *non-CNS*, depressing `cns_heat_fraction` while its high TPM (350) simultaneously maximizes the edge conductance feeding it. Heat capture and compartment membership are governed by different signals.

Sources: [phase4_complete.py](phase4/phase4_complete.py#L249-L250), [phase4_complete.py](phase4/phase4_complete.py#L69-L75), [interactome_builder.py](phase3/interactome_builder.py#L233-L250), [interactome_builder.py](phase3/interactome_builder.py#L156-L230)

## Null Model: Label Permutation and One-Sided Significance

For each viral seed, significance is assessed by a **node-label permutation test** on the precomputed heat vector:

1. Sample `len(cns_host)` hosts uniformly at random (without replacement) from *all* host nodes — 1000 draws from `np.random.RandomState(42)`.
2. Sum heat over each random subset to build the null distribution `random_cns_sums`.
3. Compute the z-score against the null, and a one-sided empirical p-value counting draws that meet or exceed the observed CNS heat sum:

```python
z_score  = (cns_heat_sum − mean(random_cns_sums)) / max(std(random_cns_sums), 1e-10)
p_value  = mean([1 if rs >= cns_heat_sum else 0 for rs in random_cns_sums])
```

Two design properties deserve attention. First, because the diffusion is run **once per seed** and permutations merely resample subsets of the terminal heat vector, the cost is O(11 diffusion runs) plus 11,000 cheap subset-sum evaluations — the expensive physics is never repeated inside the permutation loop. Second, the null tests only whether heat lands preferentially on the CNS-*labeled* set; it does not rewire the graph or perform degree-matched label swaps, so it answers "is the heated set CNS-enriched relative to uniform sampling," not "is the network topology itself unusual."

Sources: [phase4_complete.py](phase4/phase4_complete.py#L255-L263), [phase4_complete.py](phase4/phase4_complete.py#L246-L248)

## Output Schema and Persistence

Each viral seed produces one record in `heat_diffusion_perturbation.json`, persisted in step `[10]` of main():

| Field | Type | Semantics |
|---|---|---|
| `category` | str | `target` (neurovirulence panel) or `control` |
| `cns_heat_sum` | float | Terminal heat mass inside the GO-CNS compartment |
| `non_cns_heat_sum` | float | Complementary mass (two sums ≈ 1.0) |
| `cns_heat_fraction` | float | `cns_heat_sum / (cns + non_cns)` — canonical ranking statistic |
| `z_score` | float | Standardized enrichment vs. the permuted-label null |
| `permutation_p` | float | One-sided empirical p (0.0 ⇒ observed exceeds all 1000 draws) |
| `top_heated_hosts` | list | Top 10 `(host, heat)` pairs, sorted descending |

The top-5 `(protein, cns_heat_fraction, z_score)` ranking is also embedded in `phase4_complete_summary.json` under `perturbation_top_cns_viral`, giving downstream consumers a condensed perturbation leaderboard.

Sources: [phase4_complete.py](phase4/phase4_complete.py#L266-L274), [phase4_complete.py](phase4/phase4_complete.py#L862-L863), [phase4_complete.py](phase4/phase4_complete.py#L897-L900)

## Observed Results and Interpretation

The persisted results show that **every viral seed** — targets and controls alike — achieves strong, genome-wide-significant CNS heat concentration:

| Seed | Category | CNS heat fraction | z-score | Permutation p | Leading heated hosts |
|---|---|---|---|---|---|
| ICP34.5 | target | 0.3570 | 5.241 | 0.0 | FYN, GSK3B, YWHAG, YWHAZ, YWHAB |
| US3 | target | 0.3534 | 5.114 | 0.0 | GSK3B, YWHAG, USP7, YWHAZ, FYN |
| pUL37 | target | 0.3533 | 5.083 | 0.0 | USP7, CSNK2A1, GSK3B, YWHAG, YWHAZ |
| ICP8_UL29 | control | 0.3672 | 5.236 | 0.0 | GABARAP, MAP1LC3B, GSK3B, YWHAG, KPNA1 |

Two verifiable patterns emerge. First, the heated-host layer is highly recurrent: 14-3-3 isoforms (YWHAG/YWHAZ/YWHAB), GSK3A/B, FYN, USP7, and NCK1 dominate nearly every seed's top-10 — the heat distribution is hub-structured, seeded from whichever viral proteins plug into that shared signaling core. Second, the control protein ICP8_UL29 actually posts the *highest* CNS heat fraction (0.3672), driven by autophagy receptors GABARAP/MAP1LC3B. The honest reading is that this metric measures the **CNS wiring bias of the shared host hub architecture** — statistically robust (all z ≈ 5.1–5.2, p = 0.0) but not, by itself, a target-vs-control discriminator; separating neurovirulence proteins requires the composite H1 score of the hypothesis test.

Sources: [heat_diffusion_perturbation.json](phase4/results/heat_diffusion_perturbation.json#L1-L51), [heat_diffusion_perturbation.json](phase4/results/heat_diffusion_perturbation.json#L52-L101), [heat_diffusion_perturbation.json](phase4/results/heat_diffusion_perturbation.json#L102-L151), [heat_diffusion_perturbation.json](phase4/results/heat_diffusion_perturbation.json#L152-L158)

The publication plot renders these results as a two-panel figure: panel A ranks all viral proteins by CNS heat fraction (red = targets, blue = controls), and panel B plots z-scores against the z = 1.96 significance line — visually confirming that every seed clears genome-wide significance.

![Heat diffusion results — CNS heat fraction and z-scores per viral seed](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase4/plots/heat_diffusion.png?raw=true)

Sources: [phase4_complete.py](phase4/phase4_complete.py#L630-L660), [phase4_complete.py](phase4/phase4_complete.py#L827-L828)

## Relationship to HotNet2 and Design Simplifications

The docstring explicitly frames this as a "simplified HotNet2." The comparison below locates exactly where fidelity was traded for tractability:

| Aspect | HotNet2 (original) | This implementation |
|---|---|---|
| Heat source | Gene-level scores (e.g., mutation frequency) on one network | Unit heat re-seeded per viral protein (one diffusion run per seed) |
| Graph substrate | Genome-wide protein–protein interaction network | CNS-weighted, undirected bipartite viral–host interactome |
| Diffusion operator | Insulating diffusion / random walk with restart (tuned β) | Fixed α = 0.5 retention, 10 steps, per-step L1 renormalization |
| Null model | Permutation of heat scores over degree-matched gene sets | Uniform label permutation on the terminal heat vector (seeded RNG) |
| Output unit | Significantly heated connected subnetworks | Per-seed compartment fractions, z/p, top-10 heated hosts |

The practical consequence for an advanced consumer: hot subnetwork *discovery* (HotNet2's core deliverable) is out of scope here; what this module delivers is a per-seed **compartment enrichment statistic** with a reproducible null. Reproducibility is guaranteed by the fixed seed — and, because `RandomState(42)` is re-instantiated inside the per-viral loop, every protein is evaluated against the *identical* draw set, making cross-protein z-score comparisons effectively paired.

Sources: [phase4_complete.py](phase4/phase4_complete.py#L206-L211), [phase4_complete.py](phase4/phase4_complete.py#L256-L258)

## Where to Go Next

Heat diffusion is one of three complementary network-biology lenses in Phase 4. To continue along the pipeline, proceed to [Network Robustness Analysis](17-network-robustness-analysis) for the attack-tolerance perspective on the same expanded graph, or revisit the upstream substrate in [CNS-Weighted Bipartite Interactome](14-cns-weighted-bipartite-interactome) to understand how `cns_edge_weight` conductances are assembled. For how these perturbation results feed the inferential machinery, see [Statistical Hypothesis Testing](20-statistical-hypothesis-testing); for the topology-centric sibling analysis, see [Louvain Community and Hub Analysis](15-louvain-community-and-hub-analysis).
