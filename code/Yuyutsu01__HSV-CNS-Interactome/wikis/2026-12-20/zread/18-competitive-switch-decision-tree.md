

This page documents the two-stage decision machinery that converts raw SLiM co-occurrence data into classified, confidence-scored molecular switch candidates. The implementation spans two modules: a **candidate gate** in Phase 3 that decides whether a SLiM pair qualifies as a competition event, and an **eight-criteria scoring rubric** in Phase 5 that assigns confidence tiers, functional categories, and literature anchors. All thresholds, weights, and observed distributions below are extracted directly from the source and result artifacts — no inferred behavior is documented.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L1-L10), [phase3_structural.py](phase3/phase3_structural.py#L268-L281)

## Architectural Overview

The switch-calling logic is deliberately split across pipeline stages so that expensive structural inference happens once (Phase 3), while classification and statistical evaluation remain independently rerunnable (Phase 5). Phase 5's `main()` loads four upstream artifacts — `competitive_accessibility.csv`, `slim_exposure_estimates.csv`, `slim_conservation.csv`, and `slim_hits_high_confidence.csv` — and drives them through the decision tree in a linear sequence: gate → rubric → minimum-criteria filter → category assignment → validation annotation → hypothesis tests → persistence.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L511-L534)

```mermaid
flowchart TD
    A["Phase 2: high-confidence SLiM hits<br/>(slim_hits_high_confidence.csv)"] --> B["Phase 3: exposure estimates<br/>(Emini + IUPred3 + pLDDT + disorder propensity)"]
    B --> C{"Stage 1 GATE<br/>is_switch_candidate"}
    C -->|"competition > 0.35<br/>classes differ<br/>targets/pathways differ<br/>overlap > 0 OR dist ≤ 10"| D["Stage 2 RUBRIC<br/>8 criteria, max 16 pts"]
    C -->|"any condition fails"| X["Discarded pair"]
    D --> E{"≥ 3 criteria met?"}
    E -->|"no"| X
    E -->|"yes"| F["Stage 3 CATEGORY<br/>first-match on pathway sets"]
    F --> G["Stage 4 VALIDATION<br/>known mechanism +3 pts"]
    G --> H{"confidence = raw/16"}
    H -->|"≥ 0.5"| I["High tier"]
    H -->|"≥ 0.3"| J["Medium tier"]
    H -->|"< 0.3"| K["Low tier"]
    I & J & K --> L["H2: switch density<br/>Mann-Whitney U"]
    I & J & K --> M["H3: CNS fraction<br/>Fisher exact"]
    L & M --> N["switch_candidates.csv<br/>switch_candidates_confident.csv"]
```

The tree is evaluative rather than branching-recursive: every surviving candidate traverses all downstream stages, and tier assignment is a normalized score threshold, not a path through mutually exclusive branches. This design means a single candidate's full provenance — every criterion it satisfied — is recorded in its output row as a semicolon-joined `criteria_met` string, making the tree fully auditable post hoc.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L210-L256), [switch_candidates.csv](phase5/results/switch_candidates.csv#L1-L10)

## Stage 1 — The Competitive Pair Gate (Phase 3)

Before Phase 5 ever runs, `analyze_competitive_accessibility()` in Phase 3 enumerates all SLiM pairs per protein, restricted to hits located inside predicted intrinsically disordered regions (`in_idr == True`). Pair enumeration is O(n²) within each protein: for each pair it computes sequence `distance` (gap between nearest edges) and `overlap` (shared residue span), discarding any pair with distance > 30 and zero overlap. This spatial constraint encodes the biological premise that competition requires the two binding surfaces to be close enough for steric or allosteric interference.

Sources: [phase3_structural.py](phase3/phase3_structural.py#L289-L303)

### Competition Score Composition

The scalar `competition_score` is an additive mixture of four normalized components, theoretically bounded at 1.0:

| Component | Weight | Condition | Rationale |
|---|---|---|---|
| Spatial overlap | 0.4 × (overlap / max_len) | `overlap > 0` | Shared residues → mutually exclusive binding |
| Proximity decay | 0.2 × max(0, 1 − dist/30) | `overlap == 0` | Linear falloff over 30 residues |
| Helix propensity differential | 0.2 × helix_diff | Always | Opposite secondary-structure preferences suggest divergent binding modes |
| Charge opposition | 0.2 × max(0, −charge_product) | Always | Opposite charges compete for the same partner surface |
| Exposure similarity | 0.2 × (1 − exposure_diff) | Always | Similar exposure → simultaneous availability → steric clash |

Sources: [phase3_structural.py](phase3/phase3_structural.py#L306-L324)

> [!TIP]
> The exposure similarity term (1 − exposure_diff) rewards pairs that are *both* exposed, while the overlap term rewards physical collision. The exposure values feeding this term come from the composite formula `0.3×Emini + 0.3×IUPred3 + 0.2×pLDDT_exposure + 0.2×disorder_propensity` — so any recalibration of the exposure model (see [AlphaFold pLDDT Accessibility Estimation](12-alphafold-plddt-accessibility-estimation)) silently shifts this gate's behavior.

### The Four-Conjunct Gate

A pair becomes a switch candidate only when all four conditions hold simultaneously:

| Conjunct | Threshold | Meaning |
|---|---|---|
| `competition_score` | > 0.35 | Above the "moderate competition" boundary (classes: >0.5 strong, >0.3 moderate, >0.15 weak) |
| Motif classes | `slim1_class != slim2_class` | Two instances of the *same* ELM class cannot switch between distinct partners |
| Functional divergence | different targets OR different pathways | The pair must plausibly recruit different host machinery |
| Spatial compatibility | `overlap > 0` OR `distance ≤ 10` | Tighter spatial constraint than the enumeration filter |

Note the strict inequality: a pair scoring exactly 0.35 fails the gate. Also observe that conjuncts 1 and 4 overlap in intent but use different boundaries (0.35 vs 0/10), so the gate is not merely redundant with the score classes.

Sources: [phase3_structural.py](phase3/phase3_structural.py#L326-L349)

## Stage 2 — The Multi-Criteria Confidence Rubric (Phase 5)

`compute_switch_confidence()` is the core decision tree proper. It evaluates eight independent criteria against each gated pair, accumulating integer points into a maximum-16 budget. Each satisfied criterion also appends a mnemonic tag to the `criteria_met` audit trail:

| # | Criterion | Condition | Points | Audit tag |
|---|---|---|---|---|
| 1 | Competition strength | score ≥ 0.5 / ≥ 0.35 / ≥ 0.25 | 3 / 2 / 1 | `strong/moderate/weak_competition` |
| 2 | Overlapping motifs | `overlap > 0` | 2 | `overlapping_motifs` |
| 3 | Proximity | dist ≤ 5 / ≤ 15 | 2 / 1 | `very_proximal` / `proximal` |
| 4 | Motif class divergence | classes differ | 1 | `different_motif_classes` |
| 5 | Cross-pathway | both pathways non-empty and differ | 2 | `cross_pathway` |
| 6 | Literature validation | protein+motif matches known mechanism | 3 | `literature_validated` |
| 7 | Exposure | both scores > 0.6 / either > 0.5 | 2 / 1 | `both_exposed` / `one_exposed` |
| 8 | Conservation | either motif conservation > 0.5 | 1 | `conserved_motif` |

Sources: [phase5_switches.py](phase5/phase5_switches.py#L101-L183)

Exposure and conservation criteria are resolved through prebuilt lookup dictionaries keyed by `(protein, motif_class, position-range)` and `(protein, motif_class)` respectively, constructed from Phase 3's `slim_exposure_estimates.csv` and Phase 2's `slim_conservation.csv`. Missing keys degrade gracefully — absent conservation data defaults to 0 (criterion silently unsatisfied), and Phase 5 proceeds without conservation entirely if the file is missing.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L186-L207), [phase5_switches.py](phase5/phase5_switches.py#L524-L531)

### Normalization and Tier Assignment

The raw score is normalized by the fixed maximum: `confidence = score / 16`, then tiered:

| Tier | Threshold | Equivalent raw score | Population (observed) |
|---|---|---|---|
| High | ≥ 0.5 | ≥ 8 pts | 3,542 switches |
| Medium | ≥ 0.3 | ≥ 5 pts (4.8 rounded by integer arithmetic) | 153 switches |
| Low | < 0.3 | ≤ 4 pts | 0 switches |

A hard inclusion filter in `identify_switches()` additionally requires **at least 3 satisfied criteria** regardless of normalized score, guaranteeing every emitted candidate carries multi-evidence support. Output rows are sorted descending by confidence score, so the top of `switch_candidates.csv` is the rubric's global ranking.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L167-L183), [phase5_switches.py](phase5/phase5_switches.py#L218-L255)

> [!TIP]
> Criteria 2, 3, 4, and 7 substantially re-test what the Phase 3 gate already enforced (overlap/proximity/class divergence/exposure). Consequently, any pair passing the gate starts with a near-guaranteed ≥ 5 raw points — which is why 95.8% of emitted candidates land in the High tier and Low tier is structurally almost unreachable. When interpreting confidence scores, treat them as *relative rankings among gate-survivors*, not absolute evidence strength; discriminating power comes mainly from criteria 5, 6, and 8.

## Stage 3 — Functional Category Assignment

`classify_switch()` maps each pair to one of six biological mechanism categories by checking both pathways against curated pathway sets:

| Category | Pathway set | Observed count | Description |
|---|---|---|---|
| `immune_evasion` | innate_immunity, interferon_signaling, NFkB_innate_immunity, TLR_signaling, antigen_presentation, complement | 792 | Competes with host immune signaling motif |
| `apoptosis_modulation` | apoptosis, ubiquitin_proteasome, caspase, autophagy | 366 | Modulates cell death pathways |
| `neuronal_hijacking` | synaptic_adhesion, calcium_signaling, axonal_transport, synaptic_transmission, neuronal_signaling | 427 | Targets neuron-specific signaling |
| `signaling_rewiring` | MAPK_signaling, Wnt_signaling, PI3K_Akt, CK2_signaling, cell_cycle, cell_signaling | 1,277 | Redirects host signaling cascades |
| `transport_hijacking` | nuclear_transport, Golgi_transport, endocytosis, retrograde_transport, vesicular_transport | 150 | Subverts intracellular transport |
| `transcription_control` | transcription, chromatin_remodeling, RNA_processing, translation, mRNA_regulation | 23 | Modulates gene expression |
| `other` | no set match | 660 | Unassigned |

Classification is **first-match on dictionary iteration order** (insertion order: immune_evasion first, transcription_control last). Since pathway sets are disjoint by construction, the ordering rarely matters in practice — but pairs whose pathway names fall outside all sets deterministically collapse to `other`, and unstandardized pathway strings (e.g., `ubiquitin_signaling` vs the set's `ubiquitin_proteasome`) are the main source of `other` assignments. The full hypothesis framing of these categories is analyzed in [Switch Classification and Known Mechanisms](19-switch-classification-and-known-mechanisms).

Sources: [phase5_switches.py](phase5/phase5_switches.py#L33-L63), [phase5_switches.py](phase5/phase5_switches.py#L89-L98), [phase5_summary.json](phase5/results/phase5_summary.json#L6-L14)

## Stage 4 — Literature Validation Anchor

The rubric's highest-value criterion is a curated lookup of experimentally validated switch mechanisms. Matching a pair's protein and either motif class to a key awards 3 points (the single largest award) and propagates the mechanism string and citation into the output row:

| Protein | Motif class | Mechanism | Reference |
|---|---|---|---|
| ICP34.5 | LIG_PP1_RVXF_1 | Recruits PP1 to dephosphorylate eIF2α, blocking PKR-mediated translation shutoff | He et al., PNAS 1997 |
| ICP34.5 | LIG_ATG8_1 | Binds Beclin-1 to inhibit autophagy, preventing viral clearance | Orvedahl et al., Cell Host Microbe 2007 |
| US3 | MOD_PKA_2 | Kinase mimics PKA to phosphorylate BAD, blocking apoptosis | Cartier et al., J Virol 2003 |
| pUL37 | LIG_TRAF6_1 | Deamidase targets TRAF6/TRAF3 to suppress NF-κB and IRF3 activation | Zhang et al., Cell Host Microbe 2013 |

34 output switches carry literature validation in the final summary. These entries serve a dual role: they calibrate the rubric (validated mechanisms score 0.688–0.938 confidence) and they act as positive controls — the tree reproducing known biology (e.g., US3 PKA/BAD ranking #1 at 0.938) is itself evidence of construct validity.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L65-L86), [switch_candidates.csv](phase5/results/switch_candidates.csv#L2-L9), [phase5_summary.json](phase5/results/phase5_summary.json#L357)

## From Tree Output to Hypothesis Statistics

The tree's emission set feeds two statistical tests defined alongside it (statistical methodology details live in [Statistical Hypothesis Testing](20-statistical-hypothesis-testing) and [Post-Hoc Power Simulation](21-post-hoc-power-simulation); only the switch-specific wiring is covered here). H2 computes per-protein **switch density** (switches ÷ high-confidence SLiM count) over the fixed target set {ICP34.5, US3, pUL37} vs controls, then applies a one-sided Mann-Whitney U. H3 filters switches whose *either* pathway belongs to a five-member CNS pathway set and applies a one-sided Fisher exact test on target-vs-control CNS fractions.

| Test | Comparison | Observed result | Power verdict |
|---|---|---|---|
| H2 (density) | targets 3.625 vs controls 5.888 | U = 5.0, p = 0.9083 | Severely underpowered (23%); MDE = d 2.25 |
| H3 (CNS fraction) | targets 0.169 vs controls 0.142 | OR = 1.23, p = 0.0537 | 100% power for 10-pp difference |

The H2 inversion (controls denser than targets) combined with 23% achieved power means the non-significant result is uninformative rather than negative — a distinction the pipeline explicitly prints via its embedded power report. H3 sits marginally above α = 0.05 with full power, making it the more interpretable of the two switch-derived tests.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L259-L324), [phase5_switches.py](phase5/phase5_switches.py#L327-L381), [phase5_summary.json](phase5/results/phase5_summary.json#L306-L356)

## Output Artifacts and Observed Distribution

The tree processed 3,695 competitive pairs into `switch_candidates.csv` (full emission, ranked) and `switch_candidates_confident.csv` (High + Medium tiers only). Per-protein emission counts show the tree's sensitivity is dominated by SLiM-rich control proteins — ICP22_US1 (1,275 switches) and UL42 (803) — while the three targets contribute 591 switches across 6–7 categories each:

| Protein | Role | Switches | High-conf | Categories |
|---|---|---|---|---|
| ICP22_US1 | control | 1,275 | 1,202 | 6 |
| UL42 | control | 803 | 798 | 7 |
| ICP27_UL54 | control | 351 | 348 | 7 |
| VP11_12_UL46 | control | 340 | 334 | 5 |
| US3 | target | 267 | 252 | 7 |
| ICP34.5 | target | 177 | 177 | 6 |
| VP16_UL48 | control | 169 | 125 | 6 |
| pUL37 | target | 147 | 144 | 6 |
| gD_US6 | control | 133 | 133 | 6 |
| ICP8_UL29 | control | 33 | 29 | 6 |

![Top 20 competitive-binding switch candidates](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase5/plots/top_switches.png?raw=true)

The top-20 visualization renders the rubric's ranking directly: bars are confidence scores, red bars mark target proteins, asterisks mark literature-validated pairs, and dashed vertical lines mark the 0.5/0.3 tier boundaries. Every visible top entry clears 0.75, reflecting the gate-rubric score coupling discussed above.

Sources: [phase5_summary.json](phase5/results/phase5_summary.json#L15-L138), [phase5_switches.py](phase5/phase5_switches.py#L611-L619)

## Design Considerations for Extending the Tree

For developers modifying this system, three invariants matter. First, the gate and rubric are threshold-coupled: raising the Phase 3 gate from 0.35 shrinks the candidate pool but mechanically raises mean confidence (gate criteria re-earn points in Phase 5), so tier populations cannot be compared across gate versions. Second, the maximum score of 16 is hardcoded alongside the criteria; adding a criterion requires updating `max_score` in the same commit or normalization silently distorts tiers. Third, category resolution depends on exact lowercase pathway-string membership — new pathways must be added to `SWITCH_CATEGORIES` or they fall through to `other` without any warning. Any statistical claims built on these outputs should additionally inherit the power caveats documented for [Post-Hoc Power Simulation](21-post-hoc-power-simulation).

Sources: [phase5_switches.py](phase5/phase5_switches.py#L101-L183), [phase3_structural.py](phase3/phase3_structural.py#L344-L349)

## Where to Go Next

Continue the Deep Dive with [Switch Classification and Known Mechanisms](19-switch-classification-and-known-mechanisms) for the biological interpretation of the six categories, then [Statistical Hypothesis Testing](20-statistical-hypothesis-testing) for the inferential framework behind H2/H3. For the upstream data feeding this tree, see [Composite SLiM Scoring Framework](10-composite-slim-scoring-framework), [Ortholog Conservation Filtering](11-ortholog-conservation-filtering), [AlphaFold pLDDT Accessibility Estimation](12-alphafold-plddt-accessibility-estimation), and [Domain-Motif Interaction Mapping](13-domain-motif-interaction-mapping). Downstream integration of switch findings into the manuscript narrative is covered in [Cross-Phase Integration and Reporting](22-cross-phase-integration-and-reporting).
