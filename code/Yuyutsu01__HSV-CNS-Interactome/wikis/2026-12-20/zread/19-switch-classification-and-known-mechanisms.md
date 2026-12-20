

This page documents **Phase 5's classification layer** — the component of `phase5/phase5_switches.py` that takes competitive-binding pairs (already flagged as switch candidates by the upstream decision tree) and assigns each one a **functional category** drawn from a six-way taxonomy, plus a **literature-validated mechanism annotation** when the pair matches a known experimental finding. By the end of this page you will understand how a raw motif-vs-motif competition record becomes a biologically interpretable entry such as *"US3 kinase mimics PKA to phosphorylate BAD, blocking apoptosis."*

Phase 5 deliberately separates the *detection* of a switch (scores, overlap, distance — covered in [Competitive Switch Decision Tree](18-competitive-switch-decision-tree)) from its *classification* and *interpretation*, which is what this page covers. The statistical consumption of these classified records is deferred to [Statistical Hypothesis Testing](20-statistical-hypothesis-testing).

Sources: [phase5_switches.py](phase5/phase5_switches.py#L1-L10), [manuscript_draft.md](manuscript/manuscript_draft.md#L79-L89)

## Where Classification Sits in the Pipeline

The classifier is not a standalone step — it runs **inside** the switch identification loop. The `main()` routine loads four upstream artifacts: competitive pairs from Phase 3 (`competitive_accessibility.csv`), exposure estimates from Phase 3, conservation scores from Phase 2 (`slim_conservation.csv`), and the high-confidence SLiM hits used later for density normalization. The `identify_switches()` function then iterates over every pair flagged `is_switch_candidate`, applies the confidence decision tree, **gates inclusion at ≥3 supporting criteria**, and only then performs classification and mechanism annotation. This ordering matters: classification is a post-filter enrichment step — it never runs on pairs that failed the multi-criteria gate.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L511-L538), [phase5_switches.py](phase5/phase5_switches.py#L210-L256)

```mermaid
flowchart TB
    subgraph Inputs["Upstream Inputs"]
        CA["phase3/results/<br/>competitive_accessibility.csv<br/>(competition pairs)"]
        EX["phase3/results/<br/>slim_exposure_estimates.csv"]
        CO["phase2/results/<br/>slim_conservation.csv"]
    end
    CA --> GATE["identify_switches()<br/>filter: is_switch_candidate<br/>gate: ≥ 3 criteria met"]
    EX --> CONF["compute_switch_confidence()"]
    CO --> CONF
    CONF --> GATE
    GATE --> CLS["classify_switch()<br/>pathway matching"]
    GATE --> MECH["KNOWN_SWITCH_MECHANISMS<br/>literature lookup"]
    CLS --> OUT[("switch_candidates.csv<br/>switch_candidates_confident.csv")]
    MECH --> OUT
```

Each surviving record is materialized as a 17-field dictionary containing both the competition geometry (`distance`, `overlap`, `competition_score`) and the new interpretation fields (`switch_category`, `known_mechanism`, `literature_validated`). The list is sorted by descending confidence before any output is written.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L235-L256)

## The Six Functional Categories

The taxonomy is defined statically in the `SWITCH_CATEGORIES` dictionary. Each category is a named bucket whose **core data structure is a set of pathway labels** — the same pathway vocabulary used to annotate SLiM hits upstream. A pair is assigned to the first category whose pathway set contains either of the two competing motifs' pathway annotations. This design means the classification is entirely **annotation-driven**: if a motif was never linked to a recognized pathway family upstream, the classifier cannot place it.

| Category | Pathway Set Members | Interpretation |
|---|---|---|
| `immune_evasion` | innate_immunity, interferon_signaling, NFkB_innate_immunity, TLR_signaling, antigen_presentation, complement | Viral SLiM competes with host immune signaling motif |
| `apoptosis_modulation` | apoptosis, ubiquitin_proteasome, caspase, autophagy | Viral SLiM modulates cell death pathways |
| `neuronal_hijacking` | synaptic_adhesion, calcium_signaling, axonal_transport, synaptic_transmission, neuronal_signaling | Viral SLiM targets neuron-specific signaling |
| `signaling_rewiring` | MAPK_signaling, Wnt_signaling, PI3K_Akt, CK2_signaling, cell_cycle, cell_signaling | Viral SLiM redirects host signaling cascades |
| `transport_hijacking` | nuclear_transport, Golgi_transport, endocytosis, retrograde_transport, vesicular_transport | Viral SLiM subverts intracellular transport |
| `transcription_control` | transcription, chromatin_remodeling, RNA_processing, translation, mRNA_regulation | Viral SLiM modulates gene expression |

Sources: [phase5_switches.py](phase5/phase5_switches.py#L33-L63)

The manuscript's methods section confirms this design as the published definition: *"Switches were classified into six functional categories: immune evasion, apoptosis modulation, neuronal hijacking, signaling rewiring, transport hijacking, and transcription control, based on the pathways of the competing motifs."* Note that `neuronal_hijacking` is the category most directly tied to the repository's CNS theme — its pathway set is nearly identical to the `cns_pathways` set used by the H3 hypothesis test later in the same file.

Sources: [manuscript_draft.md](manuscript/manuscript_draft.md#L89), [phase5_switches.py](phase5/phase5_switches.py#L327-L334)

## Pathway-Matching Classification Logic

The `classify_switch()` function is intentionally minimal — five effective lines. It lowercases both pathway strings (defensive normalization, since upstream CSV columns may vary in casing), then iterates over `SWITCH_CATEGORIES` in **dictionary insertion order**, returning the first category whose set contains either pathway. If no category matches, it returns the literal string `"other"`, which acts as a seventh, implicit category.

> [!TIP]
> The **first-match-wins ordering** is a subtle behavioral contract: a pair whose two pathways span multiple buckets (e.g., `interferon_signaling` + `autophagy`) always resolves to `immune_evasion`, simply because that category appears first in the dictionary — not because of any biological dominance rule. Reordering the dictionary literal would silently change category counts downstream, so treat `SWITCH_CATEGORIES` ordering as load-bearing configuration.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L89-L98)

```mermaid
flowchart LR
    A["slim1_pathway<br/>(lowercased)"] --> B{iterate SWITCH_CATEGORIES<br/>in dict order}
    C["slim2_pathway<br/>(lowercased)"] --> B
    B -- "pw in immune_evasion set?" --> D1["immune_evasion"]
    B -- "pw in apoptosis_modulation set?" --> D2["apoptosis_modulation"]
    B -- "... neuronal_hijacking ..." --> D3["neuronal_hijacking"]
    B -- "... signaling_rewiring ..." --> D4["signaling_rewiring"]
    B -- "... transport_hijacking ..." --> D5["transport_hijacking"]
    B -- "... transcription_control ..." --> D6["transcription_control"]
    B -- "no set matches" --> D7["other"]
```

Real records show this fallthrough in action. In the confident-candidates output, a `pUL37` pair of `LIG_MAVS_CARD_1` (interferon_signaling) against `LIG_TRAF6_1` (NFkB_innate_immunity) is classified `immune_evasion`, while the same protein's `TRG_GOLGI_1` vs `LIG_TRAF6_1` pair resolves to `immune_evasion` only because the NFkB pathway is checked before transport — a concrete demonstration of the ordering behavior described above.

Sources: [switch_candidates_confident.csv](phase5/results/switch_candidates_confident.csv#L6-L10)

## The Known-Mechanism Registry

Beyond category assignment, Phase 5 annotates switches against a **hard-coded registry of four experimentally validated mechanisms**, `KNOWN_SWITCH_MECHANISMS`. Each entry is keyed by a `(protein, ELM_motif_class)` tuple and carries three attributes: a natural-language `mechanism` description, a `reference` citation, and a `validated` flag. During switch identification, the loop checks whether either of the pair's two motif classes matches the registry key for the record's protein; on a hit, the mechanism text and validated flag are copied into the output record.

| Protein | Motif Class | Documented Mechanism | Reference |
|---|---|---|---|
| ICP34.5 | `LIG_PP1_RVXF_1` | ICP34.5 recruits PP1 to dephosphorylate eIF2alpha, blocking PKR-mediated translation shutoff | He et al., PNAS 1997 |
| ICP34.5 | `LIG_ATG8_1` | ICP34.5 binds Beclin-1 to inhibit autophagy, preventing viral clearance | Orvedahl et al., Cell Host Microbe 2007 |
| US3 | `MOD_PKA_2` | US3 kinase mimics PKA to phosphorylate BAD, blocking apoptosis | Cartier et al., J Virol 2003 |
| pUL37 | `LIG_TRAF6_1` | pUL37 deamidase targets TRAF6/TRAF3 to suppress NF-kB and IRF3 activation | Zhang et al., Cell Host Microbe 2013 |

Sources: [phase5_switches.py](phase5/phase5_switches.py#L65-L86)

The registry serves two simultaneous roles. **Interpretively**, it grounds predicted competition pairs in real virology: every one of the 34 literature-validated records in the final output inherits its mechanism sentence from this table. **Operationally**, the same (protein, motif_class) match feeds back into the confidence decision tree — a match contributes a `literature_validated` criterion worth 3 points out of a 16-point maximum, which is why validated switches dominate the top of the confidence-sorted output.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L142-L146), [phase5_summary.json](phase5/results/phase5_summary.json#L357)

The distinction between annotated and unannotated records is visible directly in the output CSV. The top-ranked row — `US3` with `MOD_PKA_2` at residues 144-147 competing against `MOD_CAMK2_1` — carries the PKA-mimicry mechanism string and meets 7 criteria (0.938 confidence, `neuronal_hijacking`). Three rows below, an `ICP34.5` pair of `MOD_CK1_1` vs `LIG_WW_3` reaches an identical confidence tier of `high` but has an **empty `known_mechanism` field and `literature_validated=False`** — it is a genuinely novel prediction with no registry entry, exactly the population this pipeline exists to surface.

Sources: [switch_candidates_confident.csv](phase5/results/switch_candidates_confident.csv#L2-L15)

## Observed Classification Distribution

Across the full run, **3,695 switch candidates** passed the ≥3-criteria gate: 3,542 high confidence, 153 medium, and 0 low (the gate's minimum-criteria requirement structurally excludes low-tier records). Their category distribution shows a strong skew toward signaling categories, with the immune-relevant buckets second:

| Switch Category | Count | Share |
|---|---|---|
| `signaling_rewiring` | 1,277 | 34.6% |
| `immune_evasion` | 792 | 21.4% |
| `other` | 660 | 17.9% |
| `neuronal_hijacking` | 427 | 11.6% |
| `apoptosis_modulation` | 366 | 9.9% |
| `transport_hijacking` | 150 | 4.1% |
| `transcription_control` | 23 | 0.6% |

Sources: [phase5_summary.json](phase5/results/phase5_summary.json#L1-L14)

![Switch category summary](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase5/plots/switch_summary.png?raw=true)

Per-protein, the three CNS-targeting candidates each fan out across most of the taxonomy: **US3** contributes 267 switches spanning 7 categories (the only protein to hit `transcription_control` alongside the controls), **ICP34.5** contributes 177 switches across 6 categories — all 177 high-confidence — and **pUL37** contributes 147 across 6 categories. This breadth is the qualitative substrate for the H2/H3 tests, which compare these proteins' switch profiles against the seven controls.

Sources: [phase5_summary.json](phase5/results/phase5_summary.json#L15-L52), [hypothesis_h2_switches.json](phase5/results/hypothesis_h2_switches.json#L1-L52)

> [!TIP]
> The raw `switch_candidates_confident.csv` renders as ~3,697 physical lines while `phase5_summary.json` authoritatively reports 3,695 records — because quoted `known_mechanism` strings contain **embedded newlines** inside CSV-quoted fields. Naive line-based parsing overcounts rows; always read these files with `pandas.read_csv` or an RFC-4180-aware parser.

Sources: [switch_candidates_confident.csv](phase5/results/switch_candidates_confident.csv#L2-L4), [phase5_summary.json](phase5/results/phase5_summary.json#L1-L5)

## Output Artifacts

Phase 5 persists classification results in five files under `phase5/results/`. The main table is written twice: the full set as `switch_candidates.csv`, and a confident subset — filtered to `confidence_tier ∈ {high, medium}` — as `switch_candidates_confident.csv`, which is the file most downstream consumers should use.

| File | Contents |
|---|---|
| `switch_candidates.csv` | All 3,695 classified switches, 17 columns, sorted by confidence |
| `switch_candidates_confident.csv` | High/medium tier subset (3,695 records, since low tier = 0) |
| `phase5_summary.json` | Counts, per-protein/category rollups, embedded H2/H3 results, `n_validated: 34` |
| `hypothesis_h2_switches.json` | Per-protein switch density for targets vs controls |
| `hypothesis_h3_cns_switches.json` | CNS-pathway switch fractions and Fisher's exact test output |

Sources: [phase5_switches.py](phase5/phase5_switches.py#L611-L640)

For each record, the interpretation columns you will interact with most are `switch_category` (one of the six taxonomy labels or `other`), `criteria_met` (semicolon-joined list of the decision-tree criteria that fired — including `literature_validated` when applicable), `known_mechanism` (registry sentence or empty), and `literature_validated` (boolean). The boolean is stored as the string `"False"` for unannotated rows in the CSV, so test truthiness carefully rather than relying on column type inference.

Sources: [phase5_switches.py](phase5/phase5_switches.py#L246-L253), [switch_candidates_confident.csv](phase5/results/switch_candidates_confident.csv#L13-L15)

## From Classification to Hypotheses

The classified records are the direct input to two of the repository's three statistical hypotheses, both implemented at the bottom of the same script. **H2** aggregates switches per protein into a switch-density metric and partitions proteins into the target set `{ICP34.5, US3, pUL37}` versus controls using a one-sided Mann-Whitney U; it also tallies each protein's distinct `switch_category` count as a diversity measure. **H3** tests whether target-protein switches are enriched for the five CNS pathway labels — a set that mirrors the `neuronal_hijacking` category definition — via one-sided Fisher's exact test (observed: 16.9% target vs 14.2% control CNS fraction, OR = 1.23, p = 0.054, with 100% power for a 10-point difference).

Sources: [phase5_switches.py](phase5/phase5_switches.py#L259-L381), [hypothesis_h3_cns_switches.json](phase5/results/hypothesis_h3_cns_switches.json#L1-L16)

These test mechanics — including the important caveat that the H2 comparison ran at only 23% achieved power and is formally inconclusive — are analyzed in full on the next page, [Statistical Hypothesis Testing](20-statistical-hypothesis-testing). How the classification taxonomy and validated mechanisms are presented for publication is covered in [Publication Figures and Manuscript](23-publication-figures-and-manuscript), and the upstream scoring gate that determines which pairs ever reach this classifier is documented in [Competitive Switch Decision Tree](18-competitive-switch-decision-tree).
