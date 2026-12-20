

This page documents the curated ELM (Eukaryotic Linear Motif) regular-expression database that powers the SLiM Discovery Engine of the HSV-CNS-Interactome pipeline. The database is a hand-compiled, pathway-annotated collection of motif regexes derived from the Eukaryotic Linear Motif resource (elm.eu.org), engineered to scan intrinsically disordered regions (IDRs) of HSV-1 proteins for host-interaction motifs. We cover its three-tier file architecture, the record schema, functional category taxonomy, regex execution semantics, the literature-anchored positive-control set, and the downstream output contract.

Sources: [elm_database.py](/phase2/elm_database.py#L1-L10), [slim_discovery.py](/phase2/slim_discovery.py#L28-L37)

## Architectural Role in the SLiM Discovery Engine

The ELM database sits at the head of the Phase 2 motif-discovery funnel: it is the *pattern source* that transforms raw protein sequences and Phase 1 disorder predictions into candidate Short Linear Motifs (SLiMs). Every regex entry carries its biological payload — the host target proteins and the signaling pathway — so that a regex match is never just a string, but a *hypothesis about which host pathway the virus is mimicking*. This annotation-first design is what allows later phases to weigh motifs by CNS relevance (GTEx brain TPM), conservation, and structural accessibility rather than treating all matches equally.

```mermaid
graph LR
    A["phase1/<br/>sequences + IUPred3<br/>disorder data"] --> B["ELM regex databases<br/>elm_database.py<br/>elm_expanded.py<br/>inline ELM_MOTIFS"]
    B --> C["re.finditer scan<br/>IDR containment filter"]
    C --> D["slim_discovery.py<br/>slim_hits_all.csv"]
    C --> E["phase2_complete.py<br/>ALL_ELM merge<br/>accessibility + ML score"]
    C --> F["slim_refined.py<br/>CNS weighting + Fisher test"]
    D --> G["slim_hits_refined.csv<br/>high-confidence set"]
    E --> G
    F --> G
```

The three consumers shown above deliberately draw on *different tiers* of the database — the original discovery script uses a small inline subset, while the completion and refined scripts import the full standalone modules. This evolution reflects a progressive widening of the search space as confidence in the filtering machinery grew.

Sources: [slim_discovery.py](/phase2/slim_discovery.py#L341-L367), [phase2_complete.py](/phase2/phase2_complete.py#L17-L25), [slim_refined.py](/phase2/slim_refined.py#L39-L41)

## A Three-Tier Database with Divergent Evolution

Code archaeology reveals that the motif library exists in **three coexisting representations**, each occupying a different point on the precision–recall spectrum:

| Tier | Location | Approx. Size | Schema Key for Targets | Role |
|------|----------|--------------|------------------------|------|
| Inline seed | `slim_discovery.py` → `ELM_MOTIFS` | ~30 classes | `host_targets` | Original discovery run; narrow, high-precision subset |
| Core module | `elm_database.py` → `ELM_CLASSES` | ~100 classes | `targets` | Full pathway-organized library + positive controls |
| Expansion module | `elm_expanded.py` → `EXPANDED_ELM_CLASSES` | ~160 classes | `targets` | Pushes coverage toward the full ~320-class ELM resource |

The core module's docstring explicitly states its ambition: "~200 classes covering all major categories" spanning cleavage (CLV), degradation (DEG), docking (DOC), ligand binding (LIG), modification (MOD), and targeting (TRG) — the six official ELM class prefixes. The expansion module's docstring frames its purpose as closing the gap: "adds ~160 more classes to the existing 81, bringing total coverage closer to the full ELM resource (~320 classes)".

The integration point is `phase2_complete.py`, which performs a dictionary merge:

```python
from elm_database import ELM_CLASSES, KNOWN_HSV1_SLIMS
from elm_expanded import EXPANDED_ELM_CLASSES

ALL_ELM = {}
ALL_ELM.update(ELM_CLASSES)
ALL_ELM.update(EXPANDED_ELM_CLASSES)
```

> [!TIP]
> Because `dict.update()` is used, the expanded database **silently overrides** any core-module class sharing the same key. Verified collisions include `MOD_PKA_2`, `LIG_ULK_LIR_1`, and `LIG_IRF3_1` — in each case the *expanded* (often stricter) regex wins. When auditing hit lists, always trace against the merged `ALL_ELM` view, not the source file of any single class.

Note also the schema drift between tiers: the inline dictionary uses `host_targets` while both standalone modules use `targets`. The `slim_discovery.py` scan function reads `motif_info["host_targets"]`, so these copies are *not* drop-in interchangeable.

Sources: [elm_database.py](/phase2/elm_database.py#L1-L10), [elm_expanded.py](/phase2/elm_expanded.py#L1-L6), [elm_expanded.py](/phase2/elm_expanded.py#L760-L762), [phase2_complete.py](/phase2/phase2_complete.py#L17-L25), [slim_discovery.py](/phase2/slim_discovery.py#L38-L52)

## Anatomy of a Motif Class Record

Every entry is a dictionary keyed by its official ELM class identifier, with four fields that jointly encode pattern and biology:

| Field | Type | Purpose | Example (`LIG_PP1_RVXF_1`) |
|-------|------|---------|---------------------------|
| `regex` | raw string | Python `re`-compatible pattern | `r"[RK].{0,1}[VIL][^P][FW]"` |
| `description` | string | Human-readable motif semantics | "PP1 RVxF motif (validated in ICP34.5)" |
| `targets` / `host_targets` | list | Host proteins the motif recruits | `["PPP1CA", "PPP1CB", "PPP1CC"]` |
| `pathway` | string | Pathway taxonomy tag for enrichment analysis | `"phosphatase_signaling"` |

The `pathway` field deserves emphasis: it is the join key that the enrichment machinery uses downstream — `slim_discovery.py` aggregates pathway distributions per protein and computes target-vs-control pathway ratios, flagging ratios above 2×. Without this field, the regex library would produce positional hits but no biological stratification.

The regexes themselves follow ELM conventions: character classes for residue groups (e.g., `[ILV]` for hydrophobic anchors, `[WFY]` for aromatic residues), fixed-width wildcards (`.`), bounded gaps (`.{0,2}`), and negated classes excluding proline (`[^P]`, a common disfavor in structured-binding grooves). A representative comparison across motif families:

| Motif Family | Class | Regex | Binding Logic |
|--------------|-------|-------|---------------|
| Autophagy (LIR) | `LIG_LIR_Gen_1` | `[EDST].{0,2}[WFY]..[ILV]` | Acidic/phospho-acceptor prefix + aromatic + hydrophobic triad |
| PP1 docking | `LIG_PP1_RVXF_1` | `[RK].{0,1}[VIL][^P][FW]` | Basic + Val/Ile/Leu + non-Pro + aromatic |
| Caspase cleavage | `CLV_CASP_3` | `D..D[GSAN]` | P4 aspartate + variable + P1 aspartate + small P1′ |
| MAPK docking | `DOC_MAPK_DCC_7` | `[KR]{2,4}.{2,6}[LIVMP].[LIVMP]` | Basic cluster + spacer + hydrophobic patch |
| SH3 Class I | `LIG_SH3_3` | `P..P.[RK]` | Proline-rich core + basic specificity residue |
| Bipartite NLS | `TRG_NLS_Bipartite_1` | `[KR][KR].{8,12}[KR]{3}` | Two basic blocks separated by 8–12 residues |

Sources: [elm_database.py](/phase2/elm_database.py#L68-L75), [elm_database.py](/phase2/elm_database.py#L40-L64), [elm_database.py](/phase2/elm_database.py#L293-L310), [slim_discovery.py](/phase2/slim_discovery.py#L503-L569)

## Functional Category Coverage

The core database is organized into commented sections that map directly onto the neurovirulence hypotheses of the project. Category selection is *not* a generic ELM mirror — it is biased toward pathways a virus would exploit to manipulate neurons. Verified section headers and their strategic rationale:

| Category | Representative Classes | Viral-CNS Rationale |
|----------|----------------------|---------------------|
| **Autophagy** | `LIG_LIR_Gen_1`, `LIG_ATG8_1`, `LIG_ULK_LIR_1` | Header explicitly notes "critical for neurovirulence" |
| **Apoptosis** | `LIG_BH3_BclXL_1`, `LIG_IAP_AVPI_1`, `CLV_CASP_3/8` | Blocking or hijacking cell death |
| **Phosphatase binding** | `LIG_PP1_RVXF_1`, `LIG_PP2A_B56_1`, `LIG_CaN_CNBR_1` | ICP34.5's validated PP1 recruitment |
| **14-3-3 signaling** | `LIG_14-3-3_CanoR_1/2`, `LIG_14-3-3_CterR_2` | Phospho-dependent sequestration of host proteins |
| **Kinase docking/modification** | `DOC_MAPK_*`, `MOD_CDK_*`, `MOD_GSK3_1`, `MOD_PKA_2`, `MOD_PKB_1`, `MOD_PIKK_1` | Cross-talk with neuronal signaling |
| **Innate immunity** | `LIG_TRAF2_1`, `LIG_TRAF6_MATH_1`, `LIG_NEMO_UBAN_1`, `LIG_TBK1_1`, `LIG_IRF3_1` | NF-κB / interferon antagonism |
| **SH2/SH3 domains** | `LIG_SH2_STAT3_1`, `LIG_SH3_1/3/4` | Tyrosine-kinase signaling mimicry |
| **Nuclear transport** | `TRG_NLS_MonoExtC_4`, `TRG_NLS_Bipartite_1`, `TRG_NES_CRM1_1` | Nuclear egress/ingress of viral factors |
| **Ubiquitin/proteasome** | `DEG_SCF_FBW7_1`, `DEG_APCC_DBOX_1`, `LIG_WW_1/2/3` | Degron mimicry, E3 ligase recruitment |
| **Axonal transport** | `LIG_Dynein_DLC8_1`, `LIG_MYOSIN_MEF2_1`, `LIG_KLC_1` | Header notes "critical for neurotropism!" |
| **PDZ / synaptic** | `LIG_PDZ_Class_1` | Synaptic signaling disruption |
| Translation, cyclin, FHA/BRCT, HSP90, PCNA, Rb | `LIG_eIF4E_1`, `DOC_CYCLIN_RxL_1`, `LIG_Rb_LxCxE_1`, etc. | Cell-cycle and replication control |

The expansion module extends this taxonomy into domains the core did not reach: neuronal-specific motifs (`LIG_SNARE_1`, `LIG_CALMODULIN_IQ_1`, `LIG_PSD95_PDZ_1` targeting DLG4/PSD-95, `LIG_DISC1_1`), inflammasome and necroptosis (`LIG_NLRP3_1`, `LIG_RIP1_RHIM_1`, `LIG_MLKL_1`), chromatin readers (`LIG_HP1_1` PxVxL, BET bromodomain), lipid/membrane targeting (`MOD_MYRISTOYL_1` with `^` anchor, palmitoylation `CC`), metabolic mTOR axis (`LIG_RAPTOR_TOS_1`), and additional protease cleavage sites (`CLV_FURIN_1` = `R.[RK]R`, granzyme B). Anchored regexes (`^MG...`, `[KHR]DEL$` for ER retention) demonstrate correct use of positional assertions where biology demands terminal context.

Sources: [elm_database.py](/phase2/elm_database.py#L13-L38), [elm_database.py](/phase2/elm_database.py#L374-L394), [elm_expanded.py](/phase2/elm_expanded.py#L269-L311), [elm_expanded.py](/phase2/elm_expanded.py#L403-L429), [elm_expanded.py](/phase2/elm_expanded.py#L541-L565)

## Regex Execution and IDR Containment Semantics

The scanning contract is uniform across all three consumers: iterate the motif dictionary, apply `re.finditer` over the **entire** sequence, then filter by disorder context. The canonical implementation in `slim_discovery.py`:

```python
def scan_slim(sequence, idr_boundaries, require_idr=True):
    hits = []
    for motif_name, motif_info in ELM_MOTIFS.items():
        pattern = motif_info["regex"]
        for match in re.finditer(pattern, sequence):
            start = match.start() + 1  # 1-indexed
            end = match.end()
            in_idr = any(idr_s <= start and end <= idr_e
                         for idr_s, idr_e in idr_boundaries)
            if require_idr and not in_idr:
                continue
            hits.append({...})
```

Three semantics matter for developers consuming these hits:

1. **Positions are 1-indexed** (`match.start() + 1`) to match UniProt convention and the Phase 1 per-residue CSV files.
2. **Full containment is required**: a motif must lie entirely within a single IDR interval — a match straddling an IDR boundary is discarded even if 90% of it is disordered.
3. **Matching precedes filtering**: all regex matches are enumerated genome-wide first, then filtered, so hit provenance is auditable.

> [!TIP]
> The full-containment rule means the effective regex scan space is the *union of IDR intervals*, not the whole protein — yet patterns are still matched against the complete sequence. If you shorten an IDR boundary in `disorder_summary_v3.json`, previously reported motifs near edges will vanish from results; this is boundary sensitivity, not a regex bug.

The `phase2_complete.py` variant (`scan_protein_expanded`) enriches each raw match with the merged `ALL_ELM` database plus three per-hit measurements drawn from Phase 1 artifacts: mean **accessibility** (threshold > 0.35 from the per-residue annotation matrix), **secondary-structure coil/turn fractions**, and **conservation** (BLOSUM62 conservation, sequence identity, dN/dS proxy). This transforms each regex hit from a binary event into a feature vector ready for composite and ML scoring.

```mermaid
flowchart TD
    S["Load sequence FASTA<br/>+ IDR boundaries"] --> R["For each ELM class in database"]
    R --> M{"re.finditer<br/>regex vs sequence"}
    M -->|match| I{"Fully contained<br/>in an IDR?"}
    I -->|no| D["Discard<br/>(if require_idr)"]
    I -->|yes| F["Attach description,<br/>targets, pathway"]
    F --> A["phase2_complete: accessibility > 0.35,<br/>ss coil/turn fractions"]
    F --> C["phase2_complete: BLOSUM62 conservation,<br/>identity, dNdS proxy"]
    A --> H["Scored hit records<br/>→ slim_hits_*.csv"]
    C --> H
    M -->|no match| R
```

Sources: [slim_discovery.py](/phase2/slim_discovery.py#L341-L367), [phase2_complete.py](/phase2/phase2_complete.py#L209-L236), [phase2_complete.py](/phase2/phase2_complete.py#L238-L259), [slim_discovery.py](/phase2/slim_discovery.py#L325-L330)

## Ground-Truth Anchors: KNOWN_HSV1_SLIMS Positive Controls

Distinct from the regex dictionary, `elm_database.py` ships a `KNOWN_HSV1_SLIMS` dictionary of **literature-validated** HSV-1 motifs. These serve as a sanity anchor: any discovery pipeline that fails to recover these regions in the corresponding proteins has a scanning or filtering defect. Each control carries precise coordinates where known, a host target, pathway, and citation:

| Control ID | Protein | Coordinates | Host Target | Pathway | Reference |
|-----------|---------|-------------|-------------|---------|-----------|
| `ICP34.5_BBD` | ICP34.5 | 68–87 | BECN1 (Beclin-1) | autophagy | Orvedahl et al. 2007 |
| `ICP34.5_RVxF` | ICP34.5 | 233–248 | PPP1CA (PP1α) | phosphatase_signaling | He et al. 1997 |
| `US3_BAD_phos` | US3 | (unpositioned) | BAD | apoptosis | Cartier et al. 2003 |
| `pUL37_TRAF6` | pUL37 | (unpositioned) | IKBKG (NEMO) | NFkB_innate_immunity | Zhao et al. 2016 |

This validation anchor propagates into the output schema: the high-confidence hits CSV contains an `is_positive_control` column, and inspection confirms the machinery self-validates — for example, `DOC_CASP_3` hits within ICP34.5 at positions 75–78 (`DDDD`) and 81–84 (`DWPD`) are flagged `True`, consistent with ICP34.5 being a known caspase substrate. The refined pipeline's docstring lists this as explicit refinement #2: "Known validated HSV-1 SLiMs as positive controls". Note that `LIG_PP1_RVXF_1`'s description in the core database ("validated in ICP34.5") cross-references the same ground truth, demonstrating deliberate coherence between regex annotations and the control set.

Sources: [elm_database.py](/phase2/elm_database.py#L585-L623), [slim_hits_high_confidence.csv](/phase2/results/slim_hits_high_confidence.csv#L1-L5), [slim_refined.py](/phase2/slim_refined.py#L1-L12)

## Downstream Contract and Known Limitations

The database's output contract is fully materialized in the Phase 2 result artifacts. Each regex hit becomes a row whose columns are the union of the record schema and the enrichment measurements added by `phase2_complete.py`:

| Column Group | Fields |
|--------------|--------|
| Identity | `motif_class`, `description`, `protein`, `category` (target/control) |
| Position | `start`, `end`, `matched_sequence`, `in_idr`, `accessible` |
| Biology | `targets`, `pathway` |
| Disorder | `iupred3_mean`, `accessibility_mean`, `ss_coil_fraction`, `ss_turn_fraction` |
| Evolution | `conservation_score`, `conservation_identity`, `conservation_dnds` |
| CNS context | `max_brain_tpm`, `mean_brain_tpm` (GTEx brain TPM of targets) |
| Prioritization | `composite_score`, `ml_score`, `is_positive_control` |

Two engineering caveats should shape how you extend this database. **Degenerate regexes** — short patterns like `MOD_PIKK_1` (`[ST]Q`), `DEG_APCC_DBOX_1` (`R..L`), `MOD_PKC_1` (`[ST][RK]`), or `DOC_CYCLIN_RxL_1` (`[RK].L`) — will match thousands of positions per protein; the raw hit count is intentionally permissive because discrimination is delegated to the composite scoring stage, not to the regex itself. **Duplicate keys across modules** resolve silently via `dict.update()` in favor of the expanded tier, which occasionally *tightens* a pattern (e.g., expanded `LIG_ULK_LIR_1` = `[DE][DE][WFY]..[LIV]` vs. the core's `[DE].{0,2}[WFY]..[ILVF]`).

The natural continuation of this reading path is how those raw regex hits are ranked and filtered: proceed to [Composite SLiM Scoring Framework](10-composite-slim-scoring-framework) for the scoring mathematics, then [Ortholog Conservation Filtering](11-ortholog-conservation-filtering) for the evolutionary evidence layer. For the disorder data feeding the IDR containment filter, see [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus).
