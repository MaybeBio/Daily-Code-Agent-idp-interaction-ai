

This page explains the mechanism by which the HSV-CNS-Interactome pipeline converts de novo short linear motif (SLiM) sequence matches into **named host-protein and host-domain interactions** — the semantic bridge between motif discovery (Phase 2) and network construction (Phase 3). The mapping is implemented as a two-layer static knowledge base: one layer resolves *which host genes* each motif class binds, and a second layer resolves *which structural domain and binding mode* mediate that binding. Both layers are curated lookup tables rather than runtime predictors, which makes the mapping fully deterministic and inspectable.

The implementation lives in two cooperating files: `phase2/elm_database.py` (motif class → host gene targets) and `phase3/interactome_builder.py` (motif class → Pfam domain + binding mode). Understanding both is essential before reading the network-level treatment in [CNS-Weighted Bipartite Interactome](14-cns-weighted-bipartite-interactome).

Sources: [interactome_builder.py](phase3/interactome_builder.py#L1-L11), [elm_database.py](phase2/elm_database.py#L1-L7)

## The Two-Layer Mapping Architecture

The pipeline attaches interaction semantics at two distinct stages, each answering a different question. **Layer 1** (Phase 2) answers *"which host proteins could this motif class bind?"* and is resolved at scan time — every regex hit immediately inherits its class's target gene list. **Layer 2** (Phase 3) answers *"through what structural domain and binding mechanism?"* and is resolved at graph-construction time — when a bipartite edge is created, the edge is decorated with domain identity and binding mode pulled from a dedicated dictionary. The two layers converge on the same edge object in the interactome graph:

```mermaid
graph LR
    A["ELM regex match<br/>in viral IDR"] --> B["motif_class<br/>e.g. LIG_PP1_RVXF_1"]
    B -->|"Layer 1 (scan time)"| C["ELM_CLASSES.targets<br/>PPP1CA, PPP1CB, PPP1CC"]
    B -->|"Layer 2 (graph time)"| D["DOMAIN_MOTIF_MAP<br/>domain: PP1c<br/>pfam: PF00149<br/>binding_mode: RVxF_groove"]
    C --> E["Bipartite edge<br/>viral protein ↔ host gene"]
    D --> E
    E --> F["Edge attributes:<br/>domain, binding_mode,<br/>cns_edge_weight"]
```

This separation is deliberate. Layer 1 is packed alongside the regex definitions so that every discovered hit is self-describing; Layer 2 lives with the interactome builder because domain annotation only becomes meaningful once edges exist. The Phase 3 docstring explicitly enumerates domain-motif mapping as pipeline step 2 of 6 ("which host domains bind each SLiM class").

Sources: [interactome_builder.py](phase3/interactome_builder.py#L1-L11), [elm_database.py](phase2/elm_database.py#L9-L36)

## Layer 1 — Motif Class to Host Protein Targets

Each entry in the `ELM_CLASSES` dictionary bundles four fields: the detection `regex`, a human-readable `description`, a `targets` list of host gene symbols, and a `pathway` label. The scanner function `scan_protein` propagates the target list and pathway directly into every hit record it produces, so the Phase 2 output CSV (`slim_hits_refined.csv`) already carries a semicolon-joined `targets` column per hit:

```python
hits.append({
    "motif_class": motif_name,
    ...
    "targets": motif_info["targets"],
    "pathway": motif_info["pathway"],
})
```

The target lists are **many-to-many by design**: a single motif class binds whole paralog families, and a single host gene is reachable from several motif classes. Representative mappings from the database:

| Motif class | Regex | Host targets | Pathway |
|---|---|---|---|
| `LIG_LIR_Gen_1` | `[EDST].{0,2}[WFY]..[ILV]` | MAP1LC3A, MAP1LC3B, GABARAP, GABARAPL2 | autophagy |
| `LIG_PP1_RVXF_1` | `[RK].{0,1}[VIL][^P][FW]` | PPP1CA, PPP1CB, PPP1CC | phosphatase_signaling |
| `LIG_BH3_BclXL_1` | `[IVLMF].{1,4}[ILMVF].{2,3}[GAS][DEST][EDST][IVLMFAW]` | BCL2, BCL2L1, MCL1 | apoptosis |
| `LIG_14-3-3_CanoR_1` | `R[^E][^E][ST][^E]P` | YWHAB, YWHAE, YWHAG, YWHAH, YWHAQ, YWHAZ | 14-3-3_signaling |
| `LIG_IAP_AVPI_1` | `A[VIL]P[FIYVM]` | BIRC2, BIRC3, XIAP | apoptosis |

This structure means one SLiM match fans out into multiple candidate edges — the LIR example alone produces four edges toward the autophagy machinery, which is central to the neurovirulence hypothesis. Phase 2 additionally scores these targets by brain expression (`compute_cns_score` combines mean log-TPM of the target set with a pathway weight), providing the `composite_score` that Layer 2 will later carry onto edges.

Sources: [slim_refined.py](phase2/slim_refined.py#L186-L207), [elm_database.py](phase2/elm_database.py#L13-L70), [slim_refined.py](phase2/slim_refined.py#L219-L227)

## Layer 2 — Motif Class to Structural Domain and Binding Mode

The `DOMAIN_MOTIF_MAP` dictionary in `interactome_builder.py` contains roughly 60 entries mapping canonical ELM class names to a triple of `{domain, pfam, binding_mode}`. The header comment records provenance explicitly: entries are compiled from **3did (3D interacting domains), ELM annotations, and literature** — not predicted. Each entry follows this shape:

```python
"LIG_PP1_RVXF_1": {"domain": "PP1c", "pfam": "PF00149", "binding_mode": "RVxF_groove"},
"LIG_LIR_Gen_1":  {"domain": "Atg8/LC3", "pfam": "PF02991", "binding_mode": "hydrophobic_groove"},
"LIG_SH2_STAT3_1": {"domain": "SH2", "pfam": "PF00017", "binding_mode": "pY_pocket"},
```

The binding-mode vocabulary encodes real biophysical mechanisms: hydrophobic grooves (LC3 LIR pocket, SH3 PPII grooves), phospho-dependent pockets (SH2 pY, FHA pT, BRCT pS, 14-3-3 phospho groove), active-site cleavage and modification sites (caspases, SUMO ligase Ubc9, the kinase family), compartmental targeting grooves (Importin-α NLS, XPO1 NES), and degron-recognition pockets (WD40 receptors FBW7/βTrCP, APC WD40). Coverage spans all six ELM functional categories — LIG, CLV, DOC, MOD, TRG, and DEG.

> [!TIP]
> Lookups use `.get(motif_class, {})` with a graceful fallback: any Phase 2 motif class absent from `DOMAIN_MOTIF_MAP` still generates an edge, but its `domain` and `binding_mode` attributes are set to the literal string `"unknown"` (interactome_builder.py#L432, L439-L440). When auditing edge files, treat `unknown` as a schema-key mismatch between the two databases rather than missing biology.

Sources: [interactome_builder.py](phase3/interactome_builder.py#L61-L149)

## Domain Family Coverage

The mapped domains cluster into host systems that map directly onto HSV-1 neuropathogenesis mechanisms — autophagy, apoptosis, phosphatase signaling, innate immunity, nuclear transport, and protein degradation. The table below summarizes the families most relevant for interpreting downstream edges:

| Host domain family | Pfam | Binding mode(s) | Representative motif classes |
|---|---|---|---|
| Atg8/LC3 | PF02991 | hydrophobic_groove | LIG_LIR_Gen_1, LIG_ATG8_1, LIG_ULK_LIR_1 |
| PP1c | PF00149 | RVxF_groove, SILK_site, MyPhoNE_site | LIG_PP1_RVXF_1, LIG_PP1_SILK_1, DOC_PP1_RVXF_1 |
| 14-3-3 | PF00244 | phospho_groove | LIG_14-3-3_CanoR_1/2, LIG_14-3-3_CterR_2 |
| SH2 | PF00017 | pY_pocket | LIG_SH2_STAT3_1, LIG_SH2_GRB2_1, LIG_SH2_SRC_1 |
| SH3 | PF00018 | PPII_groove | LIG_SH3_1/3/4 |
| PDZ | PF00595 | Cterm_groove | LIG_PDZ_Class_1/2/3 |
| WW | PF00397 | PY_groove, PPLP_groove, PPxR_groove | LIG_WW_1/2/3 |
| Importin-α ARM | PF01749 | NLS_groove | TRG_NLS_MonoExtC_4, TRG_NLS_Bipartite_1 |
| Bcl-2 | PF00452 | BH3_groove | LIG_BH3_BclXL_1 |
| Caspase | PF00656 | active_site, exosite | CLV_CASP_3/8, DOC_CASP_3 |
| MAPK | PF00069 | D_groove, DEF_site, JIP_site | DOC_MAPK_DCC_7, DOC_MAPK_FxFP_6 |
| WD40 degron receptors | PF00400, PF12860 | degron_pocket | DEG_SCF_FBW7_1, DEG_SCF_TRCP1_1, DEG_APCC_DBOX_1 |
| Rb pocket | PF01857 | LxCxE_cleft, AB_groove | LIG_Rb_LxCxE_1, LIG_Rb_pABgroove_1 |
| Ubc9 (SUMO) | PF00179 | active_site | MOD_SUMO_for_1, MOD_SUMO_rev_2 |
| PCNA | PF00705 | PIP_groove | LIG_PCNA_PIPBox_1 |

Note that one Pfam accession can host several distinct binding modes — PP1c alone has three docked-motif modes, and the shared kinase accession PF00069 distinguishes CDK, CK1, CK2, GSK3, PKA, Akt, PLK, NEK, and GRK active sites only at the `domain` string level, not the Pfam level.

Sources: [interactome_builder.py](phase3/interactome_builder.py#L67-L149)

## Mapping Execution in the Interactome Builder

The function `build_interactome` consumes `slim_hits_refined.csv` (loaded in `main` from Phase 2 results) and performs the actual mapping in four steps per hit row:

1. **Parse targets** — the `targets` field is split on semicolons into individual host gene symbols.
2. **Instantiate host nodes** — first-seen host genes become nodes annotated with brain TPM from the curated `CNS_EXPRESSION` table, a derived `cns_specificity`, and a `cns_go_score` from the `GO_ANNOTATIONS` / `CNS_GO_TERMS` dictionaries.
3. **Create or aggregate the edge** — new edges get `cns_edge_weight = composite_score × cns_specificity` plus `domain` and `binding_mode` resolved via `DOMAIN_MOTIF_MAP`; pre-existing edges are aggregated instead.
4. **Return the graph** — the resulting bipartite `networkx.Graph` is serialized downstream as `interactome_edges.csv` and `interactome.graphml`.

```mermaid
flowchart TD
    A["slim_hits_refined.csv<br/>Phase 2 output"] --> B["build_interactome()"]
    B --> C["split targets on ';'"]
    C --> D{"host node exists?"}
    D -- "no" --> E["add host node:<br/>brain_tpm, cns_specificity,<br/>cns_go_score"]
    D -- "yes" --> F
    E --> F{"edge (viral, host)<br/>exists?"}
    F -- "no" --> G["add edge:<br/>cns_edge_weight = composite × cns_specificity<br/>domain + binding_mode from DOMAIN_MOTIF_MAP"]
    F -- "yes" --> H["aggregate:<br/>n_slims += 1<br/>max_composite = max(...)<br/>motif_classes.append<br/>pathways.add"]
    G --> I["interactome_edges.csv<br/>interactome.graphml"]
    H --> I
```

The **aggregation branch** is where domain-motif mapping becomes many-to-one: when distinct SLiMs — potentially of different classes — converge on the same viral-host gene pair, they collapse into a single edge whose `motif_classes` list accumulates, `n_slims` counts, and `max_composite` retains the strongest evidence. The domain attribute, however, is only set at first creation, so a multi-class edge reports the domain of its *first-seen* motif class.

> [!TIP]
> The CNS specificity normalizer is a fixed constant: `cns_specificity = log1p(brain_tpm) / log1p(350)`. The 350 corresponds to the maximum TPM in the curated expression table (YWHAG), so specificity values are bounded near 1.0 for the most brain-abundant hosts and scale down logarithmically for rare transcripts (interactome_builder.py#L406-L407, L280).

Sources: [interactome_builder.py](phase3/interactome_builder.py#L383-L442), [interactome_builder.py](phase3/interactome_builder.py#L859-L861), [interactome_builder.py](phase3/interactome_builder.py#L273-L311)

## How the Mapping Manifests in Outputs

Every mapped interaction is visible in three serialized artifacts. In `interactome_edges.csv`, each row exposes the mapped identity (`domain`, `binding_mode`) alongside quantitative evidence (`n_slims`, `max_composite`, `cns_edge_weight`). In `interactome.graphml`, the same attributes ride on graph edges for Gephi/Cytoscape consumption. Network metrics then aggregate over mapped edges — viral nodes receive `cns_weighted_degree` (sum of edge weights) and `pathways_targeted`, while host nodes expose their `viral_partners`. The visual result of the mapping is the bipartite network rendered by Phase 3:

![CNS Interactome Network](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase3/plots/cns_interactome_network.png?raw=true)

These mapped edges are also the substrate for the hypothesis machinery: the H1 test compares CNS-targeting scores between neurovirulence targets and controls, and Phase 5's switch candidates are drawn from motif pairs whose mapped host domains enable competitive binding. The mapping itself is class-level — every hit of a given class inherits identical domain annotations regardless of its position or predicted exposure; structural confidence per hit is handled separately by the pLDDT-based analysis described in [AlphaFold pLDDT Accessibility Estimation](12-alphafold-plddt-accessibility-estimation).

Sources: [interactome_builder.py](phase3/interactome_builder.py#L445-L493), [interactome_builder.py](phase3/interactome_builder.py#L877-L883)

## Position in the Pipeline

Domain-motif interaction mapping sits at the junction where sequence-level evidence becomes network-level biology. Its inputs come from the SLiM Discovery Engine, and its outputs feed the entire downstream analysis chain:

```mermaid
graph TD
    P1["Phase 1<br/>IDR & disorder prediction"] --> P2["Phase 2<br/>SLiM discovery & scoring"]
    P2 -->|"slim_hits_refined.csv<br/>motif_class + targets + pathway"| DM["Domain-Motif Mapping<br/>(this page)"]
    DM -->|"bipartite edges with<br/>domain + binding_mode"| P3["Phase 3<br/>interactome_edges.csv"]
    P3 --> P4["Phase 4<br/>expanded network"]
    P3 --> P5["Phase 5<br/>molecular switches"]
    P3 --> P6["Phase 6<br/>integration"]
```

To continue along the data flow, the next page details how these mapped edges are weighted, scored, and tested: [CNS-Weighted Bipartite Interactome](14-cns-weighted-bipartite-interactome). To revisit how the motif classes and their regex patterns were produced, see [ELM Motif Regex Database](9-elm-motif-regex-database) and [Composite SLiM Scoring Framework](10-composite-slim-scoring-framework).
