

This page documents how the eleven-protein study dataset was constructed: **three neurovirulence target proteins** (ICP34.5, US3, pUL37) and **eight negative controls** selected from the same HSV-1 strain 17 proteome. It covers the case-control design logic, the control admission criteria, the programmatic UniProt retrieval pipeline, the accession validation and correction step, the ortholog layer, and how the final protein registry is consumed by every downstream phase. The selection step is the foundation for the composite-score contrast tested in [Statistical Hypothesis Testing](20-statistical-hypothesis-testing), and the sequences it produces feed directly into [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus).

## Case-Control Design Logic

The dataset follows a **case-control architecture**: the "cases" are proteins with established neurovirulence phenotypes, and the "controls" are HSV-1 proteins matched for disordered-region content but *not* classified as neurovirulence determinants. This pairing is what makes the project's primary hypothesis (H1) testable — the question is not "do these proteins have SLiMs?" but "are CNS-targeting SLiMs *enriched* in neurovirulence proteins relative to otherwise comparable viral proteins?" [Research Objectives O4](research-proposal.md#L103-L120) defines this as the core statistical contrast. The design intentionally samples both groups from the same proteome so that viral context, codon usage, and expression timing are held roughly constant.

```mermaid
graph TD
    U["HSV-1 strain 17 proteome<br/>(UniProt REST API)"] --> T["3 Targets — cases<br/>ICP34.5 · US3 · pUL37<br/>(literature-established neurovirulence determinants)"]
    U --> C["Control admission filter<br/>① IDR-containing ② not neurovirulence<br/>③ distinct functional classes"]
    C --> K["8 Controls<br/>ICP8 · UL42 · gD · VP11/12<br/>VP16 · VP22 · ICP27 · ICP22"]
    T --> A["sequences/targets/"]
    K --> B["sequences/controls/"]
    T --> O["sequences/orthologs/<br/>alphaherpesvirus ortholog panel"]
    A --> P1["Phase 1: consensus IDR maps"]
    B --> P1
    P1 --> H1["H1 contrast: targets vs controls<br/>(Mann–Whitney U)"]
```

Sources: [research-proposal.md](research-proposal.md#L95-L120), [README.md](README.md#L15-L22)

## The Three Neurovirulence Targets

The target set is fixed by literature: ICP34.5 (gene RL1, the neurovirulence factor that inhibits autophagy via its Beclin-1 binding domain), US3 (the serine/threonine kinase with anti-apoptotic activity), and pUL37 (the tegument protein whose C-terminal tail governs neuroinvasion and axonal transport). All three are retrieved from HSV-1 strain 17, making strain identity uniform across the study. The retrieval code pins each target to an explicit UniProt accession rather than a gene-name search, which keeps the dataset reproducible bit-for-bit.

| Protein | UniProt | Gene | Length | UniProt disorder annotations |
|---------|---------|------|--------|------------------------------|
| ICP34.5 | P36313 | RL1 | 248 aa | 1–129, 149–174 |
| US3 | P04413 | US3 | 481 aa | 12–63 |
| pUL37 | **P10221** | UL37 | 1123 aa | none (Tier 3 confidence) |

Note that pUL37's operative accession is **P10221**, not the P10218 shown in some earlier documents — this discrepancy was caught and corrected during curation (see the validation section below). Also note that the methods protocol's planning table projected ICP34.5 at 263 aa, while the retrieved P36313 canonical sequence measures 248 aa; the retrieval summary records the authoritative 248 aa figure used throughout the analysis.

Sources: [fetch_sequences.py](phase1/fetch_sequences.py#L11-L16), [sequence_retrieval_summary.json](phase1/results/sequence_retrieval_summary.json#L2-L21), [sequence_corrections.json](phase1/results/sequence_corrections.json#L2-L6), [methods-protocol.md](methods-protocol.md#L9-L18)

## Negative Control Admission Criteria

Controls are not arbitrary. The methods protocol requires candidate HSV-1 proteins to satisfy **all three** admission criteria: (1) predicted IDR length ≥ 30 residues, so every control actually has disordered sequence in which SLiMs *could* reside — this prevents the comparison from trivially succeeding because controls lack IDRs entirely; (2) no literature classification as a neurovirulence determinant, which defines the negative phenotype; and (3) representation of distinct functional classes, preventing the control set from being dominated by one protein family. The proposal sharpens criterion (1) as "predicted IDRs of comparable length" to the targets and criterion (3) as spanning DNA replication, capsid, and envelope functions.

The eight proteins admitted span the virus's functional repertoire: two DNA-replication proteins (ICP8, UL42), one envelope glycoprotein (gD), three tegument proteins (VP11/12, VP16, VP22), and two regulatory proteins (ICP27, ICP22). Every control carries at least one UniProt-annotated disordered region, confirming criterion (1) was applied:

| Control | UniProt | Gene | Length | Functional class | Disorder annotations |
|---------|---------|------|--------|------------------|----------------------|
| ICP8 (UL29) | P04296 | UL29 | 1196 aa | ssDNA binding / replication | 1158–1196 |
| UL42 | P10186 | UL42 | 334 aa | Polymerase processivity | 1–63, 79–104 |
| gD (US6) | P57083 | US6 | 394 aa | Envelope glycoprotein, entry | 275–301 |
| VP11/12 (UL46) | P10228 | UL46 | 511 aa | Tegument phosphoprotein | 42–130 |
| VP16 (UL48) | P06492 | UL48 | 490 aa | Transactivator, acidic activation domain | 12–35 |
| VP22 (UL49) | P10216 | UL49 | 596 aa | Tegument, intercellular spread | 76–106 |
| ICP27 (UL54) | P10238 | UL54 | 512 aa | mRNA export, RGG-box IDR | 1–243 |
| ICP22 (US1) | P04485 | US1 | 420 aa | Immediate-early regulatory | 1–172, 315–341, 373–393 |

Sources: [methods-protocol.md](methods-protocol.md#L20-L37), [research-proposal.md](research-proposal.md#L129-L146), [sequence_retrieval_summary.json](phase1/results/sequence_retrieval_summary.json#L22-L60), [fetch_sequences.py](phase1/fetch_sequences.py#L18-L28)

## Programmatic Retrieval from UniProt

Sequence acquisition is implemented in `phase1/fetch_sequences.py`, which encodes the entire roster as three module-level dictionaries — `TARGETS`, `CONTROLS`, and `ORTHOLOGS` — mapping display names to accessions, gene names, and descriptions. The fetcher requests each sequence from the UniProt REST endpoint `rest.uniprot.org/uniprotkb/{accession}.fasta`, and a companion metadata call to the `.json` endpoint extracts sequence length, organism, and any UniProt "Region: disordered" feature coordinates. Those annotations are recorded alongside each protein and later serve as an independent prior for the confidence-tier assignment described in [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus).

```mermaid
flowchart TD
    A["Roster dicts: TARGETS / CONTROLS / ORTHOLOGS"] --> B["GET uniprotkb/{acc}.fasta"]
    B --> C{"status 200 and<br/>FASTA header present?"}
    C -- "status 300<br/>(merged entry)" --> D["Parse redirect accession<br/>from UniProtKB: line, retry once"]
    D --> B
    C -- "transient error" --> E["Retry up to 3 attempts<br/>with 2 s backoff"]
    E --> B
    C -- yes --> F["GET uniprotkb/{acc}.json<br/>length · organism · disorder regions"]
    F --> G["Write FASTA to<br/>sequences/{targets,controls,orthologs}/"]
    G --> H["Record accession, length,<br/>disorder annotations"]
    H --> I{"more proteins?"}
    I -- yes --> J["sleep(1) rate limit"] --> B
    I -- no --> K["sequence_retrieval_summary.json"]
```

Three robustness features are worth noting. First, the fetcher handles **HTTP 300 (merged/split entries)** by parsing the `UniProtKB:` redirect line and recursively fetching the successor accession — UniProt merges obsolete entries, so this prevents silent failures as the database evolves. Second, transient network failures are retried up to three times with a 2-second pause. Third, every successful fetch is separated by a 1-second sleep, and all results (including failures) are persisted into `sequence_retrieval_summary.json`, which acts as the auditable provenance record for the entire dataset.

Sources: [fetch_sequences.py](phase1/fetch_sequences.py#L52-L70), [fetch_sequences.py](phase1/fetch_sequences.py#L73-L97), [fetch_sequences.py](phase1/fetch_sequences.py#L112-L170), [fetch_sequences.py](phase1/fetch_sequences.py#L198-L217)

## Accession Validation and Sequence Corrections

The initial retrieval pass surfaced real-world accession problems, recorded honestly in `sequence_retrieval_summary.json`: pUL37 was fetched under P10218 and returned only **275 aa** instead of the expected 1123 aa, and several ortholog entries came back with implausible lengths. A dedicated curation script, `phase1/fix_sequences.py`, re-fetches a hardcoded map of corrected accessions, overwrites the offending FASTA files, checks the corrected pUL37 entry for disorder annotations (finding none — consistent with its Tier 3 confidence assignment), and writes the corrections ledger to `sequence_corrections.json`.

| Sequence | Original accession | Corrected accession | Length after fix |
|----------|-------------------|---------------------|------------------|
| pUL37 (target) | P10218 (returned 275 aa) | **P10221** | 1123 aa |
| HSV2_UL37 (ortholog) | G9I242 (returned 532 aa) | G9I259 | 1114 aa |
| PRV_US3 (ortholog) | Q01139 | A0A0S2MM84 | 334 aa |
| PRV_UL37 (ortholog) | Q04532 | Q911W0 | 919 aa |

> [!TIP]
> The pUL37 case is a textbook UniProt accession trap: P10218 resolves to a short, distinct entry rather than the full-length strain 17 tegument protein. Because the expected length (1123 aa) was stated in the methods protocol before retrieval, the anomaly was detectable purely by length inspection. When reproducing this pipeline, always validate retrieved sequence lengths against expected values — the final verification loop in `fix_sequences.py` prints each target's length and FASTA header precisely for this purpose.

Sources: [fix_sequences.py](phase1/fix_sequences.py#L10-L33), [fix_sequences.py](phase1/fix_sequences.py#L55-L67), [sequence_corrections.json](phase1/results/sequence_corrections.json#L1-L22)

## The Ortholog Layer and Control Conservation References

Targets additionally get an **ortholog panel** from other alphaherpesviruses — HSV-2, VZV, PRV, BoHV-1, and EHV-1 — fetched into `sequences/orthologs/` during the same retrieval run. The final directory contains nine ortholog FASTA files: ICP34.5 has one HSV-2 ortholog (HSV2_RL1), US3 has four (HSV-2, VZV ORF66, BoHV-1, EHV-1), and pUL37 has two (HSV-2, VZV ORF21) after corrections; notably, `EHV1_UL37` is declared in the retrieval script but never landed in the final ortholog directory, so the pUL37 panel is two-species rather than the four originally attempted. These sequences power the cross-species conservation scoring covered in [Ortholog Conservation Filtering](11-ortholog-conservation-filtering) — that page owns the details.

The controls receive no alphaherpesvirus-wide panel. Instead, `phase2/control_orthologs_reference.json` provisions a single **HSV-2 ortholog accession** (with an NCBI protein fallback) for each of the eight controls, annotated with functional notes, so that conservation analysis can at least run on the control group:

| Control | HSV-2 gene | UniProt (HSV-2) | NCBI protein |
|---------|-----------|-----------------|--------------|
| ICP8_UL29 | UL29 | P89444 | AHG54717.1 |
| UL42 | UL42 | P13394 | AHG54730.1 |
| gD_US6 | US6 | P03172 | AHG54782.1 |
| VP11_12_UL46 | UL46 | P89440 | AHG54734.1 |
| VP16_UL48 | UL48 | P06492 | AHG54736.1 |
| VP22_UL49 | UL49 | P89437 | AHG54737.1 |
| ICP27_UL54 | UL54 | P28284 | AHG54742.1 |
| ICP22_US1 | US1 | P13289 | AHG54777.1 |

> [!TIP]
> The conservation evidence is **asymmetric by construction**: targets are scored against a multi-species alphaherpesvirus panel while controls are referenced against HSV-2 only. Any interpretation of conservation-filtered features across the H1 comparison must account for this depth mismatch — it is a deliberate trade-off of retrieval effort, documented rather than hidden.

Sources: [fetch_sequences.py](phase1/fetch_sequences.py#L30-L49), [sequence_retrieval_summary.json](phase1/results/sequence_retrieval_summary.json#L61-L128), [control_orthologs_reference.json](phase2/control_orthologs_reference.json#L1-L54)

## Dataset Registry and Downstream Consumption

The curated roster is re-encoded as an explicit eleven-entry `PROTEINS` registry in `phase1/phase1_complete.py`, each entry carrying a `category` tag (`target` or `control`) plus its *final* accession — note pUL37 appears here as P10221, the corrected value, while the README's UniProt table still lists the pre-correction P10218. Phase 1's FASTA loader resolves each protein by name, probing `sequences/targets/` before `sequences/controls/`, so the category in the registry and the directory layout are two redundant expressions of the same grouping. Everything downstream — per-residue annotation matrices, SLiM scans, the interactome's bipartite edges, and the switch candidate tables — inherits this grouping.

The group sizes are a direct consequence of the selection design: **n = 3 targets vs n = 8 controls**. This is acknowledged rather than buried — the power-analysis module exists specifically because Mann–Whitney U at these sample sizes has very limited power, and the simulation-based analysis reports a minimum detectable effect of **d = 2.25** for 80% power, classifying the study as severely underpowered. The selection page is therefore also the origin of the study's central statistical caveat, examined fully in [Post-Hoc Power Simulation](21-post-hoc-power-simulation).

Sources: [phase1_complete.py](phase1/phase1_complete.py#L18-L31), [phase1_complete.py](phase1/phase1_complete.py#L99-L120), [power_analysis.py](utils/power_analysis.py#L1-L6), [README.md](README.md#L97-L103)

## Reading Progression

Within the *Protein Dataset Construction* track, the natural next step is [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus), which consumes these FASTA files to produce per-residue IDR maps, followed by [Charge Patterning and Composition Analysis](8-charge-patterning-and-composition-analysis). For how the ortholog panel is turned into SLiM-level conservation scores, see [Ortholog Conservation Filtering](11-ortholog-conservation-filtering); for where the target/control grouping enters the statistical machinery, see [Statistical Hypothesis Testing](20-statistical-hypothesis-testing). The phase-by-phase context for these hand-offs is described in [Six-Phase Pipeline Architecture](5-six-phase-pipeline-architecture), and the on-disk artifacts are mapped in [Repository Layout and Outputs](4-repository-layout-and-outputs).