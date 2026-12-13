

Every prediction run of `run_alphafold.py` ends the same way: a directory full of files that answer two questions — *what is the predicted structure?* and *how much should you trust it?* This page walks through that output directory file by file, then explains each confidence metric (pLDDT, PAE, pTM, ipTM, `ranking_score`) in beginner-friendly terms, with pointers to where each one is computed in the source. It applies to **every** `--model` in this fork: all models write the same files through the same writer, and per-model differences (ranking formulas, extra files, embedding widths) are called out explicitly where they occur.

![colabfold-jax header](<https://github.com/sokrypton/colabfold-jax/blob/main/docs/header.jpg>?raw=true)

Sources: [output.md](/docs/output.md#L1-L6), [post_processing.py](/src/alphafold3/model/post_processing.py#L20-L31)

## Anatomy of the output directory

For each input job, results go into a directory named after the **sanitized job name** — a job called "My first fold (TEST)" writes to `My_first_fold_TEST`. If that directory already exists and is non-empty, a timestamp is appended to avoid destroying previous results, unless you pass `--force_output_dir`. The writer is `process_fold_input` in the main script, which sanitizes the name (`fold_input.sanitised_name()`) and hands it to `write_outputs` after inference completes.

Inside, the layout follows a simple rule: **one sub-directory per seed × sample combination** (`seed-<seed>_sample-<n>`, by default 5 samples per seed), plus **top-level files for the single best-ranked prediction**. The top-level trio — `<job>_model.cif`, `<job>_confidences.json`, `<job>_summary_confidences.json` — is always the highest-`ranking_score` prediction across everything that was run.

Sources: [output.md](/docs/output.md#L7-L14), [output.md](/docs/output.md#L20-L48), [run_alphafold.py](/run_alphafold.py#L1601-L1613), [run_alphafold.py](/run_alphafold.py#L1646-L1653)

```text
hello_fold/                                  # job "Hello Fold", 1 seed, 5 samples
├── seed-1234_distogram/                     # only with --save_distogram=true
│   └── hello_fold_seed-1234_distogram.npz
├── seed-1234_embeddings/                    # only with --save_embeddings=true
│   └── hello_fold_seed-1234_embeddings.npz
├── seed-1234_sample-0/                      # one dir per (seed, sample)
│   ├── hello_fold_seed-1234_sample-0_confidences.json
│   ├── hello_fold_seed-1234_sample-0_model.cif
│   └── hello_fold_seed-1234_sample-0_summary_confidences.json
├── ...                                      # samples 1-4, same three files
├── TERMS_OF_USE.md                          # licence text matching the weights used
├── hello_fold_confidences.json              # top-ranked sample's full confidences
├── hello_fold_data.json                     # input JSON + MSA/template data added by the pipeline
├── hello_fold_model.cif                     # top-ranked sample's coordinates
├── hello_fold_ranking_scores.csv            # seed, sample, ranking_score for every prediction
└── hello_fold_summary_confidences.json      # top-ranked sample's summary confidences
```

Sources: [output.md](/docs/output.md#L68-L103)

A few optional extras change this layout. `--save_distogram=true` adds one `.npz` per seed containing the raw `(num_tokens, num_tokens, 64)` distogram (nearly 3 GiB for a 5,000-token input). `--save_embeddings=true` adds per-seed trunk embeddings. `--use_msa_server` saves fetched alignments under `msas/<chain_id>_unpaired.a3m` and `msas/<chain_id>_paired.a3m`, and `--model=bioemu2` adds per-sample "physicality" reports. With `--compress_large_output_files=true`, the two largest per-sample files (mmCIF and full confidences JSON) are written zstandard-compressed with a `.zst` suffix.

Sources: [output.md](/docs/output.md#L27-L66), [output.md](/docs/output.md#L59-L63)

## How the three core files are produced

All three per-sample artifacts are born from a single inference result and flow through one function: `post_process_inference_result` in `post_processing.py`. First the mmCIF gets metadata blocks stamped in (software version + timestamp, model ID, and a legal comment). Then three dataclass-based JSON writers serialize the confidences. Finally `write_output` writes `model.cif`, `confidences.json`, and `summary_confidences.json` into the sample directory, optionally compressing, and drops `TERMS_OF_USE.md` alongside them.

Sources: [post_processing.py](/src/alphafold3/model/post_processing.py#L57-L96), [post_processing.py](/src/alphafold3/model/post_processing.py#L99-L131)

```mermaid
flowchart LR
    A["model.InferenceResult<br/>(coords + metadata + numerical data)"] --> B["post_process_inference_result"]
    B --> C["mmCIF + metadata<br/>model.cif"]
    B --> D["AtomConfidence<br/>(per-atom pLDDT → B-factors)"]
    B --> E["StructureConfidenceSummary<br/>summary_confidences.json"]
    B --> F["StructureConfidenceFull<br/>confidences.json"]
    C & D & E & F --> G["write_output()<br/>seed-…-sample-…/ directory"]
    G --> H["top-level: best ranking_score<br/>copied as <job>_model.cif etc."]
```

To read the diagram: the model's raw `InferenceResult` (coordinates, scalar metadata like `ptm`/`iptm`, and numerical arrays like `full_pae`) enters post-processing once; the four boxes on the right are the four artifacts every sample directory receives. Note that the per-atom pLDDT (`AtomConfidence`) is not written as a separate file — it is stored in the mmCIF's **B-factor column**, the standard crystallographic slot for per-atom uncertainty.

Sources: [post_processing.py](/src/alphafold3/model/post_processing.py#L60-L96), [confidence_types.py](/src/alphafold3/model/confidence_types.py#L112-L139)

> [!TIP]
> pLDDT travels inside the mmCIF as B-factors — so any molecular viewer (ChimeraX, PyMOL) will color by confidence automatically, no extra parsing needed.

## The four core confidence metrics

AlphaFold 3 inherits the confidence vocabulary of AlphaFold 2 and AlphaFold-Multimer, with four headline metrics. **pLDDT** is a per-atom score on a 0–100 scale (higher = more confident) that predicts a modified LDDT measuring how well local distances around each atom would match the truth; for ligand atoms only distances to polymers count, and DNA/RNA use a wider 30 Å radius instead of 15 Å. **PAE** (predicted aligned error) is a token×token matrix estimating the error in the *relative* position of two tokens — for proteins/nucleic acids this uses backbone frames, while small molecules and modified residues get a frame built per atom from its nearest reference-conformer neighbors.

Sources: [output.md](/docs/output.md#L105-L126)

**pTM** and **ipTM** both derive from the TM-score, a global measure of structural accuracy: pTM scores the fold of the whole complex, ipTM scores only the cross-chain interfaces. Practical interpretation: pTM above ~0.5 suggests the overall fold is roughly right; ipTM above 0.8 means a confident high-quality prediction, below 0.6 usually means failure, and 0.6–0.8 is a gray zone. Two caveats worth remembering: TM-scores are unreliable for tiny inputs (fewer than 20 tokens get a pTM below 0.05 — trust PAE/pLDDT there), and ipTM is NaN for single-chain predictions because there is no interface.

Sources: [output.md](/docs/output.md#L127-L147)

| Metric | Shape / scale | High value means | Stored in |
|---|---|---|---|
| pLDDT | one value per **atom**, 0–100 | locally accurate geometry | mmCIF B-factors + `atom_plddts` |
| PAE | **token × token** matrix, Å | (low PAE) mutually consistent placement | `pae` (full JSON) |
| pTM | scalar, 0–1 | whole-complex fold correct (>0.5 good) | `ptm` (summary JSON) |
| ipTM | scalar, 0–1 | interfaces correct (>0.8 good, <0.6 bad) | `iptm` (summary JSON) |

Sources: [output.md](/docs/output.md#L105-L147), [confidence_types.py](/src/alphafold3/model/confidence_types.py#L160-L187)

## summary_confidences.json — scalars and chain-level scores

The summary JSON is the file you'll read first: small, self-contained, and designed for ranking and filtering. Its fields are produced by `StructureConfidenceSummary`, built straight from the inference result's metadata, rounded to 2 decimals, and serialized with NaN replaced by `null` so the file is always valid JSON.

Sources: [confidence_types.py](/src/alphafold3/model/confidence_types.py#L160-L230), [confidence_types.py](/src/alphafold3/model/confidence_types.py#L35-L43)

| Field | Shape | Meaning |
|---|---|---|
| `ptm` / `iptm` | scalar 0–1 | global fold / interface confidence |
| `fraction_disordered` | scalar 0–1 | fraction of the structure predicted disordered (measured via accessible surface area) |
| `has_clash` | boolean | significant atomic clashes (>100 clashing atoms in a chain, or >50% of a chain clashing) |
| `ranking_score` | scalar in [−100, 1.5] | composite score for picking the best sample (see next section) |
| `chain_pair_pae_min` | [num_chains, num_chains] | lowest PAE between chain i and j — correlates with whether two chains interact at all; can separate binders from non-binders |
| `chain_pair_iptm` | [num_chains, num_chains] | interface quality per chain pair (diagonal = per-chain pTM); ideal for ranking a known interaction, e.g. antibody–antigen |
| `chain_ptm` | [num_chains] | pTM restricted to a single chain — rank individual chains |
| `chain_iptm` | [num_chains] | average interface confidence of a chain against *all others* — rank a chain (often a ligand) whose binding partners you don't know |
| `chain_ids` | [num_chains] | chain IDs, same ordering as every chain-level array |

Sources: [output.md](/docs/output.md#L174-L221), [confidence_types.py](/src/alphafold3/model/confidence_types.py#L189-L208)

The chain-level scores are computed in `pae_metrics`: the model's PAE is first reduced to per-chain-pair aggregates (`chain_pair_pae_mean` / `chain_pair_pae_min`), and per-pair ipTM values come from `chain_pairwise_predicted_tm_scores`, which masks to two chains at a time and returns NaN for pairs with no valid frames (e.g. single-ion "chains" lack well-defined frames).

Sources: [confidences.py](/src/alphafold3/model/confidences.py#L486-L561), [confidences.py](/src/alphafold3/model/confidences.py#L653-L691), [confidences.py](/src/alphafold3/model/confidences.py#L406-L410)

## confidences.json — the full arrays

The full JSON holds the big 1D and 2D arrays you need for per-residue or per-contact analysis. `pae` is the [num_tokens, num_tokens] matrix where element (i, j) is the predicted error of token j's position when aligned using token i's frame; `atom_plddts` is the per-atom pLDDT (identical to the B-factor column); `contact_probs` gives, for every token pair, the predicted probability of being within 8 Å; and the `token_chain_ids`, `token_res_ids`, `atom_chain_ids` arrays map every row of those matrices back to a chain and residue so the file is self-describing. This file can be large, which is exactly why it is one of the two files affected by `--compress_large_output_files`.

Sources: [output.md](/docs/output.md#L223-L239), [output.md](/docs/output.md#L65-L66), [confidence_types.py](/src/alphafold3/model/confidence_types.py#L233-L293)

## Reading pLDDT: the H/M/L/D categories

For quick visual triage, per-atom pLDDT values are binned into four named categories, also encoded as single characters in the JSON. The thresholds come straight from `ConfidenceCategory.from_confidence_score`, and `AtomConfidence` attaches one category to every atom of the predicted structure.

Sources: [confidence_types.py](/src/alphafold3/model/confidence_types.py#L46-L92), [confidence_types.py](/src/alphafold3/model/confidence_types.py#L95-L139)

| Category | Char | pLDDT range | Interpretation |
|---|---|---|---|
| HIGH | `H` | 90–100 | near-exact backbone/sidechain placement |
| MEDIUM | `M` | 70–90 | broadly correct, minor deviations |
| LOW | `L` | 50–70 | rough topology only |
| DISORDERED | `D` | 0–50 | unstructured or unreliable — treat as a ribbon suggestion, not coordinates |

## ranking_score and picking the best sample

By default the model samples **five predictions per seed**; run several seeds and you'll have dozens of candidates. The top-level files always contain the single best one, and `ranking_score` decides what "best" means: it folds pTM, ipTM, disorder, and clashes into one number — `0.8 × ipTM + 0.2 × pTM + 0.5 × fraction_disordered − 100 × has_clash` — with the caveat that the clash and disorder terms make it valid **only for ranking**, not as an absolute quality measure. The implementation falls back to pure pTM when ipTM is NaN (single chains). Every candidate's score lands in `<job>_ranking_scores.csv`, with a `model` column added when samples come from different parameter sets (e.g. AlphaFold 2 with `--af2_num_models` > 1).

Sources: [output.md](/docs/output.md#L51-L55), [output.md](/docs/output.md#L154-L170), [confidences.py](/src/alphafold3/model/confidences.py#L57-L60), [confidences.py](/src/alphafold3/model/confidences.py#L195-L207)

One formula does not fit all models — this fork reproduces each model's **own** ranking behavior:

| Model family | ranking_score formula | Notes |
|---|---|---|
| alphafold3 | 0.8·ipTM + 0.2·pTM + 0.5·disorder − 100·clash | reference implementation |
| protenix1 / protenix2 / mol1 | 0.8·ipTM + 0.2·pTM − 100·clash | drops the disorder term; clashes between polymer chains only |
| helixfold3 | 0.8·ipTM + 0.2·pTM − 1·clash | tiny clash penalty, polymer chains only |
| bioemu2 | NaN | no confidence head — confidence fields written as `null` |

Sources: [output.md](/docs/output.md#L192-L200), [confidences.py](/src/alphafold3/model/confidences.py#L580-L595), [confidences.py](/src/alphafold3/model/confidences.py#L738-L758)

If you care about a *specific* interaction rather than the whole complex, don't rank by `ranking_score` — rank by the chain-level fields instead (`chain_pair_iptm` for a known pair, `chain_iptm` for "does this chain bind anything?"). This is the recommended workflow for, e.g., antibody–antigen modeling.

Sources: [output.md](/docs/output.md#L167-L170), [output.md](/docs/output.md#L206-L219)

> [!TIP]
> Don't forget `fraction_disordered`: a high value with a great ipTM often means the model confidently predicted a long flexible tail — check the D-category pLDDT regions before docking the whole complex.

## Optional outputs: distogram, embeddings, and chirality

Two opt-in flags export the model's internal representations for downstream analysis. The **distogram** `.npz` (one key `distogram`, float16, shape `(num_tokens, num_tokens, 64)`) is the binned inter-token distance distribution from the trunk. The **embeddings** `.npz` carries two keys: `single_embeddings` of shape `(num_tokens, 384)` and `pair_embeddings` of shape `(num_tokens, num_tokens, 128)` — those are AlphaFold 3's trunk widths; other ported models write their own. Both load with plain `numpy.load`.

Sources: [output.md](/docs/output.md#L27-L41), [output.md](/docs/output.md#L241-L263), [post_processing.py](/src/alphafold3/model/post_processing.py#L134-L146)

Finally, the AlphaFold 3 paper applied a chirality-aware penalty during ranking to suppress inverted ligand stereocenters; this repo exposes the equivalent machinery as `compare_chirality` in `model/scoring/chirality.py`, which checks predictions against CCD reference structures or user-supplied RDKit molecules — useful if you run many seeds and want to filter chiral errors yourself.

Sources: [output.md](/docs/output.md#L265-L276)

## Putting it together: a practical recipe

A typical first run then looks like this: run one seed (5 samples), open `<job>_model.cif` in a viewer colored by B-factor, read `summary_confidences.json` for the headline `iptm`/`ranking_score`, and consult `chain_pair_pae_min` to check whether two chains actually contact each other. If interfaces matter, re-run with 2–3 seeds and rank by `chain_pair_iptm` from the CSV-backed `ranking_scores.csv`.

```mermaid
flowchart TD
    A["Run inference<br/>(N seeds × 5 samples)"] --> B["read <job>_ranking_scores.csv"]
    B --> C{"ranking by what?"}
    C -- "whole complex" --> D["ranking_score<br/>(top-level files = best)"]
    C -- "known pair e.g. Ab–Ag" --> E["chain_pair_iptm"]
    C -- "one chain / ligand" --> F["chain_iptm"]
    D & E & F --> G["inspect per-sample dir:<br/>model.cif (B-factor = pLDDT)<br/>summary_confidences.json<br/>confidences.json (PAE matrix)"]
    G --> H{"ipTM 0.6–0.8 gray zone?"}
    H -- yes --> I["more seeds, check chain_pair_pae_min<br/>and D-category pLDDT regions"]
    H -- no --> J["done"]
```

Sources: [output.md](/docs/output.md#L154-L170), [output.md](/docs/output.md#L127-L141)

## Where to go next

You now know what lands on disk and how to judge it. The natural next steps in this catalog:

- **How you got here** — the inputs that produced these files: [Input JSON Format](4-input-json-format)
- **What the numbers mean mechanically** — how the confidence heads produce pLDDT/PAE inside the network: [Confidence Heads & pLDDT/PAE](10-confidence-heads-and-plddt-pae)
- **Where these metrics are wired in** — the model architecture they hang off: [Architecture Overview](6-architecture-overview)
- **Making output writing faster/cheaper** — memory and compression trade-offs: [Performance, Memory & GPU Portability](23-performance-memory-and-gpu-portability)
