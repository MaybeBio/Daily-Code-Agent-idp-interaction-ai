

PepTron's central training innovation is the **probabilistic mixing of two structurally heterogeneous data domains** — experimentally resolved PDB chains and conformationally disordered IDRome ensembles — into a single training loop. This strategy enables a unified model that learns both folded structure prediction and intrinsically disordered region (IDR) ensemble generation from a shared set of weights, governed by per-dataset sampling probabilities and domain-specific stochastic filters.

## Dual-Domain Data Composition

The training set is constructed as a **weighted mixture** of two `OpenFoldSingleDataset` instances, unified under the `OpenFoldDataset` container. Each domain contributes its own data directory, MSA alignment directory, and chain metadata CSV, but shares the same feature pipeline and model configuration:

```python
pdb_trainset = OpenFoldSingleDataset(
    data_dir=config.training["train_data_dir_pdb"],
    alignment_dir=config.training["train_msa_dir_pdb"],
    pdb_chains=pdb_chains,
    config=config.data, mode='train',
    subsample_pos=config.training["sample_train_confs_pdb"],
)

idp_trainset = OpenFoldSingleDataset(
    data_dir=config.training["train_data_dir_idp"],
    alignment_dir=config.training["train_msa_dir_idp"],
    pdb_chains=idp_chains,
    config=config.data, mode='train',
    subsample_pos=config.training["sample_train_confs_idp"],
)

trainset = OpenFoldDataset(
    [pdb_trainset, idp_trainset],
    [config.training["dataset_prob_pdb"], config.training["dataset_prob_idp"]],
    config.training["train_epoch_len"]
)
```

The default mixing weights are **PDB = 0.3** and **IDRome = 0.7**, biasing training toward the disordered domain. This reflects the fact that IDRome samples provide multi-conformational supervision (ensemble-level structural diversity) that is critical for the flow matching objective, while PDB data provides strong single-structure anchors that stabilize backbone geometry learning.

Sources: [train.py](peptron/train.py#L265-L289), [config.py](peptron/model/config.py#L802-L803)

## Stochastic Dataset Blending: OpenFoldDataset

The `OpenFoldDataset` class implements the blending mechanism with three layered stochastic operations, producing `epoch_len` total samples per epoch:

```mermaid
flowchart TD
    A["Epoch Start: <b>reroll()</b>"] --> B["torch.multinomial<br/>over dataset probabilities<br/>(PDB: 0.3, IDRome: 0.7)"]
    B --> C{"Dataset Index?"}
    C -->|"PDB (idx=0)"| D["looped_samples(0)<br/>PDB candidate cache"]
    C -->|"IDP (idx=1)"| E["looped_samples(1)<br/>IDRome candidate cache"]
    D --> F["Deterministic Filter<br/>resolution ≤ 9Å<br/>no single-AA dominance"]
    E --> F
    F --> G["Stochastic Filter<br/>cluster-size weighting<br/>length-dependent weighting"]
    G --> H["torch.multinomial<br/>accept/reject per candidate"]
    H --> I["Accepted sample →<br/>(dataset_idx, datapoint_idx)"]
    I --> J["Append to self.datapoints"]
    J --> K{epoch_len reached?}
    K -->|No| B
    K -->|Yes| L["Epoch ready:<br/>__getitem__ dispatches to<br/>constituent dataset"]
```

**Step 1 — Dataset Selection** (`reroll`): At epoch initialization, `torch.multinomial` draws `epoch_len` samples from the dataset probability vector `[0.3, 0.7]`, producing a sequence of dataset indices. This determines how many samples come from each domain within the epoch.

**Step 2 — Deterministic Filtering**: Each candidate chain must pass `deterministic_train_filter`, which rejects entries with resolution > 9.0 Å or where a single amino acid exceeds 80% of the sequence. This pre-filter removes low-quality and degenerate sequences regardless of domain.

**Step 3 — Stochastic Filtering** (`get_stochastic_train_filter_prob`): Accepted candidates are then subjected to a probabilistic accept/reject based on two multiplicative factors: (a) **cluster-size inverse weighting** — sequences from larger MMseqs2 clusters (at 0.4 sequence identity threshold) are down-sampled proportionally, reducing redundancy from homologous chains; and (b) **length-dependent weighting** — computed as `(max(min(L, 512), 256)) / 512`, which moderately up-weights sequences in the 256–512 residue range while down-weighting very short chains.

Sources: [data.py](peptron/data/data.py#L258-L346), [data.py](peptron/data/data.py#L214-L255)

## Domain-Specific Data Handling

The two domains differ fundamentally in their ground-truth structural representation, which is handled through distinct `subsample_pos` and `num_confs` strategies:

| Aspect | PDB Domain | IDRome Domain |
|--------|-----------|---------------|
| **Ground truth** | Single static structure | Multi-frame conformational ensemble |
| **Storage format** | `.npz` with `all_atom_positions` shape `[N_res, 37, 3]` | `.npz` with `all_atom_positions` shape `[N_frames, N_res, 37, 3]` |
| **`subsample_pos`** | `False` — use single structure | `True` — randomly sample one frame per epoch |
| **Training sample** | Deterministic per chain | Stochastic — different conformer each visit |
| **Preparation** | Standard mmCIF → features via OpenFold | MD trajectory (`.xtc`/`.pdb`) → per-frame features via `prep_idrome.py` |

When `subsample_pos=True` (IDRome), `__getitem__` randomly selects a frame index via `np.random.randint(0, N)`, indexing into the stacked `all_atom_positions` array. This means the **same IDRome chain produces different training targets across epochs**, teaching the model to predict the full conformational distribution rather than a single structure.

For validation, the current default uses **PDB-only validation** (CAMEO2022 test set). An optional IDRome validation set (`idp_valset`) is defined but commented out in the training loop, indicating that PDB-based structure metrics (RMSD, GDT-TS) serve as the primary generalization signal.

Sources: [data.py](peptron/data/data.py#L168-L196), [train.py](peptron/train.py#L291-L313), [prep_idrome.py](dataprep/prep_idrome.py#L148-L182)

## IDRome Data Preparation Pipeline

The IDRome domain requires specialized preprocessing that converts molecular dynamics trajectories into OpenFold-compatible feature files. The `prep_idrome.py` script drives this conversion:

1. **Input**: An IDRome entry defined by a `.pdb` topology file and `.xtc` trajectory file (compressed MD frames)
2. **Per-frame extraction**: Each frame is saved to a temporary PDB, parsed into a `Protein` dataclass, and featurized via `make_protein_features` (OpenFold's standard feature extractor)
3. **Ensemble stacking**: All frames' `all_atom_positions` are stacked into a single `[N_frames, N_res, 37, 3]` tensor, replacing the per-frame position array
4. **Output**: A compressed `.npz` file containing the full ensemble alongside standard OpenFold features

The process runs over entries listed in split CSVs (e.g., `splits/IDRome_DB-train.csv` with ~20,159 entries, `splits/IDRome_DB-val.csv` with ~2,242 entries), each annotated with UniProt identifier, sequence (`seqres`), and chain length.

Sources: [prep_idrome.py](dataprep/prep_idrome.py#L148-L182), [IDRome_DB-train.csv](splits/IDRome_DB-train.csv#L1-L10)

## Training Configuration Presets

The `peptron_o_mixed` preset (the default config loaded at training entry point) configures the mixed training regime:

```python
# peptron_o_mixed preset
c.model.template.enabled = False
c.data.common.max_recycling_iters = 0
c.data.common.use_templates = False
c.data.train.crop_size = 512
c.model.flow_matching.noise_prob = 0.5
c.model.flow_matching.self_cond_prob = 0.5
c.model.flow_matching.extra_input_prob = 0.5
```

This contrasts with the `peptron_o_pdb_idrome` preset used for later-stage fine-tuning, which shifts toward **higher noise conditioning** (`noise_prob = 0.9`) and **disables self-conditioning** (`self_cond_prob = 0.0`), reflecting a curriculum from balanced exploration to focused denoising refinement:

| Preset | `noise_prob` | `self_cond_prob` | `extra_input_prob` | Training Phase |
|--------|-------------|-----------------|-------------------|---------------|
| `peptron_o_mixed` | 0.5 | 0.5 | 0.5 | Initial mixed training |
| `peptron_o_pdb_idrome` | 0.9 | 0.0 | 0.5 | Fine-tuning |
| `peptron_o_pdb_idrome_violation` | 0.9 | 0.0 | 0.5 | Violation-weighted fine-tuning |

The **crop size of 512** residues applies uniformly to both domains during training, ensuring consistent memory footprint regardless of whether a sample originates from PDB or IDRome.

Sources: [config.py](peptron/model/config.py#L125-L149), [config.py](peptron/model/config.py#L691-L696)

## Chain Filtering and Temporal Cutoff

For the PDB domain, an additional **temporal cutoff filter** is applied when `filter_chains=True` (the default). After loading cluster information from MMseqs2-generated cluster files, PDB chains are filtered to exclude any chain with `release_date >= train_cutoff` (default: `"2020-05-01"`). This prevents information leakage from structures that may appear in validation sets (CAMEO2022) and implements a time-based train/test split:

```python
if filter_chains:
    clusters = load_clusters(config.training["train_clusters"])
    pdb_chains = pdb_chains.join(clusters)
    pdb_chains = pdb_chains[pdb_chains.release_date < config.training["train_cutoff"]]
```

The `load_clusters` function parses cluster files where each line contains space-separated chain names belonging to the same sequence cluster. Cluster sizes are joined to the chain metadata to enable the stochastic cluster-size inverse weighting during sampling.

Sources: [train.py](peptron/train.py#L260-L263), [train.py](peptron/train.py#L55-L62), [cluster_chains.py](dataprep/cluster_chains.py#L16-L35)

## Architecture of the Mixed Training Loop

The following diagram shows how the dual-domain data flows through the complete training infrastructure:

```mermaid
flowchart LR
    subgraph Data Preparation
        P1["PDB mmCIFs"] --> P2["unpack_mmcif.py"]
        P3["IDRome .xtc/.pdb"] --> P4["prep_idrome.py"]
    end
    subgraph Split & Index
        P2 --> S1["split.py → train/val/test"]
        P4 --> S2["IDRome_DB-train.csv<br/>IDRome_DB-val.csv"]
    end
    subgraph MSA Generation
        S1 --> M1["make_msas.sh<br/>(MMseqs2 → UniRef30)"]
        S2 --> M1
    end
    subgraph Dataset Construction
        M1 --> D1["OpenFoldSingleDataset<br/>(PDB, subsample_pos=False)"]
        M1 --> D2["OpenFoldSingleDataset<br/>(IDRome, subsample_pos=True)"]
        D1 --> D3["OpenFoldDataset<br/>weights=[0.3, 0.7]<br/>+ stochastic filters"]
        D2 --> D3
    end
    subgraph Training
        D3 --> T1["ESMFoldDataModule"]
        T1 --> T2["peptron_forward_step<br/>(flow matching)"]
        T2 --> T3["MegatronStrategy<br/>distributed backprop"]
    end
```

> [!TIP]
> The 0.3/0.7 PDB-to-IDRome ratio is not arbitrary — it balances the model's exposure to well-resolved structural anchors (which teach precise backbone geometry) against the much richer per-sample supervision from IDRome ensembles (which teach conformational diversity). When adjusting this ratio, monitor validation RMSD on PDB structures alongside ensemble-level metrics on IDRome to detect domain collapse.

> [!TIP]
> The `subsample_pos=True` flag for IDRome is the key mechanism that converts a deterministic single-structure training target into a stochastic ensemble target. Without it, the model would overfit to whichever IDRome frame was stored first, losing the distributional signal that makes flow matching meaningful for disordered regions.

Sources: [train.py](peptron/train.py#L254-L320), [config.py](peptron/model/config.py#L770-L818), [data.py](peptron/data/data.py#L258-L346)

## Next Steps

With the data mixing strategy understood, the natural progression is to examine how the model quantifies prediction quality across both domains via the composite loss function: [Loss Functions and Validation Metrics](13-loss-functions-and-validation-metrics). For the distributed infrastructure that makes this mixed training feasible at scale, see [Megatron Distributed Training](14-megatron-distributed-training).