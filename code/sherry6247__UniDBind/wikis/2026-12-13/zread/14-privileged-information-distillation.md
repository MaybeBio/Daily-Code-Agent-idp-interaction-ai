

DNA-binding prediction models face a structural asymmetry: the most informative residue-level signals — DSSP-derived secondary structure, solvent accessibility, and disorder annotations — are either unavailable or expensive to produce for the novel, unannotated sequences an inference-time model must handle. UniDBind resolves this asymmetry with **privileged information distillation**: annotation-derived teachers operate only during training and transfer their knowledge into the deployed student through three parallel loss channels, so the inference path remains annotation-free while still benefiting from structural supervision. This page dissects the teacher branches, the distillation losses, the subset-gated training flow, and the engineering trade-offs that shape the design.

Sources: [model.py](mv_dbrpred/model.py#L635-L690), [data.py](mv_dbrpred/data.py#L363-L369)

## Privileged vs. Deployable Information

The distinction rests on a simple contract recorded in the `Batch` dataclass: the tensors `pssm`, `phys`, and `esm2` are always populated, while `ss`, `sasa`, and `disorder` are `Optional` and may be entirely absent for a batch. The loader tags every example with a `subset` label — `"structure"` or `"disorder"` — derived from which annotation file the protein originated from, and this tag travels with the batch into the model ([model.py](mv_dbrpred/model.py#L29-L52), [data.py](mv_dbrpred/data.py#L252-L283)). Privileged features are loaded per-protein only when their annotation roots (`ss_root`, `sasa_root`) are configured at training time, and the collator materializes the corresponding batch tensors only if *any* sample in the batch carries them ([data.py](mv_dbrpred/data.py#L363-L369), [data.py](mv_dbrpred/data.py#L411-L418)).

| Privileged signal | Tensor shape | Source | Teacher branch | Applicable subset |
| --- | --- | --- | --- | --- |
| Secondary structure | `(B, L, 3)` one-hot over `H/E/C` | DSSP via `mkdssp` preprocessing | `struct_branch` | `structure` |
| SASA | `(B, L, 1)` | DSSP-derived from PDB | `struct_branch` | `structure` |
| Disorder annotation | `(B, L, 1)` | Per-residue label track in the FASTA-like dataset files | `dis_branch` | `disorder` |

Sources: [data.py](mv_dbrpred/data.py#L21-L31), [preprocess_folder/readme.md](preprocess_folder/readme.md#L58-L64), [model.py](mv_dbrpred/model.py#L489-L501)

The following diagram makes the availability boundary explicit — solid edges form the deployed student path; dashed edges exist only while `model.training` is `True`:

```mermaid
flowchart LR
    subgraph STUDENT["Deployed student path (train + eval)"]
        ESM["ESM-2 (L, 1280)"] --> P1["proj_esm"]
        PSSM["PSSM (L, 20)"] --> P2["proj_pssm"]
        PH["Physchem (L, 7)"] --> P3["proj_phys"]
        P1 --> H["Fused representation H"]
        P2 --> H
        P3 --> H
    end
    subgraph TEACHERS["Privileged teachers (train only)"]
        SS["DSSP SS (L, 3)"] --> SB["struct_branch"]
        SASA["SASA (L, 1)"] --> SB
        DIS["Disorder (L, 1)"] --> DB["dis_branch"]
    end
    H -. "MSE + KL + InfoNCE" .-> SB
    H -. "MSE + KL + InfoNCE" .-> DB
```

The design is a form of Vapnik's *Learning Using Privileged Information* adapted to multi-view fusion: the teachers never appear in the exported model, but their supervision reshapes the shared representation the student carries into deployment.

Sources: [model.py](mv_dbrpred/model.py#L29-L52), [train.py](train.py#L53-L56)

## Teacher Branch Architecture

UniDBind instantiates two lightweight teacher encoders inside `MultiViewMoEModel` under the explicit comment *"Privileged branches (training only)"*: `struct_branch` consumes the concatenation of SS and SASA (`ss_dim + sasa_dim` input features), while `dis_branch` consumes the single-dimensional disorder track ([model.py](mv_dbrpred/model.py#L489-L501)). Both use the same `PrivilegedBranch` module — a two-layer MLP (`Linear → LayerNorm → GELU → Dropout → Linear`) that maps privileged inputs into the shared `hidden_dim` space and terminates in an auxiliary `Linear(hidden_dim, 1)` head whose outputs serve as **teacher logits** for logit-level distillation ([model.py](mv_dbrpred/model.py#L111-L140)). Each `forward` returns a pair `(h, logits)`, deliberately matching the student's dual needs of representation alignment and probability alignment.

The codebase also defines an `EnhancedPrivilegedBranch` — a cross-attention variant in which the student's fused sequence representation acts as *query* and the privileged projection as *key/value*, followed by a residual FFN ([model.py](mv_dbrpred/model.py#L309-L359)). Notably, the deployed wiring does **not** use it: both active calls in the training pass invoke the plain `PrivilegedBranch` with only the annotation tensor ([model.py](mv_dbrpred/model.py#L654-L674)). A commented-out call site (`self.dis_branch(batch.disorder, H, mask)`) confirms the richer variant was evaluated but abandoned for the current configuration.

| Property | `PrivilegedBranch` (deployed) | `EnhancedPrivilegedBranch` (dormant) |
| --- | --- | --- |
| Architecture | 2-layer MLP + LayerNorm | Projection + `MultiheadAttention` cross-attn + residual FFN |
| Inputs | Privileged features only | Privileged features **and** student representation `H_seq` |
| Output | `(h, logits)` | `(h, logits)` |
| Used by `MultiViewMoEModel` | Yes — both branches | No — defined but never instantiated |

Sources: [model.py](mv_dbrpred/model.py#L111-L140), [model.py](mv_dbrpred/model.py#L309-L359), [model.py](mv_dbrpred/model.py#L489-L501)

The module interaction graph below shows how the model owns the teachers, how the `Batch` feeds them, and where the three loss helpers sit:

```mermaid
classDiagram
    class MultiViewMoEModel {
        +PrivilegedBranch struct_branch
        +PrivilegedBranch dis_branch
        +ContrastiveDistillLoss contrastive_distill
        +float distill_temperature
        +_masked_mse(a, b, mask)
        +_kl_distill(student, teacher, mask)
        +forward(batch) outputs, losses
    }
    class PrivilegedBranch {
        +Linear head
        +forward(x) h, logits
    }
    class ContrastiveDistillLoss {
        +float temperature = 0.1
        +forward(H_seq, H_priv, y_res, mask)
    }
    class Batch {
        +Tensor ss
        +Tensor sasa
        +Tensor disorder
        +list subset
    }
    MultiViewMoEModel *-- PrivilegedBranch : "two teacher branches"
    MultiViewMoEModel *-- ContrastiveDistillLoss
    MultiViewMoEModel ..> Batch : "subset-gated masks"
```

Sources: [model.py](mv_dbrpred/model.py#L414-L501)

## Three Distillation Channels

Distillation operates at three complementary granularities, all implemented as private helpers or standalone modules of `MultiViewMoEModel`. The first channel is **representation alignment**: `_masked_mse` computes the mean squared difference between the student's fused `H` and the teacher's `h` across the feature dimension, averaged only over valid (unpadded) residue positions ([model.py](mv_dbrpred/model.py#L504-L511)). The second channel is **logit alignment**: `_kl_distill` softens both student and teacher residue logits with `sigmoid(logit / T)` and computes a per-residue *binary* KL divergence — `t·log(t/s) + (1−t)·log((1−t)/(1−s))` — masked to valid positions and scaled by the classic `T²` factor to preserve gradient magnitude ([model.py](mv_dbrpred/model.py#L512-L528)). The default temperature is `T = 4.0`, plumbed through the `--distill_temperature` CLI flag into the model constructor ([train.py](train.py#L84-L85), [train.py](train.py#L144-L158)).

The third channel is **binding-site contrastive alignment**: `ContrastiveDistillLoss` gathers the normalized student and teacher embeddings at positive binding residues (`y_res == 1` within the mask), builds a cosine-similarity matrix across all `N_pos` positions scaled by `temperature = 0.1`, and applies InfoNCE with identity labels — pushing each student embedding toward *its own* teacher embedding and away from other residues' ([model.py](mv_dbrpred/model.py#L361-L387)). This confines geometry-shaping pressure to the residues that matter most for the downstream task.

| Channel | Helper | Signal | Scope | Weight in `loss_distill` |
| --- | --- | --- | --- | --- |
| Representation | `_masked_mse` | `mean‖H − H_teacher‖²` | All valid residues | `1.0` |
| Logit | `_kl_distill` | Binary KL at temperature `T`, × `T²` | All valid residues | `1.0` |
| Contrastive | `ContrastiveDistillLoss` | InfoNCE over normalized embeddings | Binding residues only (`≥ 2` positives required) | `0.1` |

Sources: [model.py](mv_dbrpred/model.py#L504-L528), [model.py](mv_dbrpred/model.py#L361-L387), [train.py](train.py#L84-L85)

> [!TIP]
> The `_masked_mse` term backpropagates into the student's fused `H` itself — meaning the privileged teachers reshape the *shared* fusion → MoE → head pathway that survives at inference, not just a throwaway auxiliary network. This is the mechanism by which structural knowledge persists after the branches are discarded.

## Subset-Gated Training Flow

The distillation block is guarded by `if self.training:` and is driven entirely by per-sample subset masks. For the structure pathway, the code first verifies that `ss`, `sasa`, and `subset` annotations are present in the batch, concatenates the privileged tensors, and builds `struct_mask` as the boolean intersection of (`subset == "structure"` per sample) with the residue validity mask ([model.py](mv_dbrpred/model.py#L644-L651)). Only if any position survives does the branch fire, contributing all three losses ([model.py](mv_dbrpred/model.py#L653-L662)). The disorder pathway mirrors this with `dis_mask` over `subset == "disorder"` samples ([model.py](mv_dbrpred/model.py#L664-L683)). Each of the three accumulated losses is then divided by `n_priv` — the number of branches that actually fired — and combined into `loss_distill = loss_distill_rep + loss_distill_logit + 0.1 * loss_contrast` ([model.py](mv_dbrpred/model.py#L685-L690)).

The final total loss assigns distillation a moderate weight relative to the task losses: `1.0·loss_res + 0.5·loss_prot + 0.3·loss_distill + route_loss_weight·loss_route + 0.2·loss_hier` ([model.py](mv_dbrpred/model.py#L695-L703)). In evaluation mode the `else` branch rebuilds the loss dict *without* any distillation keys, so teacher branches are never invoked, validation metrics remain annotation-free, and the deployed model carries zero extra parameters or compute ([model.py](mv_dbrpred/model.py#L713-L723)). One observability subtlety: the per-step loss dictionary logs `loss_distill_rep` and `loss_distill_logit` individually, but neither the composite `loss_distill` nor `loss_contrast` is reported upstream ([model.py](mv_dbrpred/model.py#L704-L712)).

```mermaid
flowchart TD
    B["Batch with subset tags"] --> M{"training mode?"}
    M -- "eval" --> SKIP["Branches skipped — zero inference cost"]
    M -- "train" --> G1["struct_mask = subset=='structure' AND mask"]
    M --> G2["dis_mask = subset=='disorder' AND mask"]
    G1 --> SB["struct_branch(SS ⊕ SASA) → H_struct, struct_logits"]
    G2 --> DB["dis_branch(disorder) → H_dis, dis_logits"]
    SB --> C1["_masked_mse(H, H_t)"]
    SB --> C2["_kl_distill(res_logits, teacher_logits, T=4)"]
    SB --> C3["InfoNCE at binding sites (τ=0.1)"]
    DB --> C1
    DB --> C2
    DB --> C3
    C1 --> AVG["Divide each channel by n_priv"]
    C2 --> AVG
    C3 --> AVG
    AVG --> LD["loss_distill = rep + logit + 0.1·contrast"]
    LD --> TOT["total = 1.0·res + 0.5·prot + 0.3·distill + w·route + 0.2·hier"]
```

Sources: [model.py](mv_dbrpred/model.py#L644-L690), [model.py](mv_dbrpred/model.py#L695-L712)

> [!TIP]
> Subset gating makes mixed batches safe by construction: in a single mini-batch drawn from shuffled data, structure-annotated and disorder-annotated proteins contribute to disjoint teacher losses, preventing a disorder label (meaningless for a fully structured protein) from contaminating `struct_branch` training and vice versa.

## Design Trade-offs

| Aspect | Benefit | Trade-off |
| --- | --- | --- |
| Inference cost | Zero — teachers excluded from the eval loss path and never exported | Knowledge transfer is indirect; quality depends on how well teachers fit their narrow inputs |
| Subset gating | Disjoint supervision prevents label cross-talk between annotation tracks | Each branch only receives gradient signal from roughly half the training distribution per batch |
| Gradient coupling | Teacher MSE shapes the shared student representation `H` directly | Teachers receive gradients too, so weak teachers could drift rather than anchor — mitigated by their low capacity |
| Contrastive channel | Sharpens binding-site geometry where prediction quality matters most | Returns `0.0` silently when a batch has fewer than two positive residues ([model.py](mv_dbrpred/model.py#L376-L377)) |
| Disorder teacher | Uses an ultra-cheap 1-dimensional annotation | Weakest teacher input dimensionality; its logits carry little residue-local evidence beyond the label itself |

Two further implementation details deserve attention when extending this module. First, the binary KL in `_kl_distill` uses per-residue sigmoid probabilities rather than the categorical softmax of classical Hinton distillation — the natural choice for per-residue binary labels, but it means temperature softening acts on each logit independently rather than redistributing mass across classes. Second, the dormant `EnhancedPrivilegedBranch` suggests an explored direction where sequence queries attend to structural keys; if you re-enable it, remember its signature requires passing `H_seq` and `mask` at the call sites, unlike the deployed one-argument branch invocation.

Sources: [model.py](mv_dbrpred/model.py#L361-L387), [model.py](mv_dbrpred/model.py#L309-L359), [model.py](mv_dbrpred/model.py#L653-L674)

## Further Reading

Privileged distillation is one strand in UniDBind's broader training strategy. To understand how the student representation `H` being distilled is produced, continue to [Gated Multi-View Fusion](10-gated-multi-view-fusion) and [Mixture-of-Experts Routing](11-mixture-of-experts-routing); for the provenance of the SS/SASA annotations that feed `struct_branch`, see [Structure Features From DSSP](9-structure-features-from-dssp). The sibling losses sharing the total-loss formula are covered in [Imbalanced Loss Design](15-imbalanced-loss-design) and [Hierarchical Consistency Loss](16-hierarchical-consistency-loss), while the mechanics of how `subset` tags and optional tensors reach the batch are detailed in [Dataset Loader Internals](20-dataset-loader-internals). End-to-end CLI flags — including `--distill_temperature`, `--ss_root`, and `--sasa_root` — are catalogued in [Configuration And Scripts Reference](21-configuration-and-scripts-reference).
