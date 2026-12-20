

PepTron's training objective and evaluation framework inherit the multi-component loss architecture of AlphaFold/OpenFold while integrating flow-matching-specific supervision. The loss module decomposes structure prediction quality across **geometric frame alignment**, **distance distribution**, **torsion angle**, **confidence calibration**, and **structural violation** channels — each targeting a distinct aspect of protein geometry. Validation metrics complement these with reference-free (lDDT) and reference-dependent (DRMSD, GDT-TS, GDT-HA) scores computed on the flow-matched inference output.

Sources: [loss.py](peptron/model/loss.py#L1-L40), [flow.py](peptron/model/flow.py#L1-L40)

## Loss Architecture Overview

The total training loss aggregates six independently weighted sub-losses, each operating on different geometric representations of the predicted structure. The following diagram captures their dependency hierarchy and the data representations they consume:

```mermaid
graph TD
    subgraph "Geometric Frame Losses"
        FAPE["compute_fape<br/>(Frame-Aligned Point Error)"]
        BB["backbone_loss<br/>(SE(3) backbone FAPE)"]
        SC["sidechain_loss<br/>(rigid group FAPE)"]
        FL["fape_loss<br/>(weighted BB + SC)"]
    end

    subgraph "Distributional Losses"
        DL["distogram_loss<br/>(pairwise distance bins)"]
        TL["tm_loss<br/>(predicted TM-score bins)"]
        LL["lddt_loss<br/>(predicted lDDT bins)"]
    end

    subgraph "Angle Losses"
        TAL["torsion_angle_loss<br/>(unnormalized 2D vectors)"]
        SCL["supervised_chi_loss<br/>(chi dihedral supervision)"]
    end

    subgraph "Violation Losses"
        BRB["between_residue_bond_loss<br/>(peptide bond geometry)"]
        BRC["between_residue_clash_loss<br/>(inter-residue steric clashes)"]
        WRV["within_residue_violations<br/>(intra-residue steric)"]
        FSV["find_structural_violations"]
        VL["violation_loss<br/>(combined violation penalty)"]
    end

    FAPE --> BB --> FL
    FAPE --> SC --> FL
    BRB --> FSV --> VL
    BRC --> FSV
    WRV --> FSV

    style FAPE fill:#e8f4fd,stroke:#2980b9,stroke-width:2px
    style FL fill:#d5f5e3,stroke:#27ae60,stroke-width:2px
    style VL fill:#fde8e8,stroke:#e74c3c,stroke-width:2px
```

The **fape_loss** serves as the primary geometric supervision signal, operating on SE(3) frame representations. The **distogram_loss**, **tm_loss**, and **lddt_loss** provide distributional supervision by comparing predicted logit distributions against binned ground-truth values. The **violation_loss** acts as a regularization term penalizing physically impossible structures.

Sources: [loss.py](peptron/model/loss.py#L43-L291), [loss.py](peptron/model/loss.py#L536-L582), [loss.py](peptron/model/loss.py#L1354-L1373)

## Frame-Aligned Point Error (FAPE)

The **FAPE** loss is PepTron's core geometric objective. It measures the average distance error between predicted and ground-truth atom positions after transforming both into a common local coordinate frame defined by backbone rigid transformations. This frame-alignment property makes FAPE **invariant to global SE(3) transformations** — a critical requirement for structure prediction where the absolute coordinate system is arbitrary.

The `compute_fape` function accepts predicted and ground-truth frames (as `Rigid` objects), their corresponding positions, binary masks, a `length_scale` for normalization, and an optional `l1_clamp_distance` for clamping outlier errors:

```
FAPE = (1/N_frames * 1/N_pts) * Σ_i Σ_j clamp(||T_i^pred(x_j^pred) - T_i^gt(x_j^gt)||) / length_scale
```

Where `T_i` denotes the local frame transformation obtained by inverting frame `i`, and the clamp prevents gradient explosion from large alignment errors. The implementation uses **FP16-friendly sequential summation** instead of a single division to avoid numerical issues in mixed-precision training.

Sources: [loss.py](peptron/model/loss.py#L88-L159)

### Backbone and Sidechain FAPE

The `backbone_loss` constructs predicted rigid transformations from the model's `traj` output (tensor-7 representation: quaternion + translation) and ground-truth from the 4×4 homogeneous backbone tensor. It supports an optional **clamped/unclamped FAPE interpolation** via `use_clamped_fape`, which blends between a clamped version (cutoff at 10Å) and an unclamped version to stabilize early training while preserving gradient signal for well-predicted regions.

The `sidechain_loss` operates on the rigid group frames and atom positions from the structure module's final iteration. It handles **symmetry-aware ground truth** by blending `rigidgroups_gt_frames` and `rigidgroups_alt_gt_frames` according to `alt_naming_is_better`, which selects the optimal naming convention for symmetric atom groups (e.g., the two equivalent oxygen atoms on the terminal carboxyl group).

The combined `fape_loss` applies configurable weights:

```python
loss = config.backbone.weight * bb_loss + config.sidechain.weight * sc_loss
```

Sources: [loss.py](peptron/model/loss.py#L162-L291)

## Torsion Angle Losses

### Direct Torsion Angle Loss

The `torsion_angle_loss` operates on **unnormalized 2D vectors** (sin, cos) rather than raw angles, avoiding discontinuity at ±π. Given predicted angles `a`, ground-truth `a_gt`, and alternate ground-truth `a_alt_gt` (accounting for π-periodicity), the loss selects the minimum squared distance:

```
l_torsion = mean(min(||a_norm - a_gt||², ||a_norm - a_alt_gt||²))
l_angle_norm = mean(|norm(a) - 1|)
loss = l_torsion + 0.02 * l_angle_norm
```

The `l_angle_norm` term penalizes deviation from unit norm, encouraging the network to produce well-normalized angle predictions. The weight 0.02 reflects that normalization is a secondary concern relative to angular accuracy.

Sources: [loss.py](peptron/model/loss.py#L64-L85)

### Supervised Chi Loss

The `supervised_chi_loss` (Algorithm 27 from AlphaFold) extends torsion supervision to the **chi dihedral angles** (sidechain rotamers). It handles π-periodic chi angles by computing both the direct and shifted errors, then taking the minimum:

```
sq_chi_error = min(||true_chi - pred||², ||true_chi_shifted - pred||²)
```

The shift is computed as `true_chi_shifted = (1 - 2 * chi_pi_periodic) * true_chi`, where `chi_pi_periodic` is a residue-type-dependent indicator for angles with π symmetry. The loss combines the masked chi error with a norm regularization term, both weighted by configurable `chi_weight` and `angle_norm_weight`.

Sources: [loss.py](peptron/model/loss.py#L294-L388)

## Distributional Losses

These losses supervise **predicted probability distributions** over binned geometric quantities, training the model to produce well-calibrated confidence estimates alongside structure predictions.

### Distogram Loss

The `distogram_loss` discretizes pairwise Cβ–Cβ distances into `no_bins=64` bins spanning `[2.3125, 21.6875]` Å and computes softmax cross-entropy between the predicted logits and the one-hot encoded true bin. The square mask `pseudo_beta_mask[..., None] * pseudo_beta_mask[..., None, :]` ensures only valid residue pairs contribute.

Sources: [loss.py](peptron/model/loss.py#L536-L582)

### TM-Loss

The `tm_loss` supervises the Predicted Aligned Error (PAE) head by computing squared frame-aligned distances between predicted and ground-truth backbone transforms, binning them, and computing cross-entropy against the true distribution. A resolution filter gates the loss to only contribute for structures within `[min_resolution, max_resolution]`. A `scale = 0.5` factor improves FP16 training stability.

Sources: [loss.py](peptron/model/loss.py#L678-L732)

### LDDT Loss

The `lddt_loss` uses the **true lDDT-CA score** (detached from gradients) as a soft target: the continuous score is discretized into `no_bins=50` bins, converted to a one-hot distribution, and compared against the model's predicted logits via softmax cross-entropy. This trains the confidence head to predict local structure quality without differentiating through the lDDT computation itself.

Sources: [loss.py](peptron/model/loss.py#L484-L533)

## Structural Violation Losses

Violation losses serve as **hard geometric constraints** — they do not teach the model where to place atoms, but rather penalize physically impossible configurations. This is critical for flow-matching generation, where the denoising process can produce intermediate structures with severe steric clashes.

### Between-Residue Bond Loss

Implements a **flat-bottom loss** (Jumper et al. Suppl. Sec. 1.9.11, eq 44–45) that penalizes deviations from ideal peptide bond geometry only when they exceed a tolerance threshold:

| Component | Ideal Value | Penalizes |
|-----------|-------------|-----------|
| C–N bond length | 1.33 Å (1.32 Å for Proline) | Length deviation beyond `tolerance_factor_soft × σ` |
| ∠CA–C–N | 116.2° | Cosine angle deviation |
| ∠C–N–CA | 121.7° | Cosine angle deviation |

The `relu` activation creates the flat bottom — errors within tolerance produce zero loss. Separate `tolerance_factor_soft` (for loss) and `tolerance_factor_hard` (for violation mask) thresholds allow different sensitivity for gradient computation versus violation counting.

Sources: [loss.py](peptron/model/loss.py#L735-L891)

### Between-Residue Clash Loss

Penalizes **steric clashes** between non-bonded atoms in different residues. For each inter-residue atom pair, it computes the distance and compares against the sum of van der Waals radii. Clashes are detected when `distance < (r_i + r_j) - overlap_tolerance`. The implementation explicitly excludes backbone C–N bonds between consecutive residues and disulfide CYS–SG bridges from clash detection.

Sources: [loss.py](peptron/model/loss.py#L894-L1038)

### Violation Loss Aggregation

The `violation_loss` combines all violation terms into a single scalar:

```python
loss = bonds_c_n + angles_ca_c_n + angles_c_n_ca + l_clash / (num_atoms + ε)
```

Where `l_clash` sums both inter-residue and intra-residue clash losses, normalized by the number of atoms. This normalization ensures the clash term scales appropriately across proteins of different lengths.

Sources: [loss.py](peptron/model/loss.py#L1354-L1373)

## Confidence Prediction Metrics

These functions compute **structure quality estimates** from the model's output logits, providing per-residue and per-pair confidence scores at inference time.

### Predicted LDDT (pLDDT)

The `compute_plddt` function converts the distogram logits into a predicted lDDT score by computing a softmax probability distribution and taking the expectation over bin centers:

```
pLDDT = 100 × Σ_k P(bin_k) × center(bin_k)
```

The multiplication by 100 scales the score to the conventional [0, 100] range.

Sources: [loss.py](peptron/model/loss.py#L391-L402)

### Predicted Aligned Error (PAE)

The `compute_predicted_aligned_error` function computes the expected aligned distance error for each residue pair from the PAE head logits, returning both the per-pair error matrix and the maximum predicted error.

Sources: [loss.py](peptron/model/loss.py#L604-L641)

### Predicted TM-Score

The `compute_tm` function estimates the TM-score from the PAE logits by computing a softmax distribution, applying the TM-score kernel `1/(1 + d²/d₀²)` per bin, and selecting the alignment with the maximum weighted score. The `d₀` parameter scales with sequence length as `1.24 × (N - 15)^(1/3) - 1.8`.

Sources: [loss.py](peptron/model/loss.py#L644-L675)

## Validation Metrics Pipeline

Validation metrics are computed within the `FlowSteps._compute_validation_metrics` method, which operates on the **final atom positions** produced by the flow-matching inference trajectory. The method supports two modes controlled by the `superimposition_metrics` flag.

| Metric | Type | Reference | Range | Computation Cost |
|--------|------|-----------|-------|-----------------|
| **lDDT-CA** | Reference-free | None | [0, 1] | Low (O(N²)) |
| **DRMSD-CA** | Reference-free | Ground truth | [0, ∞) Å | Low (O(N²)) |
| **Alignment RMSD** | Reference-dependent | Ground truth | [0, ∞) Å | Medium (SVD) |
| **GDT-TS** | Reference-dependent | Superimposed | [0, 1] | Medium |
| **GDT-HA** | Reference-dependent | Superimposed | [0, 1] | Medium |

By default, `superimposition_metrics=False` during training to avoid the costly SVD superimposition, enabling only the lightweight lDDT-CA and DRMSD-CA computations. The superimposition-dependent metrics (RMSD, GDT-TS, GDT-HA) are reserved for full evaluation runs.

```mermaid
flowchart LR
    A["Final Atom Positions"] --> B{"superimposition<br/>_metrics?"}
    B -->|"False (train)"| C["lDDT-CA"]
    B -->|"False (train)"| D["DRMSD-CA"]
    B -->|"True (eval)"| C
    B -->|"True (eval)"| D
    B -->|"True (eval)"| E["SVD Superimpose"]
    E --> F["Alignment RMSD"]
    E --> G["GDT-TS"]
    E --> H["GDT-HA"]
```

Sources: [flow.py](peptron/model/flow.py#L135-L183)

### lDDT-CA

The **local Distance Difference Test** on Cα atoms measures the fraction of pairwise distances preserved within thresholds of 0.5, 1.0, 2.0, and 4.0 Å, averaged equally. It is reference-free in the sense that it does not require global superimposition — it compares local distance patterns directly, making it robust to domain movements and particularly suitable for **intrinsically disordered proteins** where global RMSD is misleading.

Sources: [loss.py](peptron/model/loss.py#L405-L481)

### DRMSD-CA

The **Distance RMSD** on Cα atoms computes the root-mean-square deviation of pairwise distance matrices rather than coordinate matrices. Like lDDT, it avoids superimposition but captures global topology agreement. It serves as a fast training-time proxy for RMSD.

Sources: [flow.py](peptron/model/flow.py#L160-L166)

### GDT-TS and GDT-HA

The **Global Distance Test** scores measure the fraction of Cα atoms within distance thresholds after optimal superimposition. GDT-TS uses thresholds {1, 2, 4, 8} Å, while GDT-HA uses tighter thresholds {0.5, 1, 2, 4} Å. These are the standard metrics for CASP structure prediction assessment but require the expensive SVD-based superimposition step.

Sources: [flow.py](peptron/model/flow.py#L168-L181)

## Training-Time Loss and Metric Integration

The `peptron_forward_step` function orchestrates the complete forward pass within the Megatron-NeMo training loop. It integrates three stochastic augmentation strategies before computing the structure prediction and validation metrics:

1. **Harmonic noise injection** (probability `noise_prob`): Applies the `_add_noise` method which interpolates between ground-truth pseudo-beta coordinates and harmonic prior samples via `noisy_beta = (1-t) * x1 + t * noisy`, then computes pairwise distances from the noised positions for the distogram input.

2. **Extra input dropout** (probability `1 - extra_input_prob`): Removes the `extra_all_atom_positions` feature to train robustness against missing template information.

3. **Self-conditioning** (probability `self_cond_prob`): Performs a preliminary no-grad forward pass, feeding the output back as `prev_outputs` to the second forward pass — enabling the model to refine its own predictions iteratively.

After the model forward pass, validation metrics are computed under `torch.no_grad()` and logged via the `FlowSteps.log` method, which accumulates values keyed by stage (`train_*` or `val_*`) and step (`iter_*`). Metrics are persisted to JSON via `save_log_to_json`.

> [!TIP]
> The checkpoint monitor tracks `val_loss` by default (configured in `train_model`'s `metric_to_monitor_for_checkpoints` parameter). When `superimposition_metrics=False` during training, the logged `lddt_ca` and `drmsd_ca` are computed from the single-step model output — not from the full multi-step flow-matching trajectory, which would yield more accurate but expensive estimates.

Sources: [flow.py](peptron/model/flow.py#L280-L336), [train.py](peptron/model/train.py#L65-L200)

## Violation Metrics for Diagnostics

Beyond the scalar violation loss, `compute_violation_metrics` produces a dictionary of per-sample diagnostic metrics that quantify the **severity and prevalence** of structural violations:

| Metric Key | Description |
|------------|-------------|
| `violations_extreme_ca_ca_distance` | Fraction of consecutive Cα–Cα pairs exceeding ideal + 1.5 Å |
| `violations_between_residue_bond` | Mean per-residue bond violation mask |
| `violations_between_residue_clash` | Mean per-residue inter-atomic clash mask |
| `violations_within_residue` | Mean per-residue intra-atomic violation mask |
| `violations_per_residue` | Combined per-residue violation mask (max of all) |

These metrics serve as **post-hoc quality filters** — structures with high violation rates indicate pathological predictions that may require filtering or re-inference. The `filter_unphysical_traj` utility in the `utils` module consumes these metrics for trajectory pruning.

Sources: [loss.py](peptron/model/loss.py#L1258-L1335), [loss.py](peptron/model/loss.py#L1295-L1335)

## Loss Function Summary

| Loss Function | Input Representation | Supervision Target | Key Parameters |
|---------------|---------------------|-------------------|----------------|
| `fape_loss` | SE(3) frames + translations | Backbone + sidechain geometry | `backbone.weight`, `sidechain.weight`, `clamp_distance=10.0` |
| `distogram_loss` | Pairwise distance logits | Binned Cβ–Cβ distances | `min_bin=2.3125`, `max_bin=21.6875`, `no_bins=64` |
| `tm_loss` | PAE logits | Binned frame-aligned errors | `max_bin=31`, `no_bins=64` |
| `lddt_loss` | Confidence logits | Binned true lDDT-CA | `no_bins=50`, `cutoff=15.0` |
| `supervised_chi_loss` | Angle sin/cos vectors | Ground-truth chi dihedrals | `chi_weight`, `angle_norm_weight` |
| `violation_loss` | Atom14 positions | Physical constraints | `violation_tolerance_factor`, `clash_overlap_tolerance` |

Sources: [loss.py](peptron/model/loss.py#L270-L291), [loss.py](peptron/model/loss.py#L536-L582), [loss.py](peptron/model/loss.py#L678-L732), [loss.py](peptron/model/loss.py#L484-L533), [loss.py](peptron/model/loss.py#L294-L388), [loss.py](peptron/model/loss.py#L1354-L1373)

> [!TIP]
> The violation losses use **flat-bottom (ReLU-based) penalties** that produce zero gradient when geometry is within tolerance. This means they act purely as constraints rather than attractors — the FAPE loss provides the attractive force toward the correct structure, while violation losses only activate to push the prediction out of physically impossible regions. This design is essential for flow matching, where intermediate denoising steps can freely explore distorted geometries without being pulled toward ground truth by the violation terms.

## Next Steps

The loss functions described here are configured through the `ConfigDict` objects defined in [Configuration Reference](16-configuration-reference) and executed within the distributed training infrastructure detailed in [Megatron Distributed Training](14-megatron-distributed-training). The validation metrics computed during training inform the ensemble filtering strategies discussed in [Inference and Ensemble Generation](15-inference-and-ensemble-generation).