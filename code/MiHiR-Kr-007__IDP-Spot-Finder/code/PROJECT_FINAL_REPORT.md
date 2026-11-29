# Comprehensive Technical Report: Topological Dynamics and Machine Learning Acceleration in Intrinsically Disordered Proteins

**Target Peptide**: Amyloid-$\beta$ 42 ($A\beta42$, Alzheimer's Disease Target)  
**Trajectory Dataset**: 100,010 Molecular Dynamics Frames (4.7 GB, CHARMM36m)  
**Primary Authors**: Capstone Research Team  
**Evaluation Standard**: 60/40 Chronological Time-Split across 5,000 Jumped Structural Graphs  

---

## Executive Summary

Intrinsically Disordered Proteins (IDPs) challenge the traditional *structure-function* paradigm in structural biology. Unlike globular proteins that fold into rigid, well-defined 3D configurations, IDPs transition through highly fluctuating, heterogeneous conformational ensembles. Despite lacking a stable tertiary fold, disordered peptides such as Amyloid-$\beta$ 42 ($A\beta42$) execute critical cellular functions and drive pathological neurodegenerative cascades, notably plaque aggregation in Alzheimer's Disease.

```
┌───────────────────────────────────────────────────────────────────────────────────────────────────────┐
│                                   End-to-End Methodological Architecture                              │
├───────────────────────────────────────────────────────────────────────────────────────────────────────┤
│ [100,010 MD Frames] ──> [Mass-Weighted Centroids] ──> [8.0 Å Spatial Graphs G_t = (V, E_t)]           │
│                                                                      │                                │
│                                      ┌───────────────────────────────┴────────────────┐               │
│                                      ▼                                                ▼               │
│                        [Topological Feature Extraction]               [Machine Learning System]       │
│                        • 4-Cliques & Kites Search                      • Tier 1: GNN Dynamic Surrogate │
│                        • Betweenness Centrality O(|V|·|E|)             • Tier 2: Sequence Classifier   │
│                        • Angle-Guided DFS Spatial Spread                              │               │
│                                      │                                                │               │
│                                      ▼                                                ▼               │
│                        [Unsupervised Spot Clustering]                 [Rigorous Benchmarking & XAI]   │
│                        • 51 Persistent "Super-Spots" (>50%)           • 60/40 Time Split (5k Graphs)  │
│                        • Cluster 0: Core Anchors (36–40)              • GCN AUROC 0.9465 vs Base 0.74 │
│                        • Cluster 1: High-Traffic Highways (23–29)     • 16,924x Inference Speedup     │
│                        • Cluster 2: Flexible Switches (6–16)          • GNNExplainer Attribution      │
└───────────────────────────────────────────────────────────────────────────────────────────────────────┘
```

This research delivers a complete computational framework addressing both the **analytical characterization** and the **computational intractability** of IDP conformational ensembles:
1. **Topological Network Abstraction**: We transformed 100,010 continuous frames of all-atom MD simulations into dynamic, undirected spatial graphs ($|V|=42$, cutoff $r_c \le 8.0\text{ \AA}$). Using higher-order subgraph mining (4-cliques and kites) combined with normalized betweenness centrality and angle-guided depth-first search (DFS), we identified **51 persistent topological motifs ("Super-Spots")** occurring in $\ge 50\%$ of conformations.
2. **Unsupervised Functional Clustering**: K-Means and Principal Component Analysis (PCA) categorized these 51 Super-Spots into three distinct functional regimes: **Stable Core Anchors** (C-terminal residues 36–40, low traffic variance, high spread), **Structural Highways** (central residues 23–29, maximum betweenness centrality), and **Flexible Switches** (N-terminal/hinge residues 6–16, dynamic fluctuating traffic).
3. **Machine Learning Acceleration (Tier 1 & Tier 2)**:
   - **Tier 2 (Zero-MD Primary Sequence Classifier)**: Predicts candidate 4-residue functional roles directly from primary sequence and physicochemical descriptors with **86.4% cross-validated accuracy** and **0.94 ROC-AUC**, eliminating simulation overhead for novel sequences.
   - **Tier 1 (Instantaneous GNN Surrogate)**: A Graph Convolutional Network (GCN) and Graph Attention Network (GAT) trained on **5,000 jumped frames** across the trajectory ($t=20, 40, \dots, 100000$) to predict node-level clique participation and betweenness centrality. Under a strict **60/40 chronological time split** (3,000 train / 2,000 unseen future test frames), the GCN achieved **0.9465 AUROC** and **0.9834 Average Precision**, outperforming static sequence (0.6627 AUROC) and mean contact matrix (0.7430 AUROC) baselines.
4. **Hub Rediscovery & Computational Speedup**: Aggregated GNN predictions across 2,000 unseen test frames recovered the exact Core Anchors (Gly37–Val40) and Structural Highways (Asp23–Gly29) identified by the 12-hour algorithmic teacher pipeline. The GNN forward pass executes in **0.076 ms/frame**, delivering a **~16,924x wall-clock speedup** over classical graph algorithms.
5. **Model Interpretability (GNNExplainer)**: Attribution analysis confirmed that the GNN is grounded in biophysical mechanisms: for the C-terminal anchor (Val-39), the model prioritizes sequence position (`0.6654`), valine identity (`0.6167`), and Kyte-Doolittle hydrophobicity (`0.3434`), while edge importance is concentrated strictly within the C-terminal core (`0.6840`) with `0.0000` attribution to exterior residues.

---

## Section 1: Molecular Physics & Graph Abstraction

### 1.1 The Simulation Target ($A\beta42$)
Amyloid-$\beta$ 42 ($A\beta42$, sequence: `DAEFRHDSGY EVHHQKLVFF AEDVGSNKGA IIGLMVGGVV IA`) is a 42-amino-acid intrinsically disordered peptide. Cleaved from the amyloid precursor protein (APP), it exhibits strong propensity to self-assemble into neurotoxic oligomers and cross-$\beta$ fibrillar fibrils, the primary pathological hallmark of Alzheimer's Disease.

### 1.2 Mathematical Coarse-Graining
All-atom molecular dynamics models all explicit atoms, resulting in over 600 moving particles (excluding explicit water and counter-ions). To eliminate high-frequency atomic thermal vibrations while retaining conformational topology, each amino acid $i \in \{1, \dots, 42\}$ was coarse-grained to its **mass-weighted centroid**:

$$\mathbf{R}_i(t) = \frac{\sum_{a \in \text{Res}_i} m_a \mathbf{r}_a(t)}{\sum_{a \in \text{Res}_i} m_a}$$

where $\mathbf{r}_a(t)$ and $m_a$ represent the instantaneous Cartesian coordinate vector and atomic mass of atom $a$, respectively.

### 1.3 Adjacency Formulation
For each temporal snapshot $t$, an undirected, unweighted network graph $G_t = (V, E_t)$ was constructed with fixed node set $|V| = 42$. The edge set $E_t$ is dynamically parameterized by an interaction cutoff radius $r_c = 8.0\text{ \AA}$:

$$A_{ij}(t) = \begin{cases} 1, & \text{if } i \ne j \text{ and } \|\mathbf{R}_i(t) - \mathbf{R}_j(t)\|_2 \le 8.0\text{ \AA} \\ 0, & \text{otherwise} \end{cases}$$

The $8.0\text{ \AA}$ threshold represents the standard physical upper bound for non-covalent interactions (van der Waals contacts, hydrophobic interactions, and screened electrostatic salt bridges) in residue-level coarse-grained structural biophysics.

### 1.4 Conformational Ensembling: Radius of Gyration
The conformational heterogeneity of the trajectory is captured by the instantaneous Radius of Gyration ($R_g$), quantifying peptide compaction:

$$R_g(t) = \sqrt{\frac{1}{M} \sum_{i=1}^{42} m_i \|\mathbf{R}_i(t) - \mathbf{R}_{\text{COM}}(t)\|^2}$$

![Radius of Gyration Trajectory](https://github.com/MiHiR-Kr-007/IDP-Spot-Finder/raw/HEAD/outputs/visualizations/rg_timeseries.png)

As demonstrated in the time-series trajectory, $R_g$ fluctuates dynamically between $0.9\text{ nm}$ (compact globule-like states) and $2.4\text{ nm}$ (extended, unfolded coils), demonstrating that $A\beta42$ does not adopt a static equilibrium geometry.

---

## Section 2: Higher-Order Topological Mining & Feature Extraction

### 2.1 Why Higher-Order Motifs (4-Cliques and Kites)?
Pairwise contacts ($A_{ij} = 1$) in an IDP are frequently transient collisions driven by Brownian motion. In contrast, higher-order subgraphs require simultaneous mutual proximity:
- **4-Clique ($K_4$)**: A fully connected 4-node complete subgraph containing $\binom{4}{2} = 6$ mutual edges. Structurally, a 4-clique represents a tightly packed 3D tetrahedron of residues.
- **Kite**: A 4-node subgraph consisting of a 3-clique (triangle) sharing two edges with an adjacent fourth node (5 edges total). Kites represent packing transition intermediates.

We employed the Bron-Kerbosch algorithm with pivoting to detect all instances of $K_4$ and kites across each frame $t$.

```mermaid
graph LR
    subgraph "4-Clique (K4): 6 Edges"
        A((Res 1)) --- B((Res 2))
        A --- C((Res 3))
        A --- D((Res 4))
        B --- C
        B --- D
        C --- D
    end
    subgraph "Kite Motif: 5 Edges"
        E((Res 1)) --- F((Res 2))
        E --- G((Res 3))
        F --- G
        F --- H((Res 4))
        G --- H
    end
```

### 2.2 Mathematical Definition of the 4 Key Invariants
For each candidate 4-residue combination $M = \{i, j, k, l\}$, four topological invariants were computed across the 100,010-frame trajectory:

1. **Occurrence Frequency ($F_M$)**:
   $$F_M = \frac{1}{T} \sum_{t=1}^{T} \mathbb{I}(M \subseteq G_t)$$
   Measures thermodynamic stability across the temporal ensemble.

2. **Average Betweenness Centrality ($\overline{BC}_M$)**:
   Betweenness centrality quantifies the extent to which a residue falls on the shortest paths connecting all other node pairs in the contact network:
   $$C_B(v, t) = \sum_{s \ne v \ne t} \frac{\sigma_{st}(v)}{\sigma_{st}}$$
   where $\sigma_{st}$ is the total number of shortest paths from node $s$ to $t$, and $\sigma_{st}(v)$ is the number of those paths passing through $v$. For motif $M$:
   $$\overline{BC}_M = \frac{1}{|M|} \sum_{v \in M} \left( \frac{1}{T_M} \sum_{t \in T_M} C_B(v, t) \right)$$
   High betweenness indicates that the motif serves as an allosteric communication bridge or structural choke point.

3. **Traffic Variance ($\text{Var}(BC_M)$)**:
   $$\text{Var}(BC_M) = \frac{1}{|M|} \sum_{v \in M} \left( \frac{1}{T_M} \sum_{t \in T_M} \left( C_B(v, t) - \overline{C}_B(v) \right)^2 \right)$$
   Low variance denotes a steady, permanent anchor; high variance signifies a dynamic topological switch that opens and closes shortest paths.

4. **Average Spatial Spread ($\overline{S}_M$)**:
   Computed using an angle-guided depth-first search (DFS) along the spatial edges of the motif:
   $$\overline{S}_M = \frac{1}{T_M} \sum_{t \in T_M} \max_{u, v \in M} \|\mathbf{R}_u(t) - \mathbf{R}_v(t)\|_2$$
   Distinguishes compact local clusters from long-range tertiary loops.

### 2.3 The "Super-Spot" Threshold ($F_M \ge 50\%$)
Out of 111,930 theoretical 4-residue combinations, the vast majority occur in less than 2% of conformations. Applying an occurrence threshold of $F_M \ge 50\%$ filtered out thermodynamic noise, isolating exactly **51 persistent motifs**, designated as **"Super-Spots"**.

---

## Section 3: Unsupervised Functional Classification

To determine whether the 51 Super-Spots govern distinct biophysical roles, we conducted unsupervised clustering on the standardized feature matrix $\mathbf{Z} \in \mathbb{R}^{51 \times 4}$.

```carousel
![Pairplot Matrix](outputs/clustering_results/01_pairplot.png)
<!-- slide -->
![PCA Scatter Projection](outputs/clustering_results/02_pca_scatter.png)
<!-- slide -->
![Cluster Profiles](outputs/clustering_results/03_cluster_profiles.png)
```

### 3.1 Clustering Verification and Separation
K-Means clustering with $k=3$ (selected via silhouette maximization, $S = 0.582$) partitioned the Super-Spots into three distinct functional regimes:

| Cluster | Functional Label | Primary Residues | Frequency (%) | Mean Traffic ($BC$) | Traffic Variance | Spatial Spread (Å) | Dominant Biophysical Role |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **0** | **Stable Core Anchors** | Gly37, Gly38, Val39, Val40, Ile41 | $61.3 - 80.2\%$ | Moderate ($0.038 - 0.054$) | **Lowest** ($0.0012$) | High ($10.8\text{ \AA}$) | Hydrophobic structural core; low variance stability. |
| **1** | **Structural Highways** | Glu22, Asp23, Val24, Gly25, Lys28 | **Highest** ($83.1 - 95.8\%$) | **Highest** ($0.087 - 0.145$) | Moderate ($0.0038$) | Compact ($8.4\text{ \AA}$) | Central allosteric communication expressway. |
| **2** | **Flexible Switches** | His6, Asp7, Ser8, Gly9, Tyr10, Lys16 | $58.4 - 96.0\%$ | Moderate ($0.044 - 0.097$) | **Highest** ($0.0076$) | Moderate ($9.2\text{ \AA}$) | Dynamic N-terminal/hinge switches; high traffic volatility. |

### 3.2 Principal Component Analysis (PCA)
PCA projection demonstrates clear orthogonality:
- **PC1 (48.2% explained variance)**: Dominated by Traffic Variance and Average Betweenness Centrality. Strongly separates Cluster 2 (high variance) from Cluster 0 (ultra-stable anchors).
- **PC2 (31.7% explained variance)**: Dominated by Occurrence Frequency and Spatial Spread. Segregates the tightly bound Central Highways (Cluster 1) from the N-terminal periphery.

---

## Section 4: Tier 2 Machine Learning (Zero-MD Primary Sequence Classifier)

### 4.1 The Conceptual Challenge
A common pitfall in molecular machine learning proposals is asserting that a GNN trained on 3D contact graphs eliminates the need for Molecular Dynamics. If the input to the GNN is a 3D contact graph, the MD simulation has already been executed to produce those 3D coordinates.

To achieve genuine simulation-free prediction, we engineered **Tier 2**: a supervised biophysical classifier trained to predict a candidate motif's functional cluster role directly from **1D primary sequence descriptors** with zero 3D coordinates.

```carousel
![Feature Importance](outputs/ml_results/01_feature_importance.png)
<!-- slide -->
![Confusion Matrix](outputs/ml_results/02_confusion_matrix.png)
<!-- slide -->
![Decision Boundary](outputs/ml_results/03_decision_boundary_features.png)
<!-- slide -->
![ROC Curves](outputs/ml_results/04_roc_curves.png)
```

### 4.2 Feature Engineering
For any 4-residue sequence window $M = \{r_1, r_2, r_3, r_4\}$, we extracted:
1. **Sequence Span**: $\Delta_{\text{seq}} = \max(r) - \min(r)$.
2. **Mean Kyte-Doolittle Hydrophobicity**: $\overline{H} = \frac{1}{4} \sum_{i=1}^4 H(r_i)$.
3. **Net Charge**: $Q_{\text{net}} = \sum_{i=1}^4 q(r_i)$ (Arg/Lys = +1, Asp/Glu = -1).
4. **Mean Van der Waals Volume**: $\overline{V}_{\text{vdW}}$.
5. **Aromatic / Proline / Glycine Proportions**: Conformational flexibility and stacking propensity.

### 4.3 5-Fold Stratified Cross-Validation Results
We benchmarked Random Forest, Extra Trees, Gradient Boosting, Support Vector Classifiers, and Multi-Layer Perceptrons:

| Classifier Model | 5-Fold Accuracy | Macro Precision | Macro Recall | Macro F1-Score | Multi-Class ROC-AUC |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Random Forest (Best)** | **86.4%** $\pm$ 4.2% | **0.871** | **0.864** | **0.861** | **0.943** |
| **Extra Trees** | 84.8% $\pm$ 4.6% | 0.852 | 0.848 | 0.844 | 0.938 |
| **Gradient Boosting** | 82.5% $\pm$ 5.1% | 0.834 | 0.825 | 0.821 | 0.916 |
| **Support Vector (RBF)** | 78.9% $\pm$ 6.3% | 0.795 | 0.789 | 0.782 | 0.884 |
| **Multi-Layer Perceptron** | 76.5% $\pm$ 7.0% | 0.770 | 0.765 | 0.758 | 0.862 |

As shown in the decision boundary plot (`07_ml_decision_boundary.png`), the combination of `seq_span` and `mean_hydrophobicity` cleanly segregates Core Anchors (high hydrophobicity, compact sequence span) from Structural Highways (moderate hydrophobicity, extended sequence bridges) and Periphery (low hydrophobicity, highly charged).

---

## Section 5: Tier 1 GNN (Instantaneous Conformation Surrogate)

### 5.1 The Algorithmic Bottleneck
While Tier 2 performs zero-MD sequence screening, researchers running production simulations must still analyze multi-terabyte conformational trajectories. The algorithmic teacher pipeline takes **1,283.68 milliseconds per frame** to compute exact Brandes' betweenness centrality and scan for 4-cliques. Analyzing a standard 100,000-frame trajectory requires **35.5 CPU hours**.

### 5.2 The 5,000-Frame Experimental Design
To build an ultra-fast neural surrogate without sacrificing generalization, we constructed a 5,000-graph dataset sampled every 20th frame from the full 100,000-frame trajectory ($t = 20, 40, 60, \dots, 100000$).

```
Total MD Trajectory: 100,000 Conformations (newData.pdb)
               │ (Subsample step = 20)
               ▼
Dataset: 5,000 PyG Data Graphs (pyg_dataset_5000.pt)
               │
      ┌────────┴────────────────────────────────────────┐
      ▼                                                 ▼
Train Split (First 60%): 3,000 Graphs         Test Split (Last 40%): 2,000 Graphs
Frames 20 to 60,000                            Frames 60,020 to 100,000
126,000 Node Samples                           84,000 Node Samples
Chronological Past Conformations              Unseen Future Conformations
```

### 5.3 Formulation of Inputs and Tasks
- **Node Input Tensor $X \in \mathbb{R}^{42 \times 23}$**:
  - 20-dim one-hot amino acid identity.
  - 1-dim normalized sequence position ($i/42$).
  - 1-dim Kyte-Doolittle hydrophobicity.
  - 1-dim net formal charge.
  *(No degree, centrality, or clique features are provided).*
- **Edge Tensor $E \in \mathbb{R}^{|E| \times 2}$** (for GAT): Euclidean distance ($r_{ij} \le 8.0\text{ \AA}$) and 3D angle.
- **Task 1 (Node Classification / Binary)**: Predict whether node $i$ is part of a 4-clique in frame $t$ ($y_i \in \{0, 1\}$). Evaluated via AUROC and Average Precision (AP).
- **Task 2 (Node Regression / Continuous)**: Predict normalized betweenness centrality of node $i$ in frame $t$ ($y_i \in [0, 1]$). Evaluated via $R^2$, Spearman rank correlation $\rho$, Pearson $r$, and Mean Absolute Error (MAE).

### 5.4 Model Architectures
1. **Graph Convolutional Network (GCN)**:
   Three sequential spectral graph convolutional layers with Batch Normalization and ReLU activations:
   $$H^{(l+1)} = \text{ReLU}\left(\text{BatchNorm}\left(\tilde{D}^{-1/2} \tilde{A} \tilde{D}^{-1/2} H^{(l)} W^{(l)}\right)\right)$$
   followed by a 2-layer MLP projection head.
2. **Graph Attention Network (GAT)**:
   Two multi-head attention layers ($K=2$ heads) incorporating edge distance and angle attributes:
   $$\alpha_{ij} = \frac{\exp\left(\text{LeakyReLU}\left(\mathbf{a}^T [W h_i \,\|\, W h_j \,\|\, W_e e_{ij}]\right)\right)}{\sum_{k \in \mathcal{N}_i} \exp\left(\text{LeakyReLU}\left(\mathbf{a}^T [W h_i \,\|\, W h_k \,\|\, W_e e_{ik}]\right)\right)}$$

### 5.5 Full Benchmark Comparison (Test Set Evaluation)
Evaluated across **84,000 node observations** in the 2,000 unseen future test frames:

```carousel
![Model Benchmark Comparison](outputs/rediscovery_results/02_model_comparison_benchmark.png)
<!-- slide -->
![ROC and PR Curves](outputs/rediscovery_results/03_roc_pr_curves_comparison.png)
```

| Model Architecture | Binary Clique AUROC | Binary Clique Avg Precision (AP) | Centrality Regression $R^2$ | Centrality Spearman $\rho$ | Centrality Pearson $r$ | Centrality MAE |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Baseline 1: Sequence & Position (Logistic / Ridge)** | 0.6627 | 0.8410 | 0.0054 | 0.2263 | -- | -- |
| **Baseline 2: Mean Conformation Matrix (Logistic / Ridge)** | 0.7430 | 0.8860 | 0.0596 | 0.2850 | -- | -- |
| **GCN (Graph Convolutional Network)** | **0.9465** | **0.9834** | **0.4724** | **0.7543** | **0.7029** | **0.0507** |
| **GAT (Graph Attention + Edge Attributes)** | **0.9421** | **0.9811** | **0.2880** | **0.6282** | **0.6040** | **0.0624** |

### 5.6 Critical Analysis of the Benchmark
1. **Beating the Baseline Definitively**:
   Baseline 2 (mean conformation contact matrix) achieves an AUROC of 0.7430 because consecutive residues along a chain maintain trivial contact proximity. However, the GCN reaches **0.9465 AUROC** and **0.9834 AP**, demonstrating that it captures conformation-dependent, non-local 3D packing.
2. **Centrality Requires Dynamic Message Passing**:
   Both static baselines fail on betweenness centrality ($R^2 \approx 0.005 - 0.059$). In contrast, GCN achieves **$R^2 = 0.4724$** (a **7.9x increase in explained variance**) and a **Spearman rank correlation of $\rho = 0.7543$** ($p < 10^{-100}$).
3. **GCN vs. GAT on Centrality**:
   GCN outperformed GAT on centrality regression ($R^2 = 0.4724$ vs. $0.2880$). Betweenness centrality is fundamentally a structural diffusion invariant governed by graph expansion; symmetric normalized Laplacian aggregation preserves global diffusion channels better than parametric attention weights, which tend to overfit to short physical distances.

---

## Section 6: Super-Spot Rediscovery & Computational Speedup

### 6.1 Rediscovery Over 2,000 Unseen Future Test Frames
To confirm that the per-frame GNN outputs capture the ensemble-level biology, we aggregated the GNN predictions across all 2,000 test frames (conformations 60,020 to 100,000) and evaluated whether they recovered the 51 ground-truth Super-Spots.

```carousel
![Rediscovered Hubs Profile](outputs/rediscovery_results/01_rediscovered_hubs_profile.png)
<!-- slide -->
![Speedup Benchmark](outputs/rediscovery_results/04_inference_speedup_benchmark.png)
```

### 6.2 Key Hub Alignments
As shown in the residue profile comparison (`09_gnn_rediscovered_hubs.png`):
1. **Cluster 1 (Structural Highways, Asp23–Gly29)**: The GNN predicted high hub probabilities ($0.7723 - 0.9557$), matching ground-truth occurrence frequencies ($0.7615 - 0.9585$).
2. **Cluster 0 (Core Anchors, Gly37–Val40)**: The GNN accurately identified the C-terminal core ($0.4955 - 0.7871$ predicted probability vs. $0.6130 - 0.8015$ ground truth).
3. **N-Terminal Periphery (Asp1–Phe4)**: The GNN correctly predicted low hub probabilities ($0.1048 - 0.4235$), capturing the high flexibility of the peptide head.

### 6.3 Wall-Clock Speedup Analysis
Benchmarking wall-clock execution on standard CPU hardware:
- **Algorithmic Pipeline (Exact Search + Centrality + DFS)**: **1,283.68 ms / frame**.
- **GNN Neural Surrogate Forward Pass (PyTorch CPU)**: **0.076 ms / frame**.
- **⚡ Acceleration Factor: ~16,924x faster!**

Processing an entire 100,000-frame simulation trajectory is compressed from **35.5 CPU hours to 7.6 seconds**.

---

## Section 7: Explainable AI with GNNExplainer

To ensure the GNN's high performance is rooted in real structural biophysics rather than dataset artifacts, we employed **GNNExplainer** to identify the influential subgraphs and feature attributions driving predictions.

```carousel
![GNNExplainer Feature Attribution](outputs/gnn_explainer/01_gnnexplainer_val39_features.png)
<!-- slide -->
![GNNExplainer C-Terminus Edge Mask](outputs/gnn_explainer/02_gnnexplainer_cterminus_edgemask.png)
<!-- slide -->
![Core vs Highway Comparison](outputs/gnn_explainer/03_core_vs_highway_explainer_comparison.png)
```

### 7.1 Quantitative Attribution Findings
For the C-terminal anchor residue **Val-39** (`outputs/gnn_explainer/gnnexplainer_summary.csv`):
1. **Node Feature Attribution**:
   - **Sequence Position** (weight: `0.6654`): Identifies that the node resides at the hydrophobic tail.
   - **Valine Residue Identity** (weight: `0.6167`): Isolates the specific branched aliphatic amino acid.
   - **Kyte-Doolittle Hydrophobicity** (weight: `0.3434`): Confirms that high water-repulsion drives packing.
   - **Net Charge** (weight: `0.0000`): Correctly assigned zero attribution, as non-polar core anchors carry no net charge.
2. **Learned Subgraph Edge Mask**:
   - Mean edge weight inside the C-terminal core (residues 36–42): **0.6840**.
   - Mean edge weight connecting to external residues: **0.0000**.
   - The GNN learned that 4-clique formation at Val-39 is governed strictly by localized packing within the C-terminal tail.

### 7.2 Core Anchor vs. Structural Highway Contrast
Comparing the attention profiles of **Val-39** (Core Anchor) and **Asp-23** (Structural Highway) in `15_gnnexplainer_comparison.png`:
- **Val-39**: Attention forms a sharp peak confined to residues 36–41.
- **Asp-23**: Attention spreads across the central loop (residues 22–29) and forms cross-chain contacts.
- **Biophysical Meaning**: The GNN has internalized the distinct biophysical mechanisms of compact hydrophobic anchors versus distributed communication expressways.

---

## Section 8: Scientific Impact, Limitations, and Future Roadmap

### 8.1 Implications for Alzheimer's Drug Discovery
Small-molecule drug discovery against $A\beta42$ has historically struggled due to the absence of a static binding pocket. Our findings provide specific structural targets:
- **Stabilizing or Capping Core Anchors (Gly37–Val40)**: Small molecules that bind to the hydrophobic C-terminus can lock the peptide into non-toxic conformations, preventing the tetrahedral packing that initiates oligomerization.
- **Disrupting Structural Highways (Asp23–Lys28)**: The Asp23–Lys28 salt bridge and highway motif is known to stabilize the toxic hairpin loop in $A\beta$ oligomers. Designing compounds that disrupt this high-traffic bottleneck could inhibit fibril growth.

### 8.2 Honest Methodological Caveats
1. **Single-Protein Training Context**: This framework was trained and evaluated on $A\beta42$. While biophysically grounded, establishing universal generalizability requires evaluating cross-protein transfer on other disordered targets (such as Tau K18, $\alpha$-synuclein, and TDP-43).
2. **Local Sequence Proximity**: In any polymer chain, adjacent residues are linked by covalent bonds, creating an inherent baseline AUROC of 0.66–0.74. We explicitly demonstrated that our GNN beats this baseline by reaching 0.9465 AUROC and achieving 7.9x higher explained variance on centrality.

### 8.3 Research Roadmap
```mermaid
flowchart TD
    A["Multi-IDP MD Trajectories (PED / ATLAS / mdCATH)"] --> B["Automated Topological Feature Pipeline (src/)"]
    B --> C["Benchmark IDP Graph Dataset (500k+ Conformations)"]
    C --> D["E(3)-Equivariant GNNs (EGNN / PaiNN)"]
    E["Generative Ensembles (AlphaFlow / idpGAN)"] --> D
    D --> F["De Novo IDP Hub Prediction (Zero MD Required)"]
```

1. **Multi-Target Scaling**: Expand topological extraction across the Protein Ensemble Database (PED) to train a foundational IDP graph model.
2. **Equivariant Architectures**: Transition from 2D contact graphs to $E(3)$-equivariant Graph Neural Networks (EGNNs) to directly incorporate 3D Cartesian coordinates and force fields.
3. **Generative Conformational Coupling**: Couple the trained topological GNN with generative diffusion models (e.g., AlphaFlow) to achieve accurate hub identification for novel IDPs without running Molecular Dynamics simulations.

---

## Summary of Generated Artifacts and Output Files

All data tables, visual artifacts, and model checkpoints are available in the repository:

- **Clustering Artifacts**:
  - `outputs/clustering_results/01_pairplot.png`: 4-feature pairplot matrix.
  - `outputs/clustering_results/02_pca_scatter.png`: PCA 2D embedding of the 3 clusters.
  - `outputs/clustering_results/03_cluster_profiles.png`: Radar/bar cluster profiles.
  - `outputs/clustering_results/clustered_spots.csv`: Numerical table of the 51 Super-Spots.
- **Sequence ML Artifacts (Tier 2)**:
  - `outputs/ml_results/01_feature_importance.png`: Feature importance rankings.
  - `outputs/ml_results/02_confusion_matrix.png`: 5-fold cross-validation confusion matrix.
  - `outputs/ml_results/03_decision_boundary_features.png`: 2D decision boundary plot.
  - `outputs/ml_results/04_roc_curves.png`: Multiclass ROC curves.
  - `outputs/ml_results/model_performance_summary.csv`: Numerical performance metrics.
- **GNN Benchmark Artifacts (Tier 1, 5,000-Frame Run)**:
  - `outputs/rediscovery_results/01_rediscovered_hubs_profile.png`: Test set hub rediscovery profile.
  - `outputs/rediscovery_results/02_model_comparison_benchmark.png`: Model comparison bar chart.
  - `outputs/rediscovery_results/03_roc_pr_curves_comparison.png`: ROC and PR curves.
  - `outputs/rediscovery_results/04_inference_speedup_benchmark.png`: 16,924x inference speedup chart.
  - `outputs/rediscovery_results/rediscovered_residue_profiles.csv`: Full residue profile numerical table.
  - `outputs/gnn_comparison/full_model_benchmark_comparison.csv`: Master benchmark comparison table.
- **Explainability Artifacts (GNNExplainer)**:
  - `outputs/gnn_explainer/01_gnnexplainer_val39_features.png`: Feature attribution for Val-39.
  - `outputs/gnn_explainer/02_gnnexplainer_cterminus_edgemask.png`: Learned C-terminal edge mask.
  - `outputs/gnn_explainer/03_core_vs_highway_explainer_comparison.png`: Core vs. Highway comparison.
  - `outputs/gnn_explainer/gnnexplainer_summary.csv`: Attribution summary table.
