

This page documents the three condensate-level analysis tools in `pygamd_v_me_50_meal/pygamd_analysis/`: the **contact map calculator** (residue-residue contact statistics across a biomolecular condensate), the **mass density distribution calculator** (radial/axial/slab density profiles with interfacial tanh fitting), and the **network cluster calculator** (graph-based spatial clustering of condensate components). All three operate on the frame files under `chain_xyz/` produced by the coordinate pipeline ([Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handling)) and consume system metadata (`mol_class_dict`, `mol_class_list`, `length_dict`) from the `Data` object ([System Naming and Topology Convention](10-system-naming-and-topology-convention)). Each tool follows the same architectural contract: interactive (or agent-parameterized) initialization → per-frame parallel computation → ensemble averaging → plotting and text export.

```mermaid
graph TB
    subgraph Inputs
        A[chain_xyz/ frames<br/>from coordinates processor]
        B[Data<br/>mol_class_dict / length_dict]
        C["{system_name}_sequence.txt<br/>(aa, mass) tuples"]
    end
    subgraph Analyzers
        D["ContactMapCalculator<br/>draw_log/cm/"]
        E["MassDensityDistributionCalculator<br/>draw_log/mass_density/"]
        F["NetworkClusterCalculator<br/>network_cluster/"]
    end
    subgraph Shared Kernels
        G["Functions.euclidean_distances<br/>GPU torch matmul"]
        H["Functions.cal_sigma_mat<br/>AMINO_ACID_SIGMA lookup"]
        I["multiprocessing.Pool(4)<br/>spawn start method"]
    end
    A --> D & E & F
    B --> D & E & F
    C --> D & E
    D --> G & H & I
    E --> G & I
    F --> I
```

Sources: [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L28-L98), [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L33-L160), [network_cluster_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/network_cluster_calculator.py#L10-L23)

## Contact Map: Adaptive Contact Criterion

The contact map is not computed against a fixed cutoff. `ContactMapCalculator.__init__` loads the per-residue sequence from `{system_name}_sequence.txt` (keeping only the one-letter amino acid codes, `i[0]` of each `(aa, mass)` tuple), then the parallel driver builds an **adaptive threshold matrix**: `avg_sigma_mat = r_cut + cal_sigma_mat(seq_A, seq_B)`, where `cal_sigma_mat` returns the element-wise mean of `AMINO_ACID_SIGMA` values for both sequences (σ ranges 0.45–0.678 per residue, from `constants.py`). A pair of beads i–j is in contact iff `d(i,j) < r_cut + (σᵢ + σⱼ)/2`, so larger residues contact at longer distances. The default `r_cut` is 4.0 (CLI help text labels it Å; note that all other distance arithmetic in this package, including σ values and density binning, is in nm).

```mermaid
flowchart TD
    S0["Prompt: GPU device, balance_cut, domain"] --> S1["Select molecule pairs<br/>'1-1,2-2,1-2' or all i≤j combos"]
    S1 --> S2["Per pair: avg_sigma_mat =<br/>r_cut + mean(σᵢ, σⱼ) matrix"]
    S2 --> S3["Pool(4).imap over sorted<br/>chain_xyz frames"]
    S3 --> S4["Per frame: torch pairwise<br/>distances, d < sigma_mat"]
    S4 --> S5["cm_matrix (residue×residue)<br/>contact_matrix (chain×chain)"]
    S5 --> S6["average_contact_map<br/>+ contact number sum"]
    S6 --> S7["draw_contact_map<br/>jet colormap, dpi=300"]
```

Sources: [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L86-L92), [Functions.py](pygamd_v_me_50_meal/Functions.py#L65-L77), [constants.py](pygamd_v_me_50_meal/constants.py#L38-L42), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L198-L201)

## Contact Map: Per-Frame Kernel and Symmetry Handling

`calculate_contact_map(name)` produces two tensors per frame. The **`cm_matrix`** has dimensions (length_A × length_B) taken from `mol_class_dict[mol][1]` (residues per molecule) and accumulates boolean contact maps over all chain pairs — it is the inter-chain contact intensity map. The **`contact_matrix`** has dimensions (count_A × count_B) from `mol_class_dict[mol][0]` (number of chains) and records binary 1/0 whether chains i and j touch at all — it is the chain-level adjacency snapshot. Domain analysis supports both a single contiguous domain (`159-522`) and non-contiguous domain concatenation (`159-522,463-600`): residues are Python-sliced `domain[0]-1:domain[1]` and concatenated before the distance computation, and the resulting matrix is re-embedded into a full-length zero-padded frame at draw time so axis labels remain in absolute residue numbering.

> [!TIP]
> For intra-class pairs (`cm_class_0 == cm_class_1`), the loop runs only over the upper triangle (`range_j = range(ii+1, ...)`) but adds **both** `c` and `c.transpose(0,1)` to `cm_matrix`, restoring full symmetry while halving the O(N²) pair evaluations — unless the class contains exactly one chain, in which case the full diagonal (intra-chain residue contacts) must be evaluated.

Sources: [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L101-L176), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L323-L336), [Functions.py](pygamd_v_me_50_meal/Functions.py#L37-L62)

## Contact Map: Ensemble Outputs

After the `Pool(processes=4)` frame pass, `average_contact_map` re-reads every per-frame matrix, sums the contact number (`np.sum(cm_matrix)`, persisted as per-frame `_cn.log`), and divides by the frame count to yield the time-averaged map. Five artifacts are written per molecule pair under `draw_log/cm/{molA}_{molB}_r_cut_{r:.2f}/…` and its parent:

| Artifact | Content | Consumer |
|---|---|---|
| `_avg_matrix.log` | Space-separated averaged residue×residue matrix | Re-drawing, downstream scripts |
| `_avg.log` | `i j value` triplet rows (1-based indices) | External plotting tools |
| `_avg_contact_matrix.log` / `_avg_contact.log` | Averaged chain×chain contact matrix in matrix / triplet form | Condensate membership analysis |
| `_cn_list.log` | Frame index → total contact number time series | Contact-number kinetics |
| `draw_cm_{A}_{B}_r_cut_{r}_avg.png` | Rendered heatmap, `jet`, y-axis inverted | Publication figure |

The renderer rounds `vmax` to the nearest "nice" mantissa (2/3/5/9/10 × 10^exponent) when `draw_limit=True`, places ticks every 50 residues with an appended final-axis tick, and switches the colorbar to scientific `ScalarFormatter` when `|exponent| ≥ 2`.

Sources: [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L223-L300), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L302-L446)

## Contact Map: Programmatic Invocation

Two non-interactive entry points exist. `ContactMapCalculatorAgent` is a constructor-parameterized clone of the interactive class: `gpu_choice`, `r_cut=4.0`, `cm_class_list=""` (empty/`all` expands to all i≤j pairs), `balance_cut`, `domain`, `draw_limit` replace the `input()` calls (see also [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel)). It is exposed as the `cal_contact_map` kernel function on `PygamdAnalysis`, which instantiates `Data(path)` internally and forces the `spawn` multiprocessing start method. On the plain CLI, `-cm` triggers the interactive calculator and `-r_cut` (default 4.0) sets the contact offset.

Sources: [contact_map_calculator_agent.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator_agent.py#L30-L104), [pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L30-L62), [__main__.py](pygamd_v_me_50_meal/__main__.py#L123-L128)

## Mass Density: Three Geometric Decompositions

`MassDensityDistributionCalculator` quantifies condensate compaction by binning bead masses into shells and converting to mg/mL. Initialization prompts for the coordinate source (`chain_xyz_remove_pbc_condensate/` if PBC unwrapping was requested, otherwise `chain_xyz/`), the target molecules, an optional domain plus a `new_name` label (which redirects output into a dedicated subdirectory), the balance-frame slice, and finally the geometry mode via a validated loop: **`sphere`** (default when input is empty), **`axis`**, or **`slab`**. The box size is extracted from the initial simulation XML via `XMLDataExtractor.get_box_size()`; `dr = 2.5` nm is hard-coded, `r_max` equals `box_z` for slab and `box_z/2` otherwise, and `num_bins = int(r_max / dr)`.

| Mode | Coordinate transform | Shell metric | Shell volume formula | Output suffix |
|---|---|---|---|---|
| `sphere` | Centroid of selected molecules (via `Functions.abstract_centroid`) | `r = ‖coord − center‖` | `(4/3)π(r_out³ − r_in³) × 1e-21 mL` | `*.xml` (verbatim frame name) |
| `axis` | PCA 1st component → Rodrigues rotation onto z-axis | `r = ‖(x, y)‖` after rotation | `height · π(r_out² − r_in²) × 1e-21 mL` | `*_axis.xml` |
| `slab` | z centered by subtracting mean z | `z + box_z/2` | `box_x · box_y · dr × 1e-21 mL` (constant) | `*_slab.xml` |

In every mode the per-shell mass accumulator adds `sequence[mol][idx][1]` — the residue molar mass in g/mol from the sequence file — and the density is `shell_count / shell_volume / N_A × 1000`, yielding mg/mL. The axis mode additionally guards against empty shells by clamping zero volumes to 1 to avoid division by zero, and the sphere mode has a per-amino-acid variant (`cal_amino_acid_mass_density_distribution_sphere`, activated by `-amino_acid`) that maintains 20 independent shell-count arrays keyed by residue letter, exporting a radii CSV header plus a density dict per frame.

Sources: [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L41-L160), [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L213-L282), [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L285-L449), [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L452-L521), [Functions.py](pygamd_v_me_50_meal/Functions.py#L168-L200)

## Mass Density: Free-Chain Isolation and Ensemble Averaging

Before density binning, an optional `abstract_free_chain` pass identifies chains that do not belong to the condensate: all chains are pooled, GPU-accelerated `euclidean_distances` finds chain pairs with minimum inter-chain distance < 0.8, a neighbor-list is merged transitively into connected components, and the **largest** component is labeled the condensate; the remainder is written per frame as a free-chain dict. Note that as of the current code the `free_chain_choice` is hard-coded to `'n'`, so this path is scaffolded but inactive unless re-enabled. `cal_mass_density_distribution_parallel` then dispatches the mode-specific kernel through `Pool(processes=4)`, and `average_mass_density_distribution` accumulates a `{radius: cumulative density}` dict across all frames (exact float keys match because every frame uses identical binning), divides by the frame count, sorts by radius, and writes `mass_density_of_{mol}[_axis|_slab].dat` in fixed-width `r`/`ρ` columns.

Sources: [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L163-L210), [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L524-L617), [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L620-L678)

## Mass Density: Hyperbolic Tangent Interface Fit

`draw_mass_density_distribution` converts the density profile into condensate thermodynamic observables by fitting the symmetric interface model

> ρ(r) = ρ_in + (ρ_out − ρ_in)/2 · (1 + tanh((r − R)/ξ))

to the positive-radius half of the profile via `scipy.optimize.curve_fit` (`maxfev=20000`). Initial guesses are data-driven: `ρ_in = max(ρ)`, `ρ_out = min(ρ) + 0.1`, and the interface position `R` is the **mass-weighted mean radius** `Σ(r·ρ·Δr)/Σ(ρ·Δr)`; ξ starts at 3.0 with bounds `[1e-3, 100]` on ξ via its `log` parameterization. The fitted curve is mirrored across r = 0 with `np.abs(r_fit_plot)` for a symmetric plot, and the fit report prints `ρ_in`, `ρ_out`, `R`, `ξ`, plus the partitioning free energy `ΔG = R_gas · 300 · ln(ρ_out/ρ_in) × 1e-3` in kJ/mol — the standard metric for assessing whether a component enriches inside (ΔG < 0) or is excluded from (ΔG > 0) the condensate. Fit failures are caught and reported as warnings without aborting plotting.

| Fit parameter | Physical meaning | Initial guess | Bounds |
|---|---|---|---|
| `ρ_in` (mg/mL) | Core density | `max(ρ)` | `[1e-3, 2·max(ρ)]` |
| `ρ_out` (mg/mL) | Dilute-phase density | `min(ρ) + 0.1` | `[0, max(ρ)]` |
| `R` (nm) | Interface radius | mass-weighted mean r | `[min(r)−10, max(r)+10]` |
| `ξ` (nm, fit as `log ξ`) | Interface width | 3.0 | `[1e-3, 100]` |

Sources: [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L680-L793)

## Network Clustering: Graph Construction

`NetworkClusterCalculator` treats the condensate as a bipartite spatial graph: `node_mol_type` molecules (e.g., a scaffold protein) become nodes, and `edge_mol_type` molecules (e.g., a client/RNA species) become bridge nodes. In `build_network`, each molecule's position is its **bead centroid** (`np.mean(node_coord, axis=0)`), and an edge is added when the centroid–centroid Euclidean distance is below `distance_threshold` (default 10.0, CLI `-nc_threshold`), with the distance stored as edge weight. This centroid abstraction contrasts with the contact map's all-residue pairwise test — clustering intentionally ignores internal chain geometry to reduce the problem to molecular-level connectivity.

Sources: [network_cluster_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/network_cluster_calculator.py#L25-L42), [__main__.py](pygamd_v_me_50_meal/__main__.py#L171-L180)

## Network Clustering: Partitioning Strategies

`cluster_network` converts the graph to a dense adjacency matrix (`nx.to_numpy_array`) and offers two partitions: **spectral clustering** with `affinity='precomputed'` and fixed `random_state=42` (default, and the only affinity-compatible choice since edges encode similarity by construction), or **agglomerative clustering** with Ward linkage on Euclidean node coordinates. When `n_clusters=None`, `_estimate_clusters` grid-searches k ∈ [2, min(10, node_count)], scoring each spectral solution with `silhouette_score(metric='precomputed')` and keeping the best k; per-k exceptions (e.g., degenerate affinity matrices) are silently skipped. `calculate_parallel` iterates every `.npy`/`.txt`/`.xml` frame in `chain_xyz/`, producing per-file graph + label sets, then persists three artifact groups: `clustering_summary.txt` (threshold, per-file cluster count and size distribution), `network_clusters.png` (up to 4 spring-layout panels, `seed=42`, `tab10` colormap, dpi 150), and an on-demand `get_cluster_statistics` aggregate (label → count/percentage across all frames).

```mermaid
flowchart LR
    F0["chain_xyz frames"] --> F1["build_network<br/>centroid distance < threshold"]
    F1 --> F2["nx.Graph<br/>nodes + weighted edges"]
    F2 --> F3{"n_clusters?"}
    F3 -- None --> F4["Silhouette scan<br/>k = 2 … min(10, N_nodes)"]
    F3 -- Given --> F5["Direct k"]
    F4 --> F6["SpectralClustering<br/>precomputed affinity"]
    F5 --> F6
    F6 --> F7["clustering_summary.txt<br/>network_clusters.png<br/>cluster statistics"]
```

Sources: [network_cluster_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/network_cluster_calculator.py#L44-L109), [network_cluster_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/network_cluster_calculator.py#L111-L177)

## Comparative Architecture of the Three Analyzers

| Dimension | ContactMapCalculator | MassDensityDistributionCalculator | NetworkClusterCalculator |
|---|---|---|---|
| Granularity | Residue–residue | Bead → radial shell | Molecule centroid |
| Contact/edge criterion | `d < r_cut + mean(σᵢ,σⱼ)` (adaptive, sequence-aware) | n/a (binning, not adjacency) | `d_centroid < distance_threshold` (fixed, default 10.0) |
| Acceleration | GPU torch (interactive GPU prompt) + `Pool(4)` | GPU torch (free-chain only) + `Pool(4)` | CPU only, sequential frames |
| Domain support | Single + concatenated domains | Single domain | None |
| Physics output | Time-averaged contact map, contact number | ρ(r) profile, ρ_in/ρ_out/R/ξ, ΔG | Cluster partition + statistics |
| Downstream coupling | `sequence.txt` from sequence extractor; frames from PBC removal | Same + `xml/` box size | Independent of sequence file |

> [!TIP]
> Unit discipline matters here: `dr = 2.5` and `r_max = box_z/2` operate in nm (box sizes come from XML in nm, shell volumes scale by `1e-21` cm³), and `AMINO_ACID_SIGMA` values (0.45–0.678) are nm-scale — so the contact threshold `r_cut + σ` is effectively nm-based even though the CLI help for `-r_cut` labels the default 4.0 as Å. When porting these calculators, preserve the unit convention of the coordinate frames, not the help strings.

Sources: [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L198-L215), [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L146-L160), [network_cluster_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/network_cluster_calculator.py#L10-L15)

## Operational Workflow and Prerequisites

All three tools assume the post-processing chain has already run: simulation frames must exist as per-frame coordinate files, and for condensate work you should enable PBC removal (`-remove_condensate_pbc`, or the `process_coordinates` agent function with `remove_condensate_pbc=True`) so the density centroid and network distances are not fragmented across periodic images. The recommended order is: extract and unwrap coordinates → contact maps (`-cm -r_cut 4.0`) for residue-level interaction specificity → density profiles (`-mass_density [-amino_acid]`, choose `sphere` for compact droplets, `slab` for film geometries) for compaction and ΔG → network clustering (`-nc -nc_node <scaffold> -nc_edge <client>`) for mesoscale organization. For sequence-level interpretation of the contact and ΔG results, continue to [Sequence Analysis: NCPR, Aromaticity, Hydrophobicity](14-sequence-analysis-ncpr-aromaticity-hydrophobicity); for the single-molecule metrics that complement these condensate-level views, see [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics); for GPU kernel internals shared by the contact map, see [GPU-Accelerated Parallel Computing with PyTorch](15-gpu-accelerated-parallel-computing-with-pytorch).
