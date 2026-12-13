

This page explains how `pygamd_v_me_50_meal` exploits GPU parallelism across its two computational hot paths: **simulation-time force computation** and **post-simulation trajectory analysis**. Unlike the original PYGAMD lineage, which pinned acceleration to a monolithic CUDA runtime, this fork adopts a **hybrid acceleration strategy**: a compiled CUDA engine (`poetry`/`cu_gala`) drives molecular dynamics integration, while **PyTorch tensors** drive data-parallel numerical analysis with graceful CPU fallback. By the end of this page, you will understand the device-selection pattern, the GPU kernels, the host↔device data-movement discipline, and how CPU multiprocessing composes with GPU compute.

## Two-Tier GPU Acceleration Architecture

The repository applies GPU acceleration at two distinct stages of the simulation lifecycle, each with its own device-management contract:

```mermaid
graph TB
    subgraph Tier1["Tier 1: Simulation Engine (CUDA C++)"]
        SP[SingleProteinSimulation] -->|gala.PerformConfig_optons.gpu| CFG[PerformConfig]
        CFG --> AI[gala.AllInfo]
        AI --> APP[gala.Application]
        APP --> NL[NeighborList + AHDHForce + LangevinNVT]
        APP --> OUT[XMLDump trajectory frames]
    end
    OUT -->|particles_*.xml frames| CHAIN[chain_xyz/ unwrapped coords]
    subgraph Tier2["Tier 2: Analysis (PyTorch)"]
        CMC[ContactMapCalculator] -->|"torch.tensor device=cuda"| DEV{torch.device}
        DEV -->|euclidean_distances| GEMM[torch.mm GEMM kernel]
        DEV -->|d lt sigma broadcast| MASK[Boolean contact mask]
        MASK -->|accumulate in-place| OUT2[cm_matrix on GPU]
        OUT2 -->|.cpu().numpy| HOST[Plain-text logs]
    end
    DEV -->|cuda unavailable| CPUFB[Fallback: torch.device cpu]
```

**Tier 1** is exercised during simulation: `SingleProteinSimulation` imports the compiled engine as `gala` and hands it a GPU index through `gala.PerformConfig(_options.gpu)` — the engine then owns all device memory for force fields, integrators, and neighbor lists. **Tier 2** is exercised during analysis: calculators such as `ContactMapCalculator` resolve a `torch.device` at construction time and execute pairwise-distance workloads on it, writing results back to host text files. The two tiers never share device state — trajectories cross the boundary as serialized XML/text, which keeps the PyTorch layer portable to CPU-only machines.

Sources: [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L3-L8), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L32-L34), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L51-L62), [pyproject.toml](pyproject.toml#L14-L18)

## Where PyTorch Lives in the Dependency Graph

PyTorch is declared as a **first-class, unconditional dependency** of the package — not an optional accelerator — meaning every installation carries the GPU-capable numerical stack:

```python
dependencies = ["numpy", "pandas", "matplotlib",
                "torch", "tqdm", "scipy",
                "scikit-learn", "MDAnalysis",
                "pygamd", "biopython",
                "semantic_kernel"]
```

Note the asymmetry in this list: `pygamd` (the simulation engine dependency) is documented as **Linux-only** — importing it outside Linux raises `"Please run this script on Linux system with PYGAMD installed."` — while `torch` carries no such restriction. This is deliberate: the analysis tier degrades to CPU transparently, but the simulation tier demands a Linux + CUDA host. The simulation-side GPU index also flows as a constructor argument (`_gpu_id: int=0`) into `SingleProteinSimulation`, letting callers pin multi-GPU runs by index.

Sources: [pyproject.toml](pyproject.toml#L14-L18), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L3-L7), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L15)

## The Device Resolution Pattern

Every GPU-accelerated calculator follows one shared contract for obtaining its compute device — availability probe, interactive pinning, and fallback — implemented identically in `ContactMapCalculator.__init__`:

```python
if torch.cuda.is_available():
    print("Using GPU to calculate Contact Map. Please specify the GPU number or press Enter to use the default 0-th GPU. If you want to use CPU, please input CPU:")
    gpu_choice = input("...")
    if gpu_choice.strip().upper() == "CPU":
        self.device = torch.device("cpu")
    elif gpu_choice.strip():
        self.device = torch.device(f"cuda:{gpu_choice}")
    else:
        self.device = torch.device("cuda:0")
else:
    self.device = torch.device("cpu")
print(f"Using device：{self.device}")
```

Three design decisions are worth internalizing here. First, the decision point is **constructor-time and session-persistent**: the device is fixed once and stored as `self.device`, so every downstream kernel inherits it without repeated checks. Second, the fallback is **fully functional, not degraded** — all kernels are pure PyTorch ops, so `torch.device("cpu")` produces identical numerical results, merely slower. Third, multi-GPU systems get explicit arbitration through the interactive prompt, mapping user input directly to `cuda:{N}` device strings.

| Input condition | Resolved device | Use case |
|---|---|---|
| CUDA present, user presses Enter | `torch.device("cuda:0")` | Single-GPU workstation default |
| CUDA present, user types `1` | `torch.device("cuda:1")` | Multi-GPU arbitration |
| CUDA present, user types `CPU` | `torch.device("cpu")` | Force CPU for debugging/comparison |
| CUDA absent | `torch.device("cpu")` | Laptop / CI environments |

Sources: [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L51-L62)

## Core GPU Kernel: Matrix-Product Euclidean Distances

The workhorse of GPU-accelerated analysis is `Functions.euclidean_distances`, which replaces element-wise loops with a single **general matrix multiplication (GEMM)**. It exploits the algebraic identity ‖aᵢ − bⱼ‖² = ‖aᵢ‖² + ‖bⱼ‖² − 2·aᵢ·bⱼ, turning an O(n·m·d) triple loop into one `torch.mm` call that dispatches to highly optimized BLAS kernels (cuBLAS on CUDA devices):

```python
def euclidean_distances(a, b):
    vec_prod = torch.mm(a, b.transpose(0, 1))
    a_sq = a ** 2
    sum_a_sq = torch.sum(a_sq, dim=1)
    sum_a_sq_extend = sum_a_sq.view(-1, 1).expand(-1, vec_prod.shape[1])
    b_sq = b ** 2
    sum_b_sq = torch.sum(b_sq, dim=1)
    sum_b_sq_extend = sum_b_sq.view(1, -1).expand(vec_prod.shape[0], -1)
    ed_sq = sum_b_sq_extend + sum_a_sq_extend - 2 * vec_prod
    ed_sq[ed_sq < 0] = 0.0          # clamp FP cancellation artifacts
    ed = torch.sqrt(ed_sq)
    return ed
```

The in-place clamp `ed_sq[ed_sq < 0] = 0.0` is a numerical necessity: floating-point cancellation can push the expanded form slightly negative when points coincide, and `torch.sqrt` would emit `NaN`. Every operation in this function is a shape-preserving tensor op with no Python-level per-element work, so the same code executes on GPU or CPU unchanged — the defining property that makes the CPU fallback lossless.

Sources: [Functions.py](pygamd_v_me_50_meal/Functions.py#L36-L62), [Functions.py](pygamd_v_me_50_meal/Functions.py#L5)

## GPU Contact-Map Pipeline: Data Movement Discipline

The contact map computation in `ContactMapCalculator` demonstrates the full host↔device choreography. Understanding *where* data crosses the PCIe boundary is essential for predicting performance:

```mermaid
flowchart LR
    A[Eval-parsed chain_xyz frame] -->|"torch.tensor(x, device=cuda:N) upload"| B[x_a x_b on GPU]
    C["sigma matrix uploaded once (device=persistent)"] --> D["avg_sigma_mat on GPU"]
    B --> E["Functions.euclidean_distances"]
    E --> F["c = d < avg_sigma_mat broadcast mask"]
    F --> G["cm_matrix += c in-place GPU accumulation"]
    G --> H["contact_matrix scalar via .any().item() sync"]
    G -->|".cpu().numpy() single download"| I[NumPy matrix]
    I --> J[Plain-text .log persistence]
```

The pipeline follows a **upload-per-pair, allocate-on-device, download-once** discipline. Result buffers `cm_matrix` and `contact_matrix` are allocated directly in GPU memory with `torch.zeros(..., device=self.device)`, so the O(n·m) boolean mask from `c = d < self.avg_sigma_mat` is accumulated in-place (`cm_matrix += c`) without ever materializing on host. Coordinates cross the boundary per chain pair via `torch.tensor(x_mat[...], device=self.device)`; the pairwise distance then flows to the threshold mask entirely on-device. Only two operations force synchronization: the scalar decision `c.any().item()` (to write the contact flag into `contact_matrix`) and the terminal `cm_matrix.cpu().numpy()` transfer that precedes text-file persistence.

| Operation | API | Data direction | Blocking? |
|---|---|---|---|
| Allocate result buffers | `torch.zeros(shape, device=...)` | — (device-resident) | No |
| Upload chain coordinates | `torch.tensor(x, device=...)` | Host → Device | Yes |
| Persistent parameter upload | `torch.tensor(sigma_mat, device=...)` | Host → Device (once) | Yes |
| Pairwise distances | `Functions.euclidean_distances(a, b)` | — (device-resident) | No |
| Contact mask | `d < avg_sigma_mat` | — (device-resident, broadcast) | No |
| Scalar extraction | `c.any().item()` | Device → Host (1 element) | Yes |
| Final result | `cm_matrix.cpu().numpy()` | Device → Host (full matrix) | Yes |

Two properties of this design matter for advanced users. The **self-pair symmetry optimization** — when `cm_class_0 == cm_class_1`, only pairs `j > i` are computed and the transpose `c.transpose(0, 1)` is added to mirror the mask, halving the distance workload. And the **single parameter upload** — the contact cutoff `avg_sigma_mat` (built as `r_cut + Functions.cal_sigma_mat(...)`) is uploaded once per molecule-pair class in `calculate_contact_map_parallel`, not per frame, keeping the thermal noise of PCIe traffic limited to coordinate payloads.

Sources: [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L101-L161), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L200-L201), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L121-L156)

## Hybrid CPU/GPU Parallelization Strategy

Frame-level parallelism is layered **on top of** device-level parallelism, producing a two-dimensional concurrency scheme: `multiprocessing.Pool` fans out trajectory frames, and each worker's inner computation is itself vectorized on the GPU:

```python
with Pool(processes=4) as pool:
    list(tqdm(pool.imap(self.calculate_contact_map, files),
              total=len(files),
              desc="Calculating contact map", colour='cyan', ...))
```

Each of the four worker processes independently calls `calculate_contact_map`, which uploads its own tensors to the shared GPU and runs its own GEMM streams. The averaging phase (`average_contact_map`) reuses the identical `Pool(processes=4)` + `pool.imap` pattern to reduce per-frame contact maps into time-averaged matrices. This design assumes frames-per-run is large enough to saturate the pool while each frame's chain-pair matrices are large enough to amortize upload latency on the GPU.

```mermaid
graph LR
    subgraph Host["CPU: multiprocessing.Pool 4"]
        W1["Worker 1 frame_1.xml"] --> GPU
        W2["Worker 2 frame_2.xml"] --> GPU
        W3["Worker 3 frame_3.xml"] --> GPU
        W4["Worker 4 frame_4.xml"] --> GPU
    end
    GPU["GPU: cuBLAS GEMM stream per worker"]
    GPU --> OUT["frame-local contact maps"]
    OUT --> RED["Pool reduction → average_contact_map"]
```

Sources: [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L179-L219), [contact_map_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/contact_map_calculator.py#L246-L273)

## Compute-Backend Selection Across the Analysis Stack

PyTorch adoption is **surgical, not wholesale**. Calculators whose workloads are dominated by cheap per-chain reductions or graph algorithms retain NumPy/SciPy, while only the quadratic-pairwise-distance workload justifies GPU residency. This table maps every major calculator to its backend and explains the choice:

| Calculator | Numerical backend | GPU-aware? | Parallelism | Workload shape |
|---|---|---|---|---|
| `ContactMapCalculator` | PyTorch (`torch.mm`, broadcast mask) | ✅ Runtime `torch.device` | `Pool(4)` over frames | O(chains² × residues²) pairwise distances |
| `Functions.euclidean_distances` | PyTorch (GEMM identity) | ✅ Device-agnostic | Vectorized | n×m distance matrix |
| `MSDCalculator` | NumPy (`np.mean`, `np.var`) | ❌ CPU only | Sequential `tqdm(map(...))` | Per-chain centroid time series |
| `RgCalculator` | NumPy + `math.sqrt` | ❌ CPU only | Sequential per file | Mass-weighted radius sum |
| `NetworkClusterCalculator` | NetworkX + scikit-learn (`SpectralClustering`) | ❌ CPU only | Sequential | Graph construction + spectral clustering |
| `MassDensityDistributionCalculator` | NumPy + SciPy (imports torch/multiprocessing for adjacent paths) | Partial (imports present) | `Pool` available | Radial shell histogramming |

The pattern is a cost-model decision: contact maps between condensate-resident chains scale quadratically in both chain count and residue count, making them GEMM-shaped and GPU-worthy; MSD, Rg, and density histograms are linear reductions where Python-loop overhead on small chains dominates, making GPU transfer overhead a net loss. Note that `MassDensityDistributionCalculator` imports `torch` and `multiprocessing.Pool` at module scope, and its radial-bin kernel shown in the sphere method executes in NumPy — the imports reserve GPU capacity for its heavier paths, but the shell-histogramming core remains CPU-bound.

> [!TIP]
> The decisive heuristic in this codebase: **a workload goes to GPU when its inner loop is a dense matrix product against a pre-uploaded threshold matrix** (contact maps), and stays on CPU when its inner loop is a scalar reduction over short sequences (Rg, MSD, density bins). When extending the analysis stack, apply the same GEMM-shape test before reaching for `torch.device`.

Sources: [msd_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/msd_calculator.py#L5-L10), [msd_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/msd_calculator.py#L115-L130), [rg_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L3-L8), [rg_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L51-L75), [network_cluster_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/network_cluster_calculator.py#L1-L15), [network_cluster_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/network_cluster_calculator.py#L25-L42), [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L6-L18), [mass_density_distribution_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/mass_density_distribution_calculator.py#L246-L269)

## Simulation-Side GPU Selection: The Engine Contract

On the simulation tier, GPU selection follows a completely different contract — **constructor injection rather than runtime probing**. `SingleProteinSimulation` accepts `_gpu_id: int=0`, but the value actually delivered to the engine comes from the module-level `_options.gpu`:

```python
self.build_method = gala.XMLReader(filename)
self.perform_config = gala.PerformConfig(_options.gpu)
```

The compiled `cu_gala` engine subsequently takes exclusive ownership of device memory: `AllInfo` binds topology to the device, `NeighborList(all_info, r_cut, r_cut/10)` builds spatial bins for the pair force, and `AHDHForce` + `LangevinNVT` (or `LangevinNVTRigid` for rigid-body systems) execute the force/integration loops entirely in CUDA. No PyTorch tensor ever enters this tier — the engine is a closed CUDA runtime that emits trajectories as XML, which is precisely the handoff artifact the PyTorch analysis tier consumes. The practical consequence: a full pipeline (simulate → analyze) uses **two independent device decisions** — the engine's `_options.gpu` at simulation launch, and the interactive `torch.device` prompt when analysis begins.

> [!TIP]
> Because the two tiers negotiate devices independently, a multi-GPU box can run the engine on `cuda:0` while analysis workers target `cuda:1` — but the reverse coupling is also a hazard: forgetting `_options.gpu` reverts the engine to its default device regardless of what you chose interactively during a prior analysis session.

Sources: [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L15), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L32-L34), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L36-L51), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L62-L76)

## Performance Characteristics and Extension Guidance

Synthesizing the architecture, the acceleration envelope of this fork can be characterized as: **GPU-resident pairwise algebra with CPU-resident control flow**. The `torch.mm`-based distance kernel turns the dominant contact-map cost into a cuBLAS-dispatched GEMM whose FLOPs scale as O(chains² × n² × d); result accumulation adds negligible device-side cost; and the only serial bottlenecks are the per-frame `eval()` text parsing and the `.item()` sync points — meaning further speedups would come from batching coordinate uploads across chain pairs, not from optimizing the kernel itself. When porting this pattern to new analyses, preserve the three invariants the codebase already respects: allocate outputs on `self.device` rather than host, upload inputs once per batch rather than per element, and download only terminal results through a single `.cpu().numpy()` crossing.

| Aspect | Simulation tier (`cu_gala`) | Analysis tier (PyTorch) |
|---|---|---|
| Device negotiation | `_options.gpu` → `PerformConfig` | `torch.cuda.is_available()` + prompt |
| Fallback behavior | Hard `ImportError` off Linux | Seamless `torch.device("cpu")` |
| Memory ownership | Engine-managed CUDA buffers | Explicit per-tensor `device=` |
| Kernel dispatch | Compiled CUDA C++ force loops | cuBLAS GEMM + eager tensor ops |
| Output interface | XML trajectory dumps | Text `.log` matrices |

To continue exploring how these accelerated primitives feed downstream science, follow the pipeline: the trajectory frames analyzed here are produced by the workflow in [PYGAMD Simulation Runner](9-pygamd-simulation-runner), their PBC-unwrap preprocessing is detailed in [Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handling), and the scientific interpretation of the GPU-computed contact maps is covered in [Condensate Analyses: Contact Map, Density, Clustering](13-condensate-analyses-contact-map-density-clustering).
