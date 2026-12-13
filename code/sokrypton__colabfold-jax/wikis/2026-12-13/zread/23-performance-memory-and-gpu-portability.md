

This page explains the three levers that determine how fast a fold runs and where it can run at all: **which kernel the network's attention calls** (the portability matrix), **how GPU memory is budgeted** (preallocation vs unified memory vs transition sharding), and **how often the model compiles** (buckets and the persistent compilation cache). It closes with the CPU-side data pipeline, the measured throughput numbers, and the benchmark harness this repo uses to produce them. Note that the throughput tables below are DeepMind's measurements of AlphaFold 3 itself; the ported models (`--model=...`) have different trunk sizes, so treat them as a guide only.

Sources: [performance.md](docs/performance.md#L1-L13)

## One Matrix for Every Device: the Portability Core

The heart of portability is `alphafold3.model.components.platform`, a tested codification of ColabFold's AlphaFold3 notebook matrix — knowledge that "was expensive to acquire — each row is a real failure someone hit". Its headline rule: **every GPU gets a fused attention kernel; only the kernel differs**. `detect_device()` asks JAX first (it is the authority on the backend it will use), falls back to `nvidia-smi --query-gpu=compute_cap`, and finally checks `/dev/accel*` and Colab TPU environment variables — because nvidia-smi is simply absent on a TPU, and misreading a TPU as CPU selects the `nojit` row, where eager execution measured **14.3× the jit time** on a Colab TPU v5 lite.

Sources: [platform.py](src/alphafold3/model/components/platform.py#L1-L35), [platform.py](src/alphafold3/model/components/platform.py#L86-L125)

`attention_config(device, cap, differentiable=False)` turns that detection into a kernel choice plus the XLA flags that must accompany it. The `differentiable` flag exists because design runs backpropagate through the trunk, and forward-only kernels must be excluded — the pre-Ampere wheels answer a gradient with `The FFI call to VoltaMma cannot be differentiated` unless the 0.4.0 backward is installed.

```mermaid
flowchart TD
    A["detect_device()"] --> B{"backend?"}
    B -->|TPU| C["attention: xla<br/>jit stays ON"]
    B -->|CPU| D["attention: xla<br/>nojit: true"]
    B -->|GPU| E{"compute capability"}
    E -->|"&lt; 8.0"| F{"volta kernels<br/>+ backward installed?"}
    F -->|yes| G["attention: volta<br/>disable custom-kernel-fusion"]
    F -->|no| H["attention: xla<br/>disable custom-kernel-fusion"]
    E -->|"== 8.0 (A100)"| I["attention: triton<br/>disable Triton GEMM<br/>GLU: pallas"]
    E -->|"8.6 / 8.9 (Ada)"| J{"differentiable?"}
    J -->|no| K{"pallas installed?"}
    K -->|yes| L["attention: pallas<br/>disable Triton GEMM"]
    K -->|no| M["attention: cudnn<br/>disable Triton GEMM"]
    J -->|yes| N["attention: triton (tokamax)<br/>cuDNN fallback at trace time"]
    E -->|"&gt;= 9.0 (H100+)"| O["attention: triton<br/>disable Triton GEMM<br/>GLU: pallas"]
```

Sources: [platform.py](src/alphafold3/model/components/platform.py#L139-L289)

The resulting matrix, combining the module docstring with the `--flash_attention_implementation` flag semantics:

| Device | Compute capability | Attention | XLA flags / notes |
| :--- | :--- | :--- | :--- |
| CPU | — | `xla` | prefer `nojit` to skip the compile |
| TPU (Colab v5e/v6e) | — | `xla` | jit stays ON; no CUDA kernel has a TPU backend |
| V100 / T4 | < 8.0 | `volta` (if `colabfold-legacy-kernels` importable) else `xla` | `--xla_disable_hlo_passes=custom-kernel-fusion-rewriter` |
| A100 | == 8.0 | `triton` (tokamax) | `--xla_gpu_enable_triton_gemm=false`; GLU on `pallas` |
| L4 / RTX 30/40 (Ada) | 8.6 / 8.9 | `cudnn`; `pallas` if installed; `triton` when differentiable | `--xla_gpu_enable_triton_gemm=false` |
| H100 and newer | >= 9.0 | `triton` (tokamax) | `--xla_gpu_enable_triton_gemm=false`; GLU on `pallas` |

Sources: [platform.py](src/alphafold3/model/components/platform.py#L1-L35), [run_alphafold.py](run_alphafold.py#L418-L445)

Two external kernel packages fill the gaps the mainstream paths refuse. On compute capability 7.x, cuDNN's SDPA needs SM80, tokamax has no kernel, and XLA gates Pallas/Triton at sm_80 — so `colabfold-legacy-kernels` (sm_70/sm_75 CUDA kernels registered as XLA FFI targets) is the **only fused attention a T4 or V100 can run**, measured at 3.01–3.35× the XLA path at this fork's own triangle-attention shape (max|d| 1e-4), in **float16** because Volta/Turing tensor cores lack bf16. On Ada and consumer Ampere, `colabfold-kernels`' Pallas flash attention sizes its blocks against the device, measured on an A10 at N=384: XLA 8.635 ms, cuDNN 2.409, tokamax *fails*, Pallas **0.723 ms** — 3.3× cuDNN. Both packages grew a backward (dQ/dK/dV and dBias) in their 0.4.0 releases; dBias matters because AF3 reaches the pair representation through the attention bias, so a design step on a T4 needs it.

Sources: [volta_attn.py](src/alphafold3/model/components/volta_attn.py#L1-L42), [pallas_attn.py](src/alphafold3/model/components/pallas_attn.py#L1-L33)

> [!TIP]
> The Ada row hides an upstream trap: tokamax gates Triton on `compute_capability >= 8.0`, which wrongly includes Ada (8.6/8.9) — those cards then fail at kernel *launch* with "Shared memory size limit exceeded", which tokamax's trace-time fallback cannot catch. `platform.needs_tokamax_patch()` identifies exactly these cards; cuDNN is therefore the Ada default, not XLA (measured 1.48× on the A10 i_con scorer, 1.26× on the diffusion path, i_con/ipSAE identical to ~0.007).

Sources: [platform.py](src/alphafold3/model/components/platform.py#L284-L305)

The GLU kernel is deliberately **separable** from attention (`--glu_kernel`): on an A100 the three fused attentions are within noise of each other, but tokamax's GLU is worth nothing over plain XLA (1.013 ms against 1.009 at N=384) while the Pallas GLU is 1.20× at every measured size. For a *gradient*, though, the answer flips — tokamax's GLU VJP beats Pallas's recomputation at every size, which is why `attention_config(differentiable=True)` picks Triton+tokamax for design runs on both datacenter and Ada cards (on Ada this is also a memory decision: cuDNN's backward OOMs at 384 residues on a 23 GB card where Triton finishes in 4.2 s).

Sources: [platform.py](src/alphafold3/model/components/platform.py#L216-L282), [run_alphafold.py](run_alphafold.py#L446-L459)

## Memory Strategy: Preallocation, Unified Memory and the 40 GB Path

Memory configuration is three tiers. The **default** (set in the Dockerfile) preallocates 95% of a single A100/H100 (80 GB) to fold up to 5,120 tokens. The **unified memory** tier disables preallocation and lets the driver spill GPU memory to host memory — no OOM, at the cost of host-memory-speed access. For an A100 (40 GB), unified memory combines with a `pair_transition_shard_spec` change to reach **4,352 tokens**; the spec entries are `(num_tokens_upper_bound, shard_size)` pairs, where `shard_size=None` means "no upper bound": up to 2,048 tokens no sharding, up to 3,072 shard in chunks of 1,024, everything larger in chunks of 512. Accurate but throughput-limited by the smaller memory.

Sources: [performance.md](docs/performance.md#L212-L239), [performance.md](docs/performance.md#L325-L353)

| Configuration | Env vars | Fits | Cost |
| :--- | :--- | :--- | :--- |
| Default (Docker) | `XLA_PYTHON_CLIENT_PREALLOCATE=true`, `XLA_CLIENT_MEM_FRACTION=0.95` | 5,120 tokens on A100/H100 80 GB | fastest |
| Unified memory | `XLA_PYTHON_CLIENT_PREALLOCATE=false`, `TF_FORCE_UNIFIED_MEMORY=true`, `XLA_CLIENT_MEM_FRACTION=3.2` | > 5,120 tokens; 4,352 on A100 40 GB; 1,280 on V100 | slower (host spills) |
| A100 40 GB extra | `pair_transition_shard_spec = ((2048,None),(3072,1024),(None,512))` | 4,352 tokens | lower throughput than 80 GB |

Sources: [performance.md](docs/performance.md#L241-L262), [docker/Dockerfile](docker/Dockerfile#L67-L79)

> [!TIP]
> `XLA_CLIENT_MEM_FRACTION=3.2` looks like a typo — a memory *fraction* above 1 — but it is intentional in the unified-memory configuration: it tells XLA it may account for 320% of device memory, because the excess pages live in host memory under CUDA unified memory, not on the GPU.

Sources: [performance.md](docs/performance.md#L336-L353)

Output-side memory is opt-in and sizeable: `--save_embeddings` writes trunk single+pair embeddings of `num_tokens × 384 + num_tokens² × 128` float16 values and `--save_distogram` writes `num_tokens² × 64`; both are stored compressed, and `--compress_large_output_files` zstd-compresses the other two largest output files (mmCIF and confidences JSON).

Sources: [run_alphafold.py](run_alphafold.py#L508-L539)

## Compilation Economics: Buckets and the Persistent Cache

XLA compiles per input shape, so compilation cost is managed on two axes. First, **compilation buckets**: any input is padded up to the smallest bucket it fits into, and one compilation serves every shape in that bucket. The default ladder runs 32 → 5,120 tokens; anything larger creates a one-off bucket for exactly that size, so three runs at 5,132/5,280/5,342 tokens would compile three times unless you pass `--buckets 5376`. More buckets trade recompilation against padding waste. Second, the **persistent compilation cache**: `--cache_dir` (default `/tmp/alphafold_cache`) holds the JAX compilation cache *and* the tokamax autotuning cache — point it at a persistent directory (e.g. mounted Google Drive on Colab) to keep compiles across sessions, since compilation measured 79–120 s even at L=300 for a sibling model.

Sources: [performance.md](docs/performance.md#L264-L297), [performance.md](docs/performance.md#L355-L373), [run_alphafold.py](run_alphafold.py#L378-L417)

```mermaid
flowchart LR
    A["input: N tokens"] --> B["pick smallest bucket >= N"]
    B --> C["pad batch to bucket size"]
    C --> D{"persistent cache hit?<br/>keyed on HLO + backend"}
    D -->|hit| F["load executable"]
    D -->|miss| E["XLA compile"]
    E --> F
    F --> G["inference"]
```

Sources: [performance.md](docs/performance.md#L264-L273), [platform.py](src/alphafold3/model/components/platform.py#L328-L346)

The library-level entry point, `platform.enable_compilation_cache`, adds two policies worth knowing: it skips caching anything compiling under `min_seconds` (default 1.0 s), so the cache holds the few large executables that matter rather than thousands of trivial ones; and it prunes to a budget (`max_gb`, default 20, overridable via `AF3_CACHE_MAX_GB`). Cache safety is structural: entries are keyed on the HLO plus backend/target config, so **a hit is the same executable that would have been built, and a stale entry is a cache miss, never a wrong answer**.

Sources: [platform.py](src/alphafold3/model/components/platform.py#L320-L366)

> [!TIP]
> JAX imposes no size limit on the persistent cache, and it will eventually matter: one long multi-model session compiled enough large executables to reach 39 GB, fill a 497 GB disk, and kill a running design job with `No space left on device` — an error message that names neither JAX nor the cache. The budget pruner evicts by access time, so the shapes a session keeps reusing survive; deleting the whole cache is the wrong response, since the next run then recompiles everything.

Sources: [platform.py](src/alphafold3/model/components/platform.py#L369-L399)

Two runtime knobs complement the caches. `--gpu_device` pins a run to one GPU on multi-GPU hosts (index *after* any `CUDA_VISIBLE_DEVICES` filtering), and `--jax_backend` forces `cpu` for testing on machines without a supported GPU — with the contract that CPU mode must use `--flash_attention_implementation=xla`, which `auto` sets for you when it falls back to CPU after finding no GPU or TPU.

Sources: [run_alphafold.py](run_alphafold.py#L277-L297), [run_alphafold.py](run_alphafold.py#L385-L407)

## Throughput: What the Numbers Say

The single-GPU configuration is a headline claim of this repository: DeepMind's published AF3 timings use 16× A100 (40 GB), while this code runs one A100 (80 GB). Compared in GPU-seconds (compile-free inference), the single-card setup wins at every token count — the gap narrows as attention becomes compute-bound:

| Num tokens | 1× A100 80 GB (GPU s) | 16× A100 40 GB (GPU s) | 1× H100 80 GB (s) | Improvement vs 16× |
| :--------: | --------------------: | ---------------------: | :---------------: | :----------------: |
| 1024 | 62 | 352 | 34 | 5.7× |
| 2048 | 275 | 1136 | 144 | 4.1× |
| 3072 | 703 | 2016 | 367 | 2.9× |
| 4096 | 1434 | 3648 | 774 | 2.5× |
| 5120 | 2547 | 5552 | 1416 | 2.2× |

Sources: [performance.md](docs/performance.md#L177-L208)

Kernel choices show up end-to-end as well as op-level. Swapping the A100's GLU from tokamax to the Pallas kernel is only −2.35% on a whole 768-residue fold (31.96 s → 31.20 s, 10 recycles, warm) — small, but 25× the run-to-run spread, and invisible below 512 tokens. Conversely, on a T4 the fused `volta` path turns triangle attention (77% of a pairformer pass there) from 21.965 ms to 7.294 ms at N=384, so the pre-Ampere default is not a nicety but the difference between a usable and an unusable card.

Sources: [platform.py](src/alphafold3/model/components/platform.py#L216-L254), [volta_attn.py](src/alphafold3/model/components/volta_attn.py#L12-L22)

Two structural levers trade quality against time directly: `--num_recycles` (default 10) and `--num_sampling_steps` (None = the model's own default; AF3 uses 200, ESMFold2 15). And for programmatic callers, `staged_fold` in `staged.py` runs the trunk one pass and the sampler one chunk at a time from Python, buying frames, steering, and piecewise execution for **+4% warm overhead** (1.7 s vs the fused path's 1.65 s on a T4, 59 residues, 4 passes, 8 steps) — the overhead was made small by memoising the denoise stage's trace (4708 ms on the first chunk against 118 ms afterwards) and by chunking sampler steps so at most two executables exist per fold. Steering with a callback drops the chunk to 1 step, costing 8% rather than the 14× it was before memoisation.

Sources: [staged.py](src/alphafold3/model/staged.py#L1-L31), [staged.py](src/alphafold3/model/staged.py#L137-L200), [run_alphafold.py](run_alphafold.py#L460-L476)

## The CPU Half: Data Pipeline Throughput

`run_alphafold.py` splits into stages: `--run_inference=false` runs only MSA/template search (CPU-only, often the costliest stage in runtime and RAM), and `--run_data_pipeline=false` runs only featurisation + inference from a JSON that already carries MSAs and templates. The reuse pattern matters most for combinatorial work: precompute MSAs/templates once per fixed chain and copy `unpairedMsa`/`pairedMsa`/`templates` into the assembled inputs, turning *n* × *m* pipeline runs into *n* + *m*.

Sources: [performance.md](docs/performance.md#L10-L61)

Genetic search speed is dominated by **disk speed** (searches hammer sequence databases — the repo ships `copy_to_ssd.sh` and `gcp_mount_ssd.sh` helpers) and by parallelism: AlphaFold 3 searches 4 protein and 3 RNA databases in parallel, so the optimal core count is `jackhmmer_n_cpu × 4` per protein chain. Going above 8 CPUs per tool yields little, but sharded databases unlock full multi-core utilisation: split each FASTA (e.g. `seqkit shuffle --two-pass`, then `seqkit split2 --by-part`), name shards `prefix-00000-of-00003`, reference them as `prefix@3`, pass the per-database Z-value so E-values scale correctly, and cap in-flight shards with `--jackhmmer_max_parallel_shards` / `--nhmmer_max_parallel_shards`. Keep shard sizes consistent across databases (a database 3× larger should have 3× the shards), and expect Jackhmmer/Nhmmer to want well beyond 64 GB of RAM on deep MSAs.

Sources: [performance.md](docs/performance.md#L63-L198), [run_alphafold.py](run_alphafold.py#L310-L339), [copy_to_ssd.sh](src/alphafold3/scripts/copy_to_ssd.sh#L1-L20)

## Measuring It Yourself: dev/bench

The `dev/bench/` tree is the repo's measurement harness: `native/` holds per-vendor harnesses, length/memory sweeps and recorded TSVs for ours-vs-native timing (start with `NATIVE_SETUP.md`, which documents "every trap that produced a wrong number"); `results/` holds the Colab and GPU-gate notebooks with executed outputs and the sweep plots; `grad_sweep.sh`/`glu_grad.py` validate gradients behind the kernel choices; `blob_ab.py` compares CA-RMSD and peak memory across two weight directories. The recorded caveats are measurement law: GPU-only, one measurement at a time, on a quiet host — concurrent jobs and CPU load inflate timings *without failing*; native harnesses run in separate benchmark venvs; and the dated `.txt`/`.tsv` files are historical measurements, not current numbers.

Sources: [README.md](dev/bench/README.md#L8-L45)

## Quick Reference

| Control | Value / default | Effect |
| :--- | :--- | :--- |
| `--flash_attention_implementation` | `auto` | per-capability kernel: triton (A100/H100), cudnn (Ada), volta (cc 7.x + kernels), xla elsewhere |
| `--glu_kernel` | `auto` (follows attention) | triangle-multiplication GLU; `pallas` wins forward on A100, `tokamax` wins backward |
| `--buckets` | 32…5120 ladder | pad inputs to shared compilation buckets |
| `--cache_dir` | `/tmp/alphafold_cache` | JAX compilation + tokamax autotuning cache location |
| `--jax_backend` | `auto` (gpu → tpu → cpu) | force CPU inference (requires `xla` attention) |
| `--gpu_device` | 0 | pin to one GPU on multi-GPU hosts |
| `XLA_FLAGS` (Docker default) | `--xla_gpu_enable_triton_gemm=false` | works around an XLA compilation-time blow-up; cc 7.x instead needs `--xla_disable_hlo_passes=custom-kernel-fusion-rewriter` |
| Unified memory env | `PREALLOCATE=false`, `TF_FORCE_UNIFIED_MEMORY=true`, `MEM_FRACTION=3.2` | spill to host RAM instead of OOM |

Sources: [run_alphafold.py](run_alphafold.py#L378-L459), [docker/Dockerfile](docker/Dockerfile#L67-L79), [performance.md](docs/performance.md#L299-L334)

## Where to Go Next

The kernel-selection code here is the runtime half of the story; the offline half — how weights are remapped, int8/fp16-quantised, and audited so the compiled graph stays numerically faithful — lives in [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping) and [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage). How correctness is *verified* against vendor code, including the rule that staged and fused modes must be compared only within a mode, is covered in [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code). If your performance work touches the data pipeline rather than the GPU, continue to [MSA Search & ColabFold Server](20-msa-search-and-colabfold-server); for what the trunk and sampler are actually computing under these kernels, see [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer) and [Diffusion Sampler & Noise Embedding](9-diffusion-sampler-and-noise-embedding).
