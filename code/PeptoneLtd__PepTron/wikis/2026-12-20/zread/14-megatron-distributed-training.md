

PepTron's training infrastructure is built on **NVIDIA NeMo2 + Megatron-LM**, providing a three-axis parallelism model—tensor parallelism (TP), pipeline parallelism (PP), and data parallelism (DP)—orchestrated through PyTorch Lightning. This page explains the distributed training architecture, the strategy configuration, data-routing across pipeline stages, and the operational environment required to launch multi-GPU training at scale.

## Distributed Training Launch

The canonical entry point for multi-GPU training is `run_peptron_distributed_train.sh`, which uses `torchrun` to spawn one process per GPU:

```bash
export TORCHDYNAMO_SUPPRESS_ERRORS=1
export CUDA_LAUNCH_BLOCKING=1
export PYTHONPATH=<path-to-peptron-repo>
export CUDA_DEVICE_MAX_CONNECTIONS=1

torchrun --nproc_per_node=8 -m peptron.train
```

Three environment variables deserve attention. **`CUDA_DEVICE_MAX_CONNECTIONS=1`** serializes CUDA streams, which is critical for Megatron-LM's overlapping communication/computation kernels—setting this to 1 ensures that all-gather and reduce-scatter operations overlap correctly with forward/backward computation. **`CUDA_LAUNCH_BLOCKING=1`** forces synchronous CUDA execution for deterministic debugging. **`TORCHDYNAMO_SUPPRESS_ERRORS=1`** silences TorchDynamo errors that arise from Megatron's custom autograd functions. By contrast, the single-node `run_peptron_train.sh` launches via plain `python -m peptron.train` without `torchrun`, suitable for single-GPU debugging or profiling.

Sources: [run_peptron_distributed_train.sh](/run_peptron_distributed_train.sh#L1-L8), [run_peptron_train.sh](/run_peptron_train.sh#L1-L5)

## Parallelism Architecture

PepTron composes three orthogonal parallelism dimensions through NeMo2's `MegatronStrategy`. The following diagram illustrates how a training batch flows through the parallelism hierarchy:

```mermaid
flowchart TB
    subgraph DP["Data Parallelism (DDP)"]
        direction TB
        subgraph R0["Rank Group 0"]
            subgraph PP0["Pipeline Stage 0"]
                TP0["Tensor Parallel Group\n(ESM2 Encoder Shards)"]
            end
            subgraph PP1["Pipeline Stage 1"]
                TP1["Tensor Parallel Group\n(Structure Head Shards)"]
            end
            PP0 -->|"inter-stage\nactivations"| PP1
        end
        subgraph R1["Rank Group 1"]
            PP2["Pipeline Stage 0'"]
            PP3["Pipeline Stage 1'"]
            PP2 --> PP3
        end
    end
    DP -->|"gradient\nall-reduce"| DP
```

The strategy is instantiated in `train_model()` as:

```python
strategy = nl.MegatronStrategy(
    tensor_model_parallel_size=tensor_model_parallel_size,
    pipeline_model_parallel_size=pipeline_model_parallel_size,
    ddp="megatron",
    find_unused_parameters=True,
    enable_nemo_ckpt_io=True,
)
```

The `ddp="megatron"` flag selects Megatron-LM's custom distributed data parallel implementation rather than PyTorch's native DDP, which is required for compatibility with the distributed optimizer. **`find_unused_parameters=True`** is necessary because the structure head does not consume all parameters from the ESM2 encoder during every forward pass—specifically, when `encoder_frozen=True`, encoder gradients are zero but the parameters still participate in the computational graph. **`enable_nemo_ckpt_io=True`** activates NeMo2's distributed checkpoint format, which stores per-parallel-rank shards rather than monolithic checkpoints, dramatically reducing checkpoint I/O time at scale.

Sources: [peptron/train.py](/peptron/train.py#L112-L118)

## Parallelism Configuration Defaults

The default configuration in `config.py` sets conservative single-node parallelism values that can be scaled up for multi-node clusters:

| Parameter | Default | Description |
|---|---|---|
| `tensor_model_parallel_size` | 1 | Number of GPUs over which model tensors are sharded |
| `pipeline_model_parallel_size` | 1 | Number of pipeline stages (model layers split across GPUs) |
| `devices` | 8 | GPUs per node |
| `num_nodes` | 1 | Number of nodes in the cluster |
| `micro_batch_size` | 8 | Per-GPU micro-batch size before gradient accumulation |
| `accumulate_grad_batches` | 1 | Number of micro-batches to accumulate before optimizer step |
| `precision` | `bf16-mixed` | Mixed precision mode (bf16 or fp16) |

The **global batch size** is not set directly—it is inferred by `infer_global_batch_size()`, which computes:

> `global_batch_size = micro_batch_size × num_nodes × devices × accumulate_grad_batches ÷ (tensor_model_parallel_size × pipeline_model_parallel_size)`

This ensures that the global batch is evenly divisible across all parallelism axes. With the defaults (micro=8, 1 node, 8 devices, TP=1, PP=1, accum=1), the global batch size is 64.

Sources: [peptron/model/config.py](/peptron/model/config.py#L770-L817), [peptron/train.py](/peptron/train.py#L245-L252)

## Pipeline-Stage Data Routing

A critical aspect of Megatron's pipeline parallelism is that different model stages execute on different GPU ranks, and each stage requires only a subset of the input batch. The `structure_data_step()` function implements this routing by inspecting `parallel_state` from Megatron-LM:

```mermaid
flowchart LR
    Batch["Full Batch\n(all keys)"] --> Filter{"Pipeline Stage?"}
    Filter -->|"first stage"| S0["input_ids\nname, resolution"]
    Filter -->|"last stage"| S1["aatype, residue_index\natom positions, rigids\nCFM features (msa, pseudo_beta)"]
    Filter -->|"intermediate"| S2["Empty\n(pass-through)"]
```

**Pipeline first stage** receives only `input_ids` (tokenized amino acids), `name`, and `resolution`—the minimal inputs needed by the ESM2 encoder. **Pipeline last stage** receives the full structure prediction feature set: atom positions, rigid group frames, backbone rigids, chi angles, and all continuous flow matching (CFM) inputs (`msa_mask`, `pseudo_beta`, `msa_feat`, etc.). Keys not required by the current stage are set to `None`, avoiding unnecessary GPU-to-GPU transfers. After key filtering, `get_batch_on_this_context_parallel_rank()` slices the batch along the sequence dimension to support **context parallelism** (a fourth parallelism mode that partitions long sequences across ranks). All retained tensors are moved to CUDA with `.cuda(non_blocking=True)` for overlapping host-to-device transfers.

Sources: [peptron/data/datamodule.py](/peptron/data/datamodule.py#L38-L130)

## Distributed Optimizer and Learning Rate Schedule

PepTron uses Megatron-LM's **distributed optimizer** (`use_distributed_optimizer=True`), which shards the optimizer state (Adam moments) across data-parallel ranks. This reduces per-GPU memory consumption from O(params × DP) to O(params), a critical optimization for the 3B-parameter ESM2 backbone.

```python
optimizer = MegatronOptimizerModule(
    config=OptimizerConfig(
        lr=1e-4,
        optimizer="adam",
        use_distributed_optimizer=True,
        weight_decay=0.01,
        adam_beta1=0.9,
        adam_beta2=0.95,
        fp16=config.fp16,
        bf16=config.bf16,
    ),
    lr_scheduler=WarmupAnnealDecayHoldScheduler(
        warmup_steps=warmup_steps,
        max_steps=n_steps_train,
        max_lr=1e-4,
        min_lr=1e-6,
        anneal_percentage=0.15,
    )
)
```

The **WarmupAnnealDecayHoldScheduler** implements a three-phase schedule: (1) linear warmup from zero to `max_lr` over `warmup_steps` (default 10% of total steps), (2) cosine annealing down to `min_lr` over the next 15% of remaining steps, and (3) a hold phase at `min_lr` for the final 85% of training. This schedule stabilizes early training of the flow matching velocity field while preventing late-stage oscillation.

Sources: [peptron/train.py](/peptron/train.py#L158-L176)

## Trainer and Mixed Precision

The NeMo2 `Trainer` wraps PyTorch Lightning's trainer with Megatron-specific plugins:

```python
trainer = nl.Trainer(
    accelerator="gpu",
    devices="auto",
    strategy=strategy,
    limit_val_batches=limit_val_batches,
    val_check_interval=val_check_interval,
    max_steps=n_steps_train,
    num_nodes=num_nodes,
    log_every_n_steps=val_check_interval,
    callbacks=callbacks,
    plugins=nl.MegatronMixedPrecision(precision=precision),
)
```

**`MegatronMixedPrecision`** is not PyTorch Lightning's standard mixed precision—it delegates to Megatron-LM's internal `autocast` implementation, which handles the complex interactions between fp16/bf16 casting and Megatron's custom communication primitives. The `devices="auto"` flag automatically detects available GPUs per node, while `num_nodes` controls the total node count for multi-cluster launches. Validation is triggered every `val_check_interval` training steps (default 100) with `limit_val_batches` limiting the number of validation batches to keep validation overhead bounded.

Sources: [peptron/train.py](/peptron/train.py#L143-L154)

## Training Callbacks and Checkpointing

The training loop registers several resilience and observability callbacks:

| Callback | Purpose |
|---|---|
| `RichModelSummary(max_depth=4)` | Prints hierarchical model parameter summary at training start |
| `LearningRateMonitor()` | Logs learning rate to all configured loggers every step |
| `PreemptionCallback()` | Saves checkpoint on preemption signals (SIGTERM), enabling graceful cluster requeue |
| `TimingCallback()` | Records epoch-level timing metrics from NeMo's experiment manager |
| `ModelCheckpoint` | Saves top-20 checkpoints by `val_loss`, plus `last` checkpoint every `steps_to_save_ckpt` steps |

The `ModelCheckpoint` uses `always_save_context=True` to enable NeMo2's SerDe-based checkpointing, where all `IOMixin` objects (data samplers, optimizers, loggers) are serialized alongside model weights. Checkpoint filenames include `{epoch}-{step}-{consumed_samples}` to prevent filename collisions. **Automatic resume** is configured via `resume.AutoResume(resume_if_exists=True, resume_ignore_no_checkpoint=True)`, which searches for the `-last` checkpoint and restores training state including optimizer moments, data sampler position, and global step count.

Sources: [peptron/train.py](/peptron/train.py#L136-L224)

## Data Parallelism and MegatronDataSampler

The `ESMFoldDataModule` extends `MegatronDataModule` and instantiates a `MegatronDataSampler` that coordinates batch distribution across parallel ranks:

```python
self.data_sampler = MegatronDataSampler(
    seq_len=max_seq_length,
    micro_batch_size=micro_batch_size,
    global_batch_size=global_batch_size,
    dataloader_type="single",
    rampup_batch_size=rampup_batch_size,
    output_log=predict_dataset is None,
)
```

The `dataloader_type="single"` selects `MegatronPretrainingRandomSampler`, which maintains a consumed-sample counter that persists across checkpoint resumes—ensuring no training samples are duplicated or skipped after a restart. The dataset is wrapped in `MultiEpochDatasetResampler` with `IdentityMultiEpochDatasetWrapper`, which creates a virtual dataset of exactly `max_train_steps × global_batch_size` samples by repeatedly sampling from the underlying `OpenFoldDataset` (which itself mixes PDB and IDRome data according to configured probabilities).

Sources: [peptron/data/datamodule.py](/peptron/data/datamodule.py#L192-L254)

## Monkey Patching for Distributed Tensor Collation

The `monkey_patch.py` module patches BioNeMo's `batch_collator` function with a safe version (`safe_batch_collator`) that handles edge cases arising from distributed training:

- **Scalar tensors**: Uses `torch.stack` instead of `torch.cat` for 0-dimensional tensors
- **Variable-length sequences**: Pads tensors along the sequence dimension to the maximum length before concatenation along the batch dimension
- **Nested dictionaries**: Recursively collates through `recursive_batch_collator`
- **PassthroughLossReduction.reduce**: Patched to use the safe collator, preventing crashes when Megatron's loss reduction passes variable-shape tensors across ranks

These patches are necessary because Megatron's pipeline parallelism can produce batches with different tensor shapes on different ranks, and the original BioNeMo collator assumes uniform shapes. The patches are applied at import time via `apply_monkey_patches()`.

Sources: [peptron/monkey_patch.py](/peptron/monkey_patch.py#L1-L196)

## Container Environment

The distributed training environment is defined by the Dockerfile, which extends NVIDIA's BioNeMo framework container:

```
FROM nvcr.io/nvidia/clara/bionemo-framework:2.7.1
```

This base image provides Megatron-LM, NeMo2, PyTorch, and CUDA. PepTron adds **cuequivariance** (`cuequivariance_torch==0.8.0` and `cuequivariance-ops-torch-cu12==0.8.0`) for equivariant attention primitives, and **OpenFold** (cloned from the `nv_upstream_trt_cuequivariance` branch) which provides the structure module layers. The `bionemo-moco==0.0.2.2` package supplies the continuous flow matching schedules used during training and inference.

Sources: [Dockerfile](/Dockerfile#L1-L40)

> [!TIP]
> When scaling beyond 8 GPUs, increase `tensor_model_parallel_size` first (it has the best communication-to-computation ratio for the ESM2 encoder's attention layers), then `pipeline_model_parallel_size` for the structure head. Always verify that `global_batch_size` is evenly divisible by `TP × PP`—otherwise `infer_global_batch_size` will raise an error at startup.

> [!TIP]
> Set `CUDA_DEVICE_MAX_CONNECTIONS=1` in all distributed runs. Without it, Megatron-LM's overlapping all-gather/reduce-scatter with forward computation will produce incorrect results due to stream ordering issues on NVIDIA Ampere+ GPUs.

## Scaling to Multi-Node Clusters

For multi-node training, the launch command changes to distribute `torchrun` across nodes via the cluster's job scheduler (SLURM, Kubernetes, etc.). Each node runs the same command with `--nnodes` and `--node_rank` arguments. The key configuration changes are:

1. Set `num_nodes` in the training config to match the cluster node count
2. Set `devices` to the per-node GPU count (typically 8 for DGX systems)
3. Adjust `micro_batch_size` and `accumulate_grad_batches` to maintain the desired global batch size: `global = micro × nodes × devices × accum ÷ (TP × PP)`
4. Ensure shared filesystem access for `experiment_dir` so all ranks can write checkpoints and logs to the same path

The `PreemptionCallback` is particularly important in shared clusters—on preemption, it triggers an immediate checkpoint save, and on relaunch, `AutoResume` automatically continues from the last saved step with full optimizer and sampler state restoration.

## Related Pages

- [Data Pipeline and Feature Processing](11-data-pipeline-and-feature-processing) — details on `OpenFoldSingleDataset` and `OpenFoldBatchCollator` that feed the distributed data pipeline
- [Mixed PDB-IDRome Training Strategy](12-mixed-pdb-idrome-training-strategy) — explains the mixed-dataset sampling that runs under `MegatronDataSampler`
- [Loss Functions and Validation Metrics](13-loss-functions-and-validation-metrics) — covers `ESMFoldLossReduction` and how losses are reduced across parallel ranks
- [Inference and Ensemble Generation](15-inference-and-ensemble-generation) — distributed inference configuration shares the same parallelism primitives
- [Configuration Reference](16-configuration-reference) — complete parameter listing for all distributed training knobs