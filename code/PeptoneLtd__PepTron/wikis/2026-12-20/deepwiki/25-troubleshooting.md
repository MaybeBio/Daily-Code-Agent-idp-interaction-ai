# Troubleshooting

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)

</details>



This page provides solutions to common issues encountered when using PepTron for training and inference. It covers memory management, dependency conflicts, checkpoint handling, data preparation errors, and runtime failures. For detailed parameter configuration, see [Configuration System](#3.1). For training-specific setup, see [Training](#5). For inference configuration, see [Inference](#6).

---

## Memory Management Issues

### Inference Out-of-Memory Errors

PepTron generates protein structure ensembles using diffusion-based sampling, which has significant GPU memory requirements that scale with sequence length and ensemble size.

**Symptoms:**
- `RuntimeError: CUDA out of memory` during inference
- Process killed without error message
- GPU memory allocation failures

**Solutions:**

| Parameter | Location | Recommended Action |
|-----------|----------|-------------------|
| `max_batch_size` | [peptron/model/config.py]() | Reduce to 1 for sequences >500 residues |
| `samples` | [peptron/model/config.py]() | Generate ensembles in multiple runs if needed |
| `num_gpus` | [peptron/model/config.py]() | Increase to distribute load across GPUs |
| `crop_size` | [peptron/model/config.py]() | Not applicable for inference (training only) |

**Memory scaling relationship:**

```
GPU Memory ≈ sequence_length × max_batch_size × samples/num_gpus × model_size
```

For a 1000-residue protein with default settings (samples=10, max_batch_size=1), expect ~20-30GB per GPU.

**Diagnostic steps:**

```bash
# Check GPU memory before running
nvidia-smi

# Monitor GPU usage during inference
watch -n 1 nvidia-smi

# Test with minimal settings first
# In peptron/model/config.py:peptron_o_inference_cueq
"samples": 1,
"max_batch_size": 1,
"num_gpus": 1,
```

**Sources:** [README.md:186-190](), [README.md:215]()

### Training Out-of-Memory Errors

Training memory consumption is dominated by batch size, sequence crop size, and gradient accumulation.

**Symptoms:**
- OOM errors during training initialization
- Crashes during backward pass
- Inconsistent memory failures

**Critical parameters:**

| Parameter | Location | Safe Value | Notes |
|-----------|----------|------------|-------|
| `micro_batch_size` | [peptron/model/config.py:119-163]() | 1-8 | Primary memory control |
| `crop_size` | [peptron/model/config.py]() | ≤384 | Sequences cropped to this length |
| `accumulate_grad_batches` | [peptron/model/config.py:133]() | 1-4 | Simulates larger batches |
| `tensor_model_parallel_size` | [peptron/model/config.py:131]() | 1-8 | Splits model across GPUs |

**Memory optimization strategy:**

```
Effective Batch Size = micro_batch_size × accumulate_grad_batches × num_gpus
```

To maintain training dynamics while reducing memory:
1. Keep `micro_batch_size=1`
2. Increase `accumulate_grad_batches` to compensate
3. Monitor validation loss for training stability

**Sources:** [README.md:215](), [README.md:119-163]()

---

## Environment and Dependency Issues

### Docker Container Issues

**Container fails to build:**

```bash
# Error: CUDA version mismatch
ERROR [stage-1 5/10] RUN pip install cuequivariance-torch==0.6.1
```

**Solution:**
Ensure Docker has access to NVIDIA runtime:

```bash
# Verify NVIDIA Docker runtime
docker run --rm --gpus all nvidia/cuda:12.0-base nvidia-smi

# If failed, install nvidia-container-toolkit
distribution=$(. /etc/os-release;echo $ID$VERSION_ID)
curl -s -L https://nvidia.github.io/nvidia-docker/gpgkey | sudo apt-key add -
curl -s -L https://nvidia.github.io/nvidia-docker/$distribution/nvidia-docker.list | \
  sudo tee /etc/apt/sources.list.d/nvidia-docker.list
sudo apt-get update && sudo apt-get install -y nvidia-container-toolkit
sudo systemctl restart docker
```

**Container exits immediately:**

Check GPU availability inside container:

```bash
docker run --gpus all -it peptron:latest nvidia-smi
```

**Sources:** [README.md:14-26](), Dockerfile reference

### cuEquivariance Import Errors

**Symptom:**
```python
ImportError: cannot import name 'cuequivariance' from 'openfold'
ModuleNotFoundError: No module named 'cuequivariance_torch'
```

**Root cause:** Version mismatch between OpenFold fork and cuequivariance library.

**Diagnostic diagram:**

```mermaid
graph TD
    ImportError["Import Error:<br/>cuequivariance"]
    CheckInstall["Check installation:<br/>pip list | grep cuequivariance"]
    Version["cuequivariance-torch==0.6.1?"]
    OpenFold["OpenFold fork installed?<br/>nv_upstream_trt_cuequivariance"]
    Triton["Triton version==3.3.0?"]
    Reinstall["Reinstall dependencies:<br/>pip install --force-reinstall"]
    Success["Import successful"]
    
    ImportError --> CheckInstall
    CheckInstall --> Version
    Version -->|No| Reinstall
    Version -->|Yes| OpenFold
    OpenFold -->|No| Reinstall
    OpenFold -->|Yes| Triton
    Triton -->|No| Reinstall
    Triton -->|Yes| Success
    Reinstall --> Success
```

**Solution:**

```bash
# Inside container, verify versions
pip show cuequivariance-torch  # Should be 0.6.1
pip show triton  # Should be 3.3.0

# Check OpenFold installation
python -c "from openfold.utils import cuequivariance; print('OK')"

# If errors persist, reinstall in order
pip uninstall -y cuequivariance-torch triton
pip install triton==3.3.0
pip install cuequivariance-torch==0.6.1
```

**Note:** TorchDynamo warnings about cuequivariance can be safely ignored. They do not affect functionality.

**Sources:** [README.md:216](), Dockerfile dependencies

### ESM2 Tokenizer Issues

**Symptom:**
```python
KeyError: 'esm2_tokenizer not found in registry'
AttributeError: 'BioNeMoESMTokenizer' object has no attribute 'vocab_size'
```

**Related components:**
- [peptron/model/esm2/tokenizer.py]() - `BioNeMoESMTokenizer` class
- [peptron/model/esm2/data.py]() - Token handling in `ESMDataset`
- [peptron/model/esm2/config.py]() - ESM2 configuration

**Solution:**

Ensure tokenizer is properly registered before use:

```python
# Pattern from peptron/model/esm2/tokenizer.py
from nemo.collections.common.tokenizers.tokenizer_spec import TokenizerSpec

# Tokenizer must be registered in NeMo's tokenizer registry
# Check registration in config initialization
```

**Sources:** peptron/model/esm2/ module

---

## Data Preparation Issues

### Data Pipeline Error Resolution

```mermaid
graph TD
    DataError["Data loading error"]
    CheckCSV["Verify CSV format"]
    CSVFormat["Columns: name, seqres<br/>or name, seqres, msa_path"]
    CheckNPZ["Check NPZ files exist"]
    NPZPath["Verify paths in CSV<br/>match actual NPZ locations"]
    CheckMSA["MSA files present?"]
    MSAFormat[".a3m format in<br/>{msa_dir}/{name}/a3m/{name}.a3m"]
    RunPrep["Re-run data preparation:<br/>unpack_mmcif.py or prep_idrome.py"]
    CheckPerms["Check file permissions<br/>and disk space"]
    Success["Data loads successfully"]
    
    DataError --> CheckCSV
    CheckCSV --> CSVFormat
    CSVFormat --> CheckNPZ
    CheckNPZ -->|Missing| RunPrep
    CheckNPZ -->|Present| NPZPath
    NPZPath -->|Mismatch| RunPrep
    NPZPath -->|OK| CheckMSA
    CheckMSA -->|Missing| MSAFormat
    CheckMSA -->|Present| Success
    MSAFormat --> RunPrep
    RunPrep --> CheckPerms
    CheckPerms --> Success
```

### CSV Format Errors

**Inference CSV requirements:**

```csv
name,seqres
protein1,MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQA
protein2,MSHHWGYGKHNGPEHWHKDFPIAKGERQSPVDID
```

**Training CSV requirements (PDB):**

```csv
name,seqres,msa_path,chain_path
5abc_A,MKTAYIAK...,/msa/5abc_A/a3m/5abc_A.a3m,/npz/5abc_A.npz
```

**Training CSV requirements (IDRome):**

```csv
name,seqres,msa_path,chain_path
IDR_001,MSHHWGYG...,/msa/IDR_001/a3m/IDR_001.a3m,/npz/IDR_001.npz
```

**Common errors:**

| Error | Cause | Solution |
|-------|-------|----------|
| `KeyError: 'seqres'` | Column name mismatch | Check header exactly matches `name,seqres` |
| `ValueError: malformed CSV` | Hidden characters, encoding | Re-save as UTF-8, Unix line endings |
| `FileNotFoundError` in training | Invalid paths in `chain_path` or `msa_path` | Use absolute paths or verify relative paths |

**Sources:** [README.md:50-55](), [dataprep/unpack_mmcif.py](), [dataprep/prep_idrome.py]()

### NPZ File Issues

**Symptom:**
```python
ValueError: Failed to load NPZ file
KeyError: 'aatype' not found in NPZ
```

**NPZ file structure (PDB):**
Created by [dataprep/unpack_mmcif.py]()

Expected keys:
- `aatype`: Amino acid type indices
- `atom_positions`: 3D coordinates (N, CA, C, O)
- `atom_mask`: Valid atom indicators
- `residue_index`: Residue numbering
- `b_factors`: Temperature factors

**NPZ file structure (IDRome):**
Created by [dataprep/prep_idrome.py]()

Expected keys:
- `aatype`: Amino acid type indices
- `all_atom_positions`: Full ensemble coordinates
- `all_atom_mask`: Per-frame atom masks
- `num_frames`: Number of ensemble conformations

**Validation script:**

```python
import numpy as np

# Check NPZ integrity
npz_file = np.load('/path/to/protein.npz')
print("Keys:", list(npz_file.keys()))
print("aatype shape:", npz_file['aatype'].shape)
print("positions shape:", npz_file.get('atom_positions', npz_file.get('all_atom_positions')).shape)
```

**Re-generation:**

```bash
# For PDB data
python -m dataprep.unpack_mmcif --mmcif_dir [DIR] --outdir [DIR] --num_workers 4

# For IDRome data
python -m dataprep.prep_idrome --split splits/IDRome_DB-train.csv \
    --ensemble_dir [DIR] --outdir [DIR] --num_workers 4
```

**Sources:** [README.md:84-94](), [README.md:100-106]()

### MSA Generation Failures

**ColabFold API errors:**

```python
requests.exceptions.HTTPError: 503 Server Error
```

**Solutions:**

1. **Rate limiting:** Add delays between requests
2. **Server downtime:** Switch to local MMseqs2 search
3. **Large sequences:** May timeout; use local search

**Local MSA generation setup:**

```bash
# Download databases (requires ~2TB space)
# Following https://github.com/sokrypton/ColabFold/blob/main/setup_databases.sh
wget https://wwwuser.gwdg.de/~compbiol/colabfold/uniref30_2302.tar.gz
tar -xzf uniref30_2302.tar.gz

wget https://wwwuser.gwdg.de/~compbiol/colabfold/colabfold_envdb_202108.tar.gz
tar -xzf colabfold_envdb_202108.tar.gz

# Run local search
python -m scripts.mmseqs_search_helper \
    --split [PATH_TO_SPLIT_CSV] \
    --db_dir [DATABASE_DIR] \
    --outdir [OUTPUT_DIR]
```

**MSA path structure validation:**

```
msa_dir/
├── protein1/
│   └── a3m/
│       └── protein1.a3m
├── protein2/
│   └── a3m/
│       └── protein2.a3m
```

**Sources:** [README.md:87-89](), dataprep/mmseqs_query.py, scripts/mmseqs_search_helper.py

---

## Checkpoint Issues

### Checkpoint Loading Errors

```mermaid
graph LR
    LoadError["Checkpoint load error"]
    CheckPath["Verify checkpoint path"]
    PathExists["Path exists?"]
    CheckFormat["Check directory structure"]
    FormatOK["Contains .nemo or<br/>model weights files?"]
    CheckConfig["Config compatibility"]
    ConfigMatch["Model architecture<br/>matches checkpoint?"]
    CheckVersion["NeMo version"]
    VersionOK["NeMo 2.x compatible?"]
    Success["Checkpoint loads"]
    
    LoadError --> CheckPath
    CheckPath --> PathExists
    PathExists -->|No| FixPath["Correct path in config"]
    PathExists -->|Yes| CheckFormat
    CheckFormat --> FormatOK
    FormatOK -->|No| DownloadAgain["Re-download checkpoint"]
    FormatOK -->|Yes| CheckConfig
    CheckConfig --> ConfigMatch
    ConfigMatch -->|No| FixConfig["Update config.py"]
    ConfigMatch -->|Yes| CheckVersion
    CheckVersion --> VersionOK
    VersionOK -->|No| UpdateEnv["Update environment"]
    VersionOK -->|Yes| Success
    FixPath --> CheckFormat
    DownloadAgain --> CheckConfig
    FixConfig --> Success
    UpdateEnv --> Success
```

### Training Checkpoint Path Configuration

**For fine-tuning from PepTron-base:**

In [peptron/model/config.py:138]():
```python
"initial_nemo_ckpt_path": "/path/to/peptron-base-checkpoint",
```

**For training from scratch:**
```python
"initial_nemo_ckpt_path": "",  # Empty string
```

**Checkpoint directory structure:**

```
peptron-checkpoint/
├── model_config.yaml
├── model_weights.ckpt
├── mp_rank_00/
└── ...
```

### Inference Checkpoint Configuration

Specified via environment variable in [run_peptron_infer.sh]():

```bash
export CKPT_PATH="/path/to/peptron-checkpoint"
```

**Configuration reference in [peptron/infer.py:45]():**
```python
EXEC_CONFIG = config_flags.DEFINE_config_file(
    'config', 
    'peptron/model/config.py:peptron_o_inference_cueq'
)
```

### Model-Checkpoint Compatibility

**Compatibility matrix:**

| Checkpoint | Configuration | Use Case |
|------------|---------------|----------|
| PepTron | `peptron_o_inference_cueq` | Full proteome inference |
| PepTron-base | `peptron_o_inference_cueq` | Structured proteins only |
| PepTron | `peptron_o_mixed` (training) | Fine-tuning on custom data |
| PepTron-base | `peptron_o_mixed` (training) | Transfer learning |

**Verification:**

```python
# Check checkpoint configuration
import yaml
with open('/path/to/checkpoint/model_config.yaml') as f:
    ckpt_config = yaml.safe_load(f)
    print("Model architecture:", ckpt_config.get('model', {}).get('name'))
    print("Hidden size:", ckpt_config.get('model', {}).get('hidden_size'))
```

**Sources:** [README.md:28-34](), [README.md:57-62](), [README.md:138](), [README.md:218]()

---

## Training Issues

### Training Convergence Problems

**Symptoms:**
- Loss does not decrease after initial steps
- NaN or Inf in loss values
- Validation metrics diverge from training

**Diagnostic checklist:**

```mermaid
graph TD
    ConvergenceIssue["Training not converging"]
    CheckData["Validate data paths"]
    DataOK["All CSV files accessible?<br/>NPZ files loadable?"]
    CheckMix["Check data mixing"]
    MixOK["dataset_prob_pdb: 0.3<br/>dataset_prob_idp: 0.7"]
    CheckLR["Verify learning rate"]
    LROk["Warmup configured?<br/>LR not too high?"]
    CheckFreezing["Check layer freezing"]
    FreezeOK["encoder_frozen: True<br/>structure_frozen: False"]
    CheckClusters["Validate train/val split"]
    ClusterOK["train_cutoff set?<br/>No data leakage?"]
    Success["Training converges"]
    
    ConvergenceIssue --> CheckData
    CheckData --> DataOK
    DataOK -->|No| FixData["Fix paths in config.py"]
    DataOK -->|Yes| CheckMix
    CheckMix --> MixOK
    MixOK -->|No| FixMix["Adjust dataset_prob_*"]
    MixOK -->|Yes| CheckLR
    CheckLR --> LROk
    LROk -->|No| FixLR["Adjust warmup_steps_percentage"]
    LROk -->|Yes| CheckFreezing
    CheckFreezing --> FreezeOK
    FreezeOK -->|No| FixFreeze["Update freezing params"]
    FreezeOK -->|Yes| CheckClusters
    CheckClusters --> ClusterOK
    ClusterOK -->|No| FixClusters["Re-run cluster_chains.py"]
    ClusterOK -->|Yes| Success
    FixData --> CheckMix
    FixMix --> CheckLR
    FixLR --> CheckFreezing
    FixFreeze --> CheckClusters
    FixClusters --> Success
```

### Data Path Validation

**Required paths in [peptron/model/config.py:140-157]():**

| Parameter | Type | Purpose |
|-----------|------|---------|
| `train_data_dir_pdb` | Directory | PDB NPZ files |
| `val_data_dir_pdb` | Directory | Validation NPZ files |
| `train_msa_dir_pdb` | Directory | PDB MSA files |
| `val_msa_dir_pdb` | Directory | Validation MSA files |
| `train_chains_pdb` | CSV file | Training entries (pdb_mmcif_msa.csv) |
| `valid_chains_pdb` | CSV file | Validation entries (cameo2022_msa.csv) |
| `train_data_dir_idp` | Directory | IDRome NPZ files |
| `train_msa_dir_idp` | Directory | IDRome MSA files |
| `train_chains_idp` | CSV file | IDRome entries (IDRome_DB-train-msa.csv) |
| `train_clusters` | File | Cluster assignments (pdb_clusters) |
| `mmcif_dir` | Directory | Original mmCIF files |

**Validation script:**

```python
import os
import pandas as pd

config_paths = {
    'train_data_dir_pdb': '/path/to/pdb_npz',
    'train_chains_pdb': 'splits/pdb_mmcif_msa.csv',
    # ... other paths
}

for name, path in config_paths.items():
    if not os.path.exists(path):
        print(f"ERROR: {name} not found at {path}")
    elif path.endswith('.csv'):
        df = pd.read_csv(path)
        print(f"OK: {name} has {len(df)} entries")
    else:
        print(f"OK: {name} exists")
```

**Sources:** [README.md:140-162](), [README.md:218]()

### Data Mixing Strategy Issues

**Configuration in [peptron/model/config.py:154-155]():**

```python
"dataset_prob_pdb": 0.3,  # 30% structured proteins
"dataset_prob_idp": 0.7,  # 70% disordered proteins
```

**Symptoms of incorrect mixing:**
- Model overfits to structured proteins (too much PDB)
- Poor performance on folded domains (too much IDRome)
- Unbalanced training dynamics

**Recommended ratios:**

| Target Application | PDB % | IDP % | Rationale |
|-------------------|-------|-------|-----------|
| Full proteome | 30 | 70 | Default, balanced |
| Structure-focused | 70 | 30 | More globular proteins |
| Disorder-focused | 10 | 90 | IDPs and flexible regions |

**Sources:** [README.md:154-155](), Section 5.2 reference

### Distributed Training Issues

**Multi-node training failure:**

```bash
# Error: Connection timeout between nodes
RuntimeError: NCCL error in: ...
```

**Configuration in [peptron/model/config.py:129-132]():**

```python
"num_nodes": 1,  # Number of machines
"devices": 8,    # GPUs per node
"tensor_model_parallel_size": 1,  # Tensor parallelism
"pipeline_model_parallel_size": 1,  # Pipeline parallelism
```

**Network configuration requirements:**

1. All nodes must be on the same network
2. Port 29500 (default PyTorch DDP port) must be open
3. SSH access between nodes required
4. Shared filesystem or synchronized checkpoints

**Debugging distributed training:**

```bash
# Test NCCL communication
python -c "import torch; print(torch.cuda.nccl.version())"

# Test multi-GPU on single node first
# In config.py:
"num_nodes": 1,
"devices": 2,  # Start with 2 GPUs

# Monitor with
watch -n 1 "ps aux | grep python"
```

**Sources:** [README.md:129-132](), [README.md:168-173]()

---

## Inference Issues

### Physical Filtering

**Post-processing script:** [peptron/pt_to_structure.py]() includes `filter_unphysical_traj` function

**Filtering criteria:**

1. **Bond length validation:** C-N peptide bonds within 1.2-1.5 Å
2. **Clash detection:** No atoms closer than van der Waals radii
3. **Geometry constraints:** Valid backbone angles

**Output directories:**

```
results_path/
├── ensembles/              # All generated structures
│   ├── protein1_0.pdb
│   ├── protein1_1.pdb
│   └── ...
└── physical_ensembles/     # Filtered structures
    ├── protein1_0.pdb
    ├── protein1_3.pdb      # Some frames removed
    └── ...
```

**If all structures filtered:**

```python
# Error indicator: Empty physical_ensembles/ directory
```

**Solutions:**
1. Increase `steps` parameter (more denoising steps)
2. Increase `samples` to get more candidates
3. Review input sequence for non-standard residues
4. Disable filtering for visual inspection of issues

**Sources:** [README.md:66-73](), peptron/pt_to_structure.py

### Batch Size Tuning for Inference

**Interactive tuning process:**

```mermaid
graph TD
    Start["Start with max_batch_size=1"]
    Run["Run inference"]
    Success["Success?"]
    CheckMemory["Check GPU utilization:<br/>nvidia-smi"]
    MemoryUsage["Memory usage < 80%?"]
    Increase["Increase max_batch_size"]
    Optimal["Optimal batch size found"]
    Decrease["OOM error:<br/>Decrease max_batch_size"]
    
    Start --> Run
    Run --> Success
    Success -->|Yes| CheckMemory
    Success -->|No| Decrease
    CheckMemory --> MemoryUsage
    MemoryUsage -->|Yes| Increase
    MemoryUsage -->|No| Optimal
    Increase --> Run
    Decrease --> Run
```

**Tuning table:**

| Sequence Length | GPU Memory | Recommended max_batch_size | Notes |
|----------------|------------|----------------------------|-------|
| <200 | 24GB | 4-8 | Can process multiple samples simultaneously |
| 200-500 | 24GB | 2-4 | Moderate memory usage |
| 500-1000 | 24GB | 1-2 | High memory per sample |
| >1000 | 24GB | 1 | Maximum memory pressure |
| Any | 40GB+ | 2× above values | A100 or similar |

**Sources:** [README.md:183-190]()

---

## Debugging Strategies

### Logging and Monitoring

**Weights & Biases integration:**

Training automatically logs to W&B when configured in [peptron/model/config.py:122]():

```python
"wandb_project": "peptron-stable",
"experiment_name": "your-experiment-name",
```

**Key metrics to monitor:**

- `train_loss`: Should decrease steadily
- `val_loss`: Should track train_loss
- `learning_rate`: Check warmup and decay schedule
- GPU utilization: Should be >80% during training

**Log file locations:**

```
experiment_dir/
├── logs/
│   ├── train.log
│   ├── val.log
│   └── error.log
├── checkpoints/
└── tensorboard/
```

### Common Error Patterns

**Error pattern resolution table:**

| Error Message | Component | Solution |
|--------------|-----------|----------|
| `KeyError: 'aatype'` | NPZ loading | Re-run data preparation |
| `RuntimeError: CUDA out of memory` | GPU memory | Reduce batch sizes |
| `FileNotFoundError: .a3m` | MSA loading | Generate MSAs or fix paths |
| `ValueError: Invalid checkpoint` | Model loading | Verify checkpoint compatibility |
| `ImportError: cuequivariance` | Dependencies | Reinstall cuequivariance-torch |
| `NCCL error` | Distributed training | Check network configuration |
| `NaN in loss` | Training dynamics | Check learning rate, data validity |

### Validation Scripts

**End-to-end validation:**

```python
# Validate complete setup
import os
import pandas as pd
import numpy as np

def validate_setup():
    # Check paths
    assert os.path.exists('splits/pdb_mmcif_msa.csv'), "PDB CSV missing"
    assert os.path.exists('splits/IDRome_DB-train-msa.csv'), "IDRome CSV missing"
    
    # Check CSV format
    pdb_df = pd.read_csv('splits/pdb_mmcif_msa.csv')
    assert 'name' in pdb_df.columns, "CSV missing 'name' column"
    assert 'seqres' in pdb_df.columns, "CSV missing 'seqres' column"
    
    # Check NPZ files (sample)
    if 'chain_path' in pdb_df.columns:
        sample_npz = pdb_df.iloc[0]['chain_path']
        data = np.load(sample_npz)
        assert 'aatype' in data, "NPZ missing 'aatype'"
        print(f"Validation passed. Sample NPZ shape: {data['aatype'].shape}")
    
    print("Setup validation complete!")

validate_setup()
```

**Sources:** Multiple files across dataprep/ and peptron/ modules

---

## Getting Additional Help

### Support Resources

1. **GitHub Issues:** [https://github.com/PeptoneLtd/PepTron/issues]()
   - Search existing issues for similar problems
   - Include error messages, config snippets, and environment details

2. **Configuration Reference:** [peptron/model/config.py]()
   - Review all available configurations
   - Compare against working examples

3. **Community Resources:**
   - PeptoneBench evaluation framework: [https://github.com/PeptoneLtd/PeptoneBench]()
   - IDP-o related tools: [https://github.com/PeptoneLtd/IDP-o]()

### Information to Include in Bug Reports

When reporting issues, include:

1. **Environment:**
   - Docker image version
   - GPU type and driver version (`nvidia-smi` output)
   - CUDA version

2. **Configuration:**
   - Relevant config.py section
   - Command used to run (training or inference)

3. **Error Details:**
   - Complete error traceback
   - Log files from experiment directory

4. **Reproducibility:**
   - Minimal example that reproduces the issue
   - Sample data if applicable (sequences, not full datasets)

**Sources:** [README.md:220-224]()

---