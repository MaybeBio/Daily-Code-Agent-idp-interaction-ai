---
name: cassia-api
description: CASSIA single-cell annotation Python API — installation, configuration, and pipeline execution
metadata:
  skill_level: operation
---

# CASSIA API Skill

## Installation

```bash
pip install -e /path/to/CASSIA-main/CASSIA_python
```

Or from PyPI:
```bash
pip install CASSIA
```

## API Key Setup

```python
import CASSIA as cass

# Set API key for your provider
cass.set_api_key("sk-...", "anthropic")  # or "openai", "openrouter"
# For custom base URL:
cass.set_api_key("sk-...", "https://your-base-url.com")
```

## Core API

### `CASSIA.runCASSIA()`

The main entry point for single cell type annotation (single cluster analysis).

```python
result, conversation_history, reference_info = cass.runCASSIA(
    model="claude-sonnet-4-5",       # Model name or alias
    temperature=0.0,                  # Temperature (default: 0)
    marker_list=["CD3D", "CD4", "CD8A"],  # Marker genes to analyze
    tissue="lung",                    # Tissue type
    species="human",                  # Species
    additional_info="",               # Optional context
    provider="anthropic",             # "openai", "anthropic", "openrouter", or base URL
    validator_involvement="v1",       # Validator level: "v1", "v0"
    reasoning=None,                   # "high", "medium", "low" or dict
    use_reference=False,              # Enable reference retrieval
    reference_provider=None,          # Provider for reference
    reference_model=None,             # Model for reference
    reference_cell_type_hint=None,    # Parent-lineage hint
    verbose=False,                    # Print reference info
    proxy=None                        # "china" for China proxy
)
```

Returns:
- `result`: dict with `main_cell_type` and `sub_cell_types`
- `conversation_history`: list of (role, message) tuples
- `reference_info`: dict with reference metadata

### `CASSIA.run_CASSIA_pipeline()`

Full five-stage pipeline: Annotation → Validation → Formatting → Scoring → Reporting.

```python
results = cass.run_CASSIA_pipeline(
    adata_path="path/to/data.h5ad",   # Path to AnnData file
    cluster_key="leiden",             # Cluster key in adata.obs
    marker_key="rank_genes_groups",   # Marker key in adata.uns
    species="human", tissue="lung",
    model="claude-sonnet-4-5", provider="anthropic",
    # Additional pipeline parameters...
)
```

### `CASSIA.set_api_key(provider, api_key)`

Set the API key for a provider.

### `CASSIA.check_formatted_output(structured_output)`

Check if the output has the expected format (main_cell_type and sub_cell_types).

## Model Settings

CASSIA uses `data/model_settings.json` for model configuration. Available providers:
- `openai` — GPT models
- `anthropic` — Claude models
- `openrouter` — Multi-provider access
- Custom base URL — Any OpenAI-compatible endpoint

Use tier shortcuts: `"best"`, `"balanced"`, `"fast"`, `"recommended"`