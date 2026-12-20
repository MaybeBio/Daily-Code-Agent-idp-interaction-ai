# ESM2 Tokenizer

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [esm2/data/tokenizer/__init__.py](esm2/data/tokenizer/__init__.py)
- [esm2/data/tokenizer/special_tokens_map.json](esm2/data/tokenizer/special_tokens_map.json)

</details>



## Purpose and Scope

This document describes the ESM2 tokenizer implementation used in PepTron for converting protein sequences into token representations that can be processed by the ESM2 model. The tokenizer handles amino acid sequence encoding, special token management, and provides a serializable interface compatible with NeMo's distributed training framework.

For information about the broader ESM2 model architecture and configuration, see [ESM2 Model Configuration](#7.1). For details on how tokenized sequences are loaded and processed during training, see [ESM2 Data Pipeline](#7.2).

## Architecture Overview

The ESM2 tokenizer system consists of a thin wrapper around HuggingFace's `transformers.EsmTokenizer` that adds NeMo serialization capabilities and caches tokenizer instances for efficient reuse.

```mermaid
graph TB
    subgraph "External Dependencies"
        HF["transformers.EsmTokenizer<br/>(HuggingFace)"]
        IOMixin["nemo.lightning.io.IOMixin<br/>(NeMo Framework)"]
    end
    
    subgraph "PepTron ESM2 Tokenizer"
        BioNeMoESMTokenizer["BioNeMoESMTokenizer<br/>esm2/data/tokenizer/__init__.py"]
        GetTokenizer["get_tokenizer()<br/>Cached Factory Function"]
        SpecialTokens["special_tokens_map.json<br/>Token Definitions"]
    end
    
    subgraph "Consumers"
        DataModule["ESMDataModule<br/>(Section 7.2)"]
        Model["ESM2Model<br/>(Section 7.1)"]
    end
    
    HF --> BioNeMoESMTokenizer
    IOMixin --> BioNeMoESMTokenizer
    SpecialTokens --> BioNeMoESMTokenizer
    GetTokenizer --> BioNeMoESMTokenizer
    BioNeMoESMTokenizer --> DataModule
    BioNeMoESMTokenizer --> Model
```

**Sources:** [esm2/data/tokenizer/__init__.py:1-34]()

## BioNeMoESMTokenizer Class

The `BioNeMoESMTokenizer` class extends both `transformers.EsmTokenizer` and `nemo.lightning.io.IOMixin` to provide a serializable tokenizer compatible with NeMo's distributed training infrastructure.

### Class Definition

The tokenizer is implemented as a dual-inheritance class that combines HuggingFace tokenization functionality with NeMo I/O capabilities:

| Class | Purpose | Source |
|-------|---------|--------|
| `transformers.EsmTokenizer` | Base tokenizer implementing ESM2 vocabulary and encoding logic | HuggingFace Transformers |
| `nemo.lightning.io.IOMixin` | Provides serialization/deserialization for distributed training | NeMo Framework |
| `BioNeMoESMTokenizer` | Combines both with initialization from local resources | [esm2/data/tokenizer/__init__.py:23-28]() |

### Initialization Process

```mermaid
sequenceDiagram
    participant Client
    participant BioNeMoESMTokenizer
    participant AutoTokenizer
    participant Resources as "importlib.resources.files()"
    participant JSON as "special_tokens_map.json"
    
    Client->>BioNeMoESMTokenizer: __init__()
    BioNeMoESMTokenizer->>Resources: files("esm2.data.tokenizer")
    Resources-->>BioNeMoESMTokenizer: resource path
    BioNeMoESMTokenizer->>AutoTokenizer: from_pretrained(path, use_fast=True)
    AutoTokenizer->>JSON: Load special tokens
    JSON-->>AutoTokenizer: Token mapping
    AutoTokenizer-->>BioNeMoESMTokenizer: configured tokenizer
    BioNeMoESMTokenizer->>BioNeMoESMTokenizer: self.__dict__.update()
    BioNeMoESMTokenizer-->>Client: initialized instance
```

The initialization follows these steps:

1. **Resource Location**: Uses `importlib.resources.files()` to locate the tokenizer configuration directory at `esm2.data.tokenizer`
2. **AutoTokenizer Loading**: Delegates to `transformers.AutoTokenizer.from_pretrained()` with `use_fast=True` for efficient processing
3. **Attribute Transfer**: Copies all attributes from the HuggingFace tokenizer instance using `self.__dict__.update()`

This design pattern ensures the wrapper maintains full compatibility with the underlying HuggingFace tokenizer while adding NeMo-specific functionality.

**Sources:** [esm2/data/tokenizer/__init__.py:24-27]()

## Special Tokens

The tokenizer defines five special tokens used for sequence processing and model training. These tokens are loaded from the configuration file during initialization.

### Token Definitions

| Token | Symbol | Purpose | Typical Position |
|-------|--------|---------|------------------|
| `cls_token` | `<cls>` | Marks the beginning of a sequence | Start of sequence |
| `eos_token` | `<eos>` | Marks the end of a sequence | End of sequence |
| `mask_token` | `<mask>` | Represents masked positions during training | Variable (masked language modeling) |
| `pad_token` | `<pad>` | Pads sequences to uniform length in batches | End of sequence (after `<eos>`) |
| `unk_token` | `<unk>` | Represents unknown or invalid amino acids | Variable (unknown residues) |

```mermaid
graph LR
    subgraph "Example Tokenized Sequence"
        CLS["&lt;cls&gt;<br/>Start Token"]
        AA1["M<br/>Methionine"]
        AA2["A<br/>Alanine"]
        AA3["&lt;mask&gt;<br/>Masked Position"]
        AA4["K<br/>Lysine"]
        EOS["&lt;eos&gt;<br/>End Token"]
        PAD1["&lt;pad&gt;<br/>Padding"]
        PAD2["&lt;pad&gt;<br/>Padding"]
    end
    
    CLS --> AA1
    AA1 --> AA2
    AA2 --> AA3
    AA3 --> AA4
    AA4 --> EOS
    EOS --> PAD1
    PAD1 --> PAD2
```

### Special Token Configuration

The special tokens are defined in a JSON configuration file that follows the HuggingFace tokenizer standard format:

```json
{
  "cls_token": "<cls>",
  "eos_token": "<eos>",
  "mask_token": "<mask>",
  "pad_token": "<pad>",
  "unk_token": "<unk>"
}
```

This configuration is automatically loaded when the tokenizer is initialized and the tokens are accessible as attributes on the tokenizer instance (e.g., `tokenizer.cls_token`, `tokenizer.pad_token`).

**Sources:** [esm2/data/tokenizer/special_tokens_map.json:1-8]()

## Token Management

### Cached Tokenizer Factory

The module provides a `get_tokenizer()` function that implements singleton caching to ensure efficient tokenizer reuse across the application:

```mermaid
graph TD
    subgraph "First Call"
        Call1["get_tokenizer()"]
        Cache1{{"@functools.cache<br/>decorator"}}
        Create1["BioNeMoESMTokenizer()"]
        Instance["Tokenizer Instance"]
    end
    
    subgraph "Subsequent Calls"
        Call2["get_tokenizer()"]
        Cache2{{"@functools.cache<br/>decorator"}}
        Cached["Return Cached Instance"]
    end
    
    Call1 --> Cache1
    Cache1 -->|"cache miss"| Create1
    Create1 --> Instance
    
    Call2 --> Cache2
    Cache2 -->|"cache hit"| Cached
    Instance -.->|"reused"| Cached
```

The factory function uses Python's `functools.cache` decorator to memoize the tokenizer instance:

- **First Invocation**: Creates a new `BioNeMoESMTokenizer` instance and caches it
- **Subsequent Invocations**: Returns the cached instance without re-initialization
- **Thread Safety**: The cache decorator provides thread-safe access in multi-threaded environments

This pattern is particularly important in distributed training scenarios where multiple processes may need tokenizer access, as it prevents redundant initialization overhead.

**Sources:** [esm2/data/tokenizer/__init__.py:30-33]()

## Usage Patterns

### Obtaining a Tokenizer Instance

The recommended way to obtain a tokenizer is through the factory function:

```python
from esm2.data.tokenizer import get_tokenizer

tokenizer = get_tokenizer()
```

This approach ensures:
1. Consistent tokenizer configuration across the application
2. Efficient memory usage through instance caching
3. Compatibility with NeMo's serialization mechanisms

### Integration Points

The tokenizer integrates with several components in the PepTron system:

```mermaid
graph TB
    subgraph "Tokenizer Source"
        GetTokenizer["get_tokenizer()<br/>esm2/data/tokenizer/__init__.py"]
    end
    
    subgraph "Data Loading"
        ESMDataset["ESMDataset<br/>Tokenizes sequences<br/>during __getitem__()"]
        ESMDataModule["ESMDataModule<br/>Provides tokenizer<br/>to datasets"]
    end
    
    subgraph "Model Components"
        ESM2Model["ESM2Model<br/>Uses vocab_size<br/>from tokenizer"]
        Embedding["Embedding Layer<br/>Maps token IDs<br/>to vectors"]
    end
    
    subgraph "Training Pipeline"
        ConfigSystem["Configuration System<br/>May reference tokenizer<br/>properties"]
    end
    
    GetTokenizer --> ESMDataModule
    ESMDataModule --> ESMDataset
    GetTokenizer --> ESM2Model
    ESM2Model --> Embedding
    GetTokenizer --> ConfigSystem
```

### Tokenization Workflow

The typical tokenization workflow in PepTron follows this sequence:

1. **Sequence Input**: Raw amino acid sequence (string)
2. **Encoding**: Tokenizer converts sequence to token IDs with special tokens
3. **Padding**: Sequences in a batch are padded to uniform length
4. **Model Input**: Token IDs are passed to embedding layer

The tokenizer handles all these steps through its inherited HuggingFace methods like `encode()`, `encode_plus()`, and `batch_encode_plus()`.

**Sources:** [esm2/data/tokenizer/__init__.py:1-34](), [esm2/data/tokenizer/special_tokens_map.json:1-8]()

## Implementation Details

### Serialization for Distributed Training

The inheritance from `nemo.lightning.io.IOMixin` enables the tokenizer to be serialized and distributed across multiple GPUs or nodes during training. This is critical for:

- **Checkpoint Saving**: Tokenizer configuration is saved with model checkpoints
- **Multi-Process Training**: Each process can deserialize its own tokenizer instance
- **Reproducibility**: Ensures consistent tokenization across training runs

### Fast Tokenizer Configuration

The tokenizer is initialized with `use_fast=True`, which enables:

- Rust-based tokenization for improved performance
- Parallel processing of batches
- Reduced memory overhead during tokenization

This optimization is particularly important when processing large protein datasets during training.

**Sources:** [esm2/data/tokenizer/__init__.py:23-28]()

---