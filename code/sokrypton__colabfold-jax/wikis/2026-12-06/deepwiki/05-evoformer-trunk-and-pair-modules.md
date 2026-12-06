# Evoformer Trunk and Pair Modules

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/alphafold3/model/model_config.py](src/alphafold3/model/model_config.py)
- [src/alphafold3/model/model_registry.py](src/alphafold3/model/model_registry.py)
- [src/alphafold3/model/network/atom_cross_attention.py](src/alphafold3/model/network/atom_cross_attention.py)
- [src/alphafold3/model/network/confidence_head.py](src/alphafold3/model/network/confidence_head.py)
- [src/alphafold3/model/network/diffusion_head.py](src/alphafold3/model/network/diffusion_head.py)
- [src/alphafold3/model/network/diffusion_transformer.py](src/alphafold3/model/network/diffusion_transformer.py)
- [src/alphafold3/model/network/distogram_head.py](src/alphafold3/model/network/distogram_head.py)
- [src/alphafold3/model/network/evoformer.py](src/alphafold3/model/network/evoformer.py)
- [src/alphafold3/model/network/modules.py](src/alphafold3/model/network/modules.py)
- [src/alphafold3/model/network/modules_test.py](src/alphafold3/model/network/modules_test.py)
- [src/alphafold3/model/network/template_modules.py](src/alphafold3/model/network/template_modules.py)
- [src/alphafold3/model/pipeline/chiral_features.py](src/alphafold3/model/pipeline/chiral_features.py)
- [src/alphafold3/model/pipeline/model_features.py](src/alphafold3/model/pipeline/model_features.py)

</details>



## Purpose and Scope

This document details the architecture, data flow, and implementation of the Evoformer trunk, pairformer stacks, triangle operations (multiplication and attention), MSA modules, relative positional encodings, and recycling mechanisms within the `colabfold-jax` repository. These components form the core representation-learning engine of the AlphaFold 3-style JAX architecture, mapping input token and MSA representations into updated pair and single embedding spaces [src/alphafold3/model/network/evoformer.py:20-35](), [src/alphafold3/model/network/modules.py:20-54]().

Sources:
- `src/alphafold3/model/network/evoformer.py` [src/alphafold3/model/network/evoformer.py:20-35]()
- `src/alphafold3/model/network/modules.py` [src/alphafold3/model/network/modules.py:20-54]()

---

## 1. Evoformer Trunk and Pairformer Stacks

The Evoformer trunk processes token and pair features through stacked iterative blocks. Unlike AlphaFold 2's distinct MSA and pair representations operating in separate parallel pathways, AlphaFold 3's pairformer trunk operates primarily on the pair representation $z_{ij}$ and single representation $s_i$, with optional MSA stack passes.

### Layer Stack Mechanics and Gradient Checkpointing (`remat`)
The trunk builds deep stacks using `_stack`, which supports Haiku gradient checkpointing (`hk.remat`) to trade compute time for memory during backward passes, enabling scaling to longer sequences [src/alphafold3/model/network/evoformer.py:43-59]().

```mermaid
graph TD
    subcode["Natural Language Space to Code Entity Space: Trunk Execution"]
    InputFeats[""Input Features Batch""] --> Embed[""Embedding & Token Bonds""]
    Embed --> Stack[""_stack (num_layer, PairFormerIteration, remat)""]
    Stack --> TriangleMult[""Triangle Multiplication (Outgoing/Incoming)""]
    TriangleMult --> TriangleAtt[""Triangle Attention (Starting/Ending Node)""]
    TriangleAtt --> Transition[""TransitionBlock (GLU / Swish)""]
    Transition --> OutputPairs[""Updated Pair & Single Embeddings""]

    classDef default fill:#fff,stroke:#000,stroke-width:1px;
```
*Diagram 1: Mapping natural language stack conceptualization to code entities in `src/alphafold3/model/network/evoformer.py` and `modules.py`.*

Sources:
- `src/alphafold3/model/network/evoformer.py` [src/alphafold3/model/network/evoformer.py:43-59]()
- `src/alphafold3/model/network/modules.py` [src/alphafold3/model/network/modules.py:104-155]()

---

## 2. Triangle Multiplication and Triangle Attention

The pair representation $z_{ij}$ is continuously updated using geometric reasoning modules: Triangle Multiplication and Triangle Attention. These enforce 3D consistency across relational triangles of tokens $(i, j, k)$.

### Triangle Multiplication
Triangle multiplication updates pair features by accumulating paths through intermediate nodes $k$:
- **Outgoing Edge Updates**: Computes updates based on outgoing paths $i \to k$ and $j \to k$.
- **Incoming Edge Updates**: Computes updates based on incoming paths $k \to i$ and $k \to j$.
- **Fused Kernels**: The codebase supports accelerated Pallas/ColabFold fused kernels via `TRIMUL_KERNELS` to bypass materializing full intermediate tensors [src/alphafold3/model/network/modules.py:45-47]().

### Triangle Attention
Triangle attention applies biased self-attention along rows and columns of the pair matrix:
- **TriangleAttentionStartingNode**: Attends along row axes using edge representations as attention biases [src/alphafold3/model/network/modules.py:41-44]().
- **TriangleAttentionEndingNode**: Attends along column axes.
- **Pair Dropout**: Implements shared row-wise and column-wise dropout (`_pair_dropout`) to act as a stochastic regularizer during design runs [src/alphafold3/model/network/modules.py:62-88]().

```mermaid
graph TD
    subcode2["Natural Language Space to Code Entity Space: Geometric Modules"]
    PairInput[""Pair Activations z_ij""] --> LayerNorm[""hm.LayerNorm (Input Layer Norm)""]
    LayerNorm --> TriMul[""TriangleMultiplication (Outgoing/Incoming)""]
    TriMul --> TriAtt[""TriangleAttention (Starting/Ending Node)""]
    TriAtt --> PairDrop[""_pair_dropout (Row/Columnwise Dropout)""]
    PairDrop --> TransBlock[""TransitionBlock (GLU feed-forward)""]
    TransBlock --> PairOutput[""Updated Pair Representation""]

    classDef default fill:#fff,stroke:#000,stroke-width:1px;
```
*Diagram 2: Relationship between pair representation layers and classes defined in `src/alphafold3/model/network/modules.py`.*

Sources:
- `src/alphafold3/model/network/modules.py` [src/alphafold3/model/network/modules.py:37-88]()

---

## 3. MSA Modules and Information Flow

When multiple sequence alignments (MSAs) are present, the MSA module extracts evolutionary covariance and maps it into the pair and single representations.

- **MSA Attention**: Computes pair-weighted averaging across sequence depth dimensions.
- **Subsampling**: Supports dynamic MSA depth subsampling (`subsample_msa_feature_dict_valid_first`) to maintain memory limits [src/alphafold3/model/model_registry.py:110-114]().
- **Integration**: MSA activations update the single sequence representation $s_i$, which subsequently conditions pair updates via outer product and linear projections.

Sources:
- `src/alphafold3/model/model_registry.py` [src/alphafold3/model/model_registry.py:110-114]()
- `src/alphafold3/model/network/modules.py` [src/alphafold3/model/network/modules.py:37-54]()

---

## 4. Relative Encodings and Positional Embeddings

To provide translation and rotation invariance while retaining local sequence topology, the network incorporates relative positional encodings.

| Encoding Type | Description | Code Reference / Behavior |
| :--- | :--- | :--- |
| **Residue Distance** | Clipped residue index separation within chains | `featurization.create_relative_encoding` |
| **Token Offset** | Relative position of tokens within multi-token residues | Binned token index separation |
| **Chain / Entity ID** | Same-entity vs. different-entity indicators | Prevents inter-chain cross-talk in symmetric complexes |
| **Cyclic Period** | Optional wrap-around for cyclic peptide topologies | Handled in relative distance calculation |

Sources:
- `src/alphafold3/model/network/confidence_head.py` [src/alphafold3/model/network/confidence_head.py:132-147]()

---

## 5. Recycling Mechanisms

Recycling passes the output embeddings from one inference iteration back into the input of the next iteration, refining structural predictions progressively.

- **Previous Embedding Projections**: Embeddings from the prior step (`prev_embedding`, `prev_pos`) are normalized (`prev_embedding_layer_norm`) and projected into current channel dimensions.
- **SSM Recycling Alternatives**: Certain model variants (such as ESMFold2 release models) substitute standard recycling with State Space Model (SSM) "Parcae" recycling paths or linear projections [src/alphafold3/model/model_config.py:122-127]().

Sources:
- `src/alphafold3/model/model_config.py` [src/alphafold3/model/model_config.py:122-127]()

---