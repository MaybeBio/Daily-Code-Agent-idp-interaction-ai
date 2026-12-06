# Module-Level Parity Gates

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [converters/common.py](converters/common.py)
- [converters/esmfold2.py](converters/esmfold2.py)
- [dev/oracles/atom_parity.py](dev/oracles/atom_parity.py)
- [dev/oracles/chai1_confidence_parity.py](dev/oracles/chai1_confidence_parity.py)
- [dev/oracles/conditioning_parity.py](dev/oracles/conditioning_parity.py)
- [dev/oracles/confidence_parity.py](dev/oracles/confidence_parity.py)
- [dev/oracles/denoise_parity.py](dev/oracles/denoise_parity.py)
- [dev/oracles/dgram_parity.py](dev/oracles/dgram_parity.py)
- [dev/oracles/diffusion_parity.py](dev/oracles/diffusion_parity.py)
- [dev/oracles/esmfold2_msa_alphabet.py](dev/oracles/esmfold2_msa_alphabet.py)
- [dev/oracles/esmfold2_msa_dump.py](dev/oracles/esmfold2_msa_dump.py)
- [dev/oracles/esmfold2_native_msa.py](dev/oracles/esmfold2_native_msa.py)
- [dev/oracles/fold_from_json.py](dev/oracles/fold_from_json.py)
- [dev/oracles/fold_repeat_probe.py](dev/oracles/fold_repeat_probe.py)
- [dev/oracles/fold_with_native_trunk.py](dev/oracles/fold_with_native_trunk.py)
- [dev/oracles/msa_ablate.py](dev/oracles/msa_ablate.py)
- [dev/oracles/msa_parity.py](dev/oracles/msa_parity.py)
- [dev/oracles/msa_row_check.py](dev/oracles/msa_row_check.py)
- [dev/oracles/native_json/5k9p_msa.json](dev/oracles/native_json/5k9p_msa.json)
- [dev/oracles/native_json/rna_1ehz.json](dev/oracles/native_json/rna_1ehz.json)
- [dev/oracles/native_of3/query_6mrr.json](dev/oracles/native_of3/query_6mrr.json)
- [dev/oracles/native_protenix_dump.py](dev/oracles/native_protenix_dump.py)
- [dev/oracles/native_protenix_fold.py](dev/oracles/native_protenix_fold.py)
- [dev/oracles/output_parity.py](dev/oracles/output_parity.py)
- [dev/oracles/score_native_cif.py](dev/oracles/score_native_cif.py)
- [dev/oracles/score_native_cif_rna.py](dev/oracles/score_native_cif_rna.py)
- [dev/oracles/trunk_init_parity.py](dev/oracles/trunk_init_parity.py)
- [dev/oracles/trunk_stage_parity.py](dev/oracles/trunk_stage_parity.py)
- [docs/parity_log.md](docs/parity_log.md)

</details>



## Purpose and Scope
Module-level parity gates provide an activation-level verification harness [dev/oracles/diffusion_parity.py:1-7]() that tests subgraphs of the shared AlphaFold3 JAX/Haiku graph [converters/common.py:1-12]() directly against vendor PyTorch implementations (such as Protenix [dev/oracles/atom_parity.py:1-20](), Boltz-2 [dev/oracles/trunk_init_parity.py:34-45](), OpenFold3, and ESMFold2 [converters/esmfold2.py:1-31]()). By running modular oracles (grades L0 through L7) on shared or real input features [dev/oracles/atom_parity.py:12-20](), these scripts catch numerical regressions, shape mismatches, convention divergences, and transposition errors independently of end-to-end folding noise.

Sources: [dev/oracles/diffusion_parity.py:1-10](), [dev/oracles/atom_parity.py:1-20](), [dev/oracles/trunk_init_parity.py:34-45](), [converters/common.py:1-12](), [converters/esmfold2.py:1-31]()

---

## Trunk and Initialization Parity Gates
The trunk initialization gates verify that the initial pair representation $z$ and single representation $s$—assembled from relative position encodings, single inputs, bond indices, bond types, and contact conditioning—match vendor implementations before entering the pairformer stack [dev/oracles/trunk_init_parity.py:1-18](). 

The script `dev/oracles/trunk_init_parity.py` extracts raw checkpoints (e.g., Boltz-2) [dev/oracles/trunk_init_parity.py:50-55]() and runs vendor modules like `RelativePositionEncoder` and `ContactConditioning` alongside our graph logic using identical batch token features [dev/oracles/trunk_init_parity.py:62-97](). Similarly, `dev/oracles/trunk_stage_parity.py` steps through pairformer block activations layer-by-layer to isolate accumulation divergences.

```mermaid
graph TD
    InputBatch["BatchTokenFeatures"] --> InitScript["dev/oracles/trunk_init_parity.py"]
    InitScript --> VendorRelPos["RelativePositionEncoder"]
    InitScript --> VendorContact["ContactConditioning"]
    VendorRelPos --> CompareZ["ComparisonUtility_cmp"]
    VendorContact --> CompareZ
    CompareZ --> ZInitGate["Z-Init Parity Grade L1i"]
    
    Sources["Sources: dev/oracles/trunk_init_parity.py:34-97"]
```
Sources: [dev/oracles/trunk_init_parity.py:34-97]()

---

## Conditioning, Atom, and Diffusion Parity Gates
Diffusion and atom-level modules are verified via dedicated oracles that isolate input conditioning, the atom cross-attention encoder, the token diffusion transformer, and full denoise steps [dev/oracles/conditioning_parity.py:1-17](), [dev/oracles/atom_parity.py:1-20](), [dev/oracles/diffusion_parity.py:1-23](), [dev/oracles/denoise_parity.py:1-16]().

* **Conditioning Parity (`dev/oracles/conditioning_parity.py`)**: Tests pair and single conditioners, including Fourier noise embeddings and affine norm conventions [dev/oracles/conditioning_parity.py:3-8]().
* **Atom Parity (`dev/oracles/atom_parity.py`)**: Gates the atom cross-attention encoder (`SWA_ROPE_ATOM_ATTENTION`, `ATOM_ROPE`, `KEY_MASKED_ATOM_ATTENTION`) using real 6MRR featurised atom windows [dev/oracles/atom_parity.py:1-19]().
* **Diffusion Transformer Parity (`dev/oracles/diffusion_parity.py`)**: Verifies token-level diffusion transformer stacks against vendor reference classes [dev/oracles/diffusion_parity.py:1-7](), stubbing out fast CUDA layer norm kernels (`fast_layer_norm_cuda_v2`) with PyTorch reference arithmetic (`_stub_layer_norm`) [dev/oracles/diffusion_parity.py:54-93]().
* **Full Denoise Step (`dev/oracles/denoise_parity.py`)**: Subsumes conditioning, atom encoding, token transformation, and EDM scaling for a complete score model step [dev/oracles/denoise_parity.py:1-15]().

```mermaid
graph TD
    RealBatch["BatchDict_6MRR"] --> AtomScript["dev/oracles/atom_parity.py"]
    AtomScript --> NativeAtomEnc["vendor.AtomAttentionEncoder"]
    AtomScript --> OurAtomEnc["alphafold3.model.AtomCrossAtt"]
    NativeAtomEnc --> CompareAtom["confidence_parity._cmp"]
    OurAtomEnc --> CompareAtom
    CompareAtom --> L2AtomGate["Atom Parity Gate L2"]

    NoiseInput["GaussianNoiseTensor"] --> DiffScript["dev/oracles/diffusion_parity.py"]
    DiffScript --> NativeTrans["vendor.DiffusionTransformer"]
    DiffScript --> OurTrans["diffuser.diffusion_head.transformer"]
    NativeTrans --> CompareDiff["confidence_parity._cmp"]
    OurTrans --> CompareDiff
    CompareDiff --> L2DiffGate["Diffusion Transformer Parity L2"]

    Sources["Sources: dev/oracles/atom_parity.py:1-150, dev/oracles/diffusion_parity.py:1-170"]
```
Sources: [dev/oracles/atom_parity.py:1-150](), [dev/oracles/conditioning_parity.py:1-90](), [dev/oracles/diffusion_parity.py:1-170](), [dev/oracles/denoise_parity.py:1-100]()

---

## Confidence, MSA, and Alphabet Parity Gates
Confidence estimation and multiple sequence alignment (MSA) pipelines are guarded by specialized verification scripts that check expectation bins, outer-product normalisations, and token remapping alphabets [dev/oracles/confidence_parity.py:1-21](), [dev/oracles/msa_parity.py:1-16](), [dev/oracles/esmfold2_msa_alphabet.py:1-19]().

* **Confidence Head Parity (`dev/oracles/confidence_parity.py`)**: Compares pLDDT, PAE, PDE, and pTM head outputs by evaluating logits across distance bins using correlation and p99.9 absolute deviation metrics [dev/oracles/confidence_parity.py:1-58]().
* **MSA Module Parity (`dev/oracles/msa_parity.py`)**: Tests MSA-to-pair outer products and pair-weighted averaging across models like RosettaFold3 and OpenDDE [dev/oracles/msa_parity.py:1-16]().
* **ESMFold2 MSA Alphabet Gate (`dev/oracles/esmfold2_msa_alphabet.py`)**: A static validation script verifying that 33-class ESMFold2 residues, gaps, unknowns, and nucleotides map correctly into AF3 feature columns without silent dropping [dev/oracles/esmfold2_msa_alphabet.py:1-110]().

Sources: [dev/oracles/confidence_parity.py:1-60](), [dev/oracles/msa_parity.py:1-45](), [dev/oracles/esmfold2_msa_alphabet.py:1-139]()

---

## Native Dumps and Harness Infrastructure
To generate reference activations for module-level validation, the harness relies on vendor subprocess runners and hook injection scripts [dev/oracles/output_parity.py:1](), [dev/oracles/native_protenix_dump.py:1-22](). 

`dev/oracles/native_protenix_dump.py` hooks into native vendor objects (`Protenix.get_pairformer_output` [dev/oracles/native_protenix_dump.py:82-84](), `pairformer_stack`, `msa_module`, `template_embedder` [dev/oracles/native_protenix_dump.py:107-111]()) to intercept and serialize intermediate tensors (`s_inputs`, `s_trunk`, `z_trunk`) to `.npz` fixtures [dev/oracles/native_protenix_dump.py:113-142](). These fixtures are subsequently read by modular oracles to establish strict parity grades under controlled execution environments.

Sources: [dev/oracles/output_parity.py:1-30](), [dev/oracles/native_protenix_dump.py:1-145]()

---