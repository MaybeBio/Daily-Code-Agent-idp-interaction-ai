

The confidence head is the network's self-critic: it reads the trunk's pair/single embeddings plus the diffusion sampler's predicted coordinates and predicts, in closed form, how wrong the structure probably is — per atom (pLDDT), per token pair (PAE, PDE), per atom (experimentally resolved), and globally (pTM/ipTM → ranking_score). This page dissects the Haiku module `ConfidenceHead`, the binning arithmetic that turns logits into scores, and the NumPy post-processing layer that collapses everything into the scalars users rank predictions by. This repository ports not one but roughly seven vendor architectures (AF3, boltz2, HelixFold3, RoseTTAFold3, Chai-1, Protenix, ESMFold2), so the head is organised as a shared skeleton with per-model gates — a pattern worth studying in its own right.

## Position in the Network Graph

The confidence head runs **after** diffusion, unlike in AF2 where confidence was interleaved with recycling. It consumes the frozen trunk embeddings (`single`, `pair`, `target_feat`) and the sampler's final atom positions, runs **its own 4-layer PairFormer stack** with independently trained weights, then emits logits. The separation matters: the trunk never sees confidence gradients, and the confidence pairformer was trained with the same 0.25 pair dropout as the trunk's stack but on a *structure-conditioned* input.

```mermaid
flowchart TB
    subgraph trunk["Pairformer Trunk — [Pairformer Trunk &amp; Evoformer](8-pairformer-trunk-and-evoformer)"]
        S["single (N×C)"]
        Z["pair (N×N×C)"]
        TF["target_feat (N×447)"]
    end
    D["Diffusion sampler — [Diffusion Sampler &amp; Noise Embedding](9-diffusion-sampler-and-noise-embedding)"]
    D -->|"dense_atom_positions (N,A,3)"| RE
    S --> RE["Re-embedding:<br/>distance dgram + projections"]
    Z --> RE
    TF --> RE
    RE --> PF["Confidence Pairformer ×4<br/>(own weights)"]
    PF --> PDE["PDE logits (N,N,64)"]
    PF --> PAE["PAE logits (N,N,64)"]
    PF --> PLDDT["pLDDT logits (N,slots,50)"]
    PF --> RES["resolved logits (N,slots,2)"]
    PDE & PAE --> SC["confidences.py:<br/>rank_metric, chain summaries"]
    PAE --> TM["pTM / ipTM<br/>(TM-score reweighted)"]
    PLDDT --> B["B-factor annotation<br/>(confidence_types.py)"]
```

The head's config fixes the vocabulary of every downstream score: 64 pair bins with `max_error_bin=31.0` Å for both PDE and PAE, 50 pLDDT bins, and 64 classes in the distance one-hot used for re-embedding. These defaults are overridden per model — notably ESMFold2, which trains its own re-embedding boundaries rather than inheriting boltz2's fixed grid.

Sources: [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L52-L80), [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L421-L448)

## Inputs and Re-Embedding the Predicted Structure

The first stage converts the predicted coordinates into a **distance error signature** appended to the pair activation. The canonical AF3 recipe (`_embed_features`) is cheap and structure-only: project `target_feat` with left and right `Linear`s (outer-product style broadcasting, `[:, None]` and `[None]`), then bin the pairwise pseudo-β distances into 39 classes (`arange(3.25, 52.0, 1.25)`), mask by the pair mask, and project through `distogram_feat_project`. No learned distance embedding is involved — the dgram is built analytically via `dgram_from_positions`.

Every other vendor deviates, and each deviation is documented with the parity evidence that motivated it:

| Model | Re-embedding strategy | Distance bins | Notable twist |
|---|---|---|---|
| AF3 / OpenDDE | left/right target_feat projections + analytic dgram | 39, 3.25–52.0 Å | reference implementation |
| boltz2 | full rebuild of `s`/`z` from **nine additive terms** (incl. `s_to_z_prod`, contact conditioning, token bonds) | 64, 2–22 Å fixed | LayerNorms trunk outputs first; ESMFold2 shares the module but learns its own 38 boundaries (3.25–50.75 Å) |
| HelixFold3 | atom cross-attention encoder over CentreRandomAugmentation-perturbed coords | 45, 0–21.5 Å step 0.5 over **centre atoms** (CA/C1′) | output depends on the sampled rotation; encoder skips feed the pLDDT decoder |
| RoseTTAFold3 | AF3-style dgram but over **representative atoms** (CB; CA for Gly; C4/C2 for nucleotides) | 40, 3.25–50.75 Å | all trunk inputs pass through a padding-safe `masked_global_norm` first |
| Chai-1 | reference-atom dgram via `searchsorted` | 16, 3.375–21.375 Å | term is **not masked** by the pair mask |
| Protenix | AF3 dgram **plus a raw unbinned distance `Linear`** (sub-bin resolution) | 39 (same as AF3) | trunk single is `LayerNorm(clamp(s, −512, 512))` before *any* use |
| ESMFold2 | boltz2 rebuild (narrowed 451→447 channels) | learned boundaries | confidence trunk is **pair-only**, no triangle attention |

Two implementation details deserve attention. First, boltz2's rebuild replaces the pair rather than augmenting it — `z_norm(pair) + Σ nine terms` — and the `s_to_z_prod` term was only found by hooking the vendor's activations term-by-term, because it is uncorrelated with every other additive term and kept getting mis-attributed in aggregate-residual fitting. Second, Protenix's clamp-before-norm ordering is load-bearing: normalising 447 channels where native normalises 451 (ESMFold2's `s_inputs_norm` case) rescales every downstream term by a shared factor, which is why widening happens **before** the LayerNorm, not after.

Sources: [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L347-L419), [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L206-L281), [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L283-L345), [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L459-L495)

## The Confidence Pairformer Stack

The re-embedded pair/single feed a `hk.experimental.layer_stack` of four `PairFormerIteration` blocks (`num_layer=4` in `Config`), named `confidence_pairformer`. The stack is structurally identical to the trunk's — same attention and transition configs — but holds disjoint weights, and it is the only consumer of `use_dropout` inside the head: OpenFold3 carries its training-time pair dropout under `pairformer_embedding.pairformer.pair_dropout`, and inference parity for models trained with dropout requires replaying that flag here.

ESMFold2's variant exposes a subtle residual convention: its `FoldingTrunk.forward` returns the *full updated pair* while its call site adds it again (`pair.add_(pair_delta)`), so the pair feeding the logits carries `z_base` **twice**. The port reproduces this as `pair_act = pair_stack_in + pair_act`, and the measured effect is dramatic — PAE residuals drop from 2.5e-02 to 1.35e-06 on the parity gate. ESMFold2 then synthesises its single track by **row-attention pooling** the post-stack pair (a learned scalar per (i,·), softmax over j, projection), since its pair-only trunk never produced a single.

Sources: [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L521-L583)

> [!TIP]
> The `_head_norm` helper is decorated `@hk.transparent` for a reason that has nothing to do with math: Haiku scopes parameter names by the method that *creates* them, so without the decorator the logit LayerNorms would silently move from `<head>/logits_ln` to `<head>/~_head_norm/logits_ln` — and every already-converted model would lose 8 parameters to random init on the next conversion. The structural coverage gate ([Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors)) is what catches this class of bug.

## Pairwise Logit Heads: PDE and PAE

After the stack, two classification heads read the pair activation. Both emit 64-bin logits over `linspace(0, 31, 63)` breaks with an appended catch-all bin (centers at breaks + half-step). The **PDE head** predicts distance error between the input prediction and ground truth; the **PAE head** predicts frame-aligned error. Their expected values are computed identically — `softmax(logits) · bin_centers`, masked — yielding `full_pde`/`average_pde` and `full_pae` in the output dict.

Symmetrisation is the main axis of vendor divergence:

| Convention | Models | Formula |
|---|---|---|
| Symmetrised outside the head | AF3 family | `left + swapaxes(left)` |
| Symmetrised inside the LayerNorm | Protenix, HelixFold3 | norm the symmetrised pair, then project (`use_bias` for HF3) |
| Unsymmetrised | ESMFold2 | PDE head = PAE head topology, **different weights** |
| Hard-masked split | boltz2 | `intra(z)·same_chain + inter(z)·(1−same_chain)`, symmetrised first |

boltz2's split is not a blend — the masks are disjoint, so on a monomer the inter head is dead weight. That is precisely why a monomer-only parity harness cannot detect a missing inter head; validating it requires a complex.

The memory story is equally deliberate. Computing logits in float32 requires materialising a `(N, N, C)` copy — 35 GiB at 6k tokens with 256 channels. `_pair_logits` therefore runs every head in **row slabs** via `mapping.sharded_apply` whenever the copy exceeds `PAIR_LOGIT_SLAB_BYTES = 2³⁰` (1 GiB). The trick is sound because every head here is *row-local*: LayerNorm and channel projections act per (i, j) row independently, so slabbing over rows is mathematically exact. The one constraint — `fn` must not create Haiku modules inside the loop — is documented inline, since a fresh module would get a fresh parameter name mid-slab.

Sources: [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L585-L675), [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L114-L129), [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L49-L50)

## pTM and ipTM: TM-Score-Reweighted PAE

Raw PAE is a matrix; pTM and ipTM are scalars derived from a **TM-score reweighting** of the same PAE probability tensor. `tmscore_adjusted_pae` computes, per token pair, `Σ_bins p(b) · 1/(1 + d²/d0²)` where `d` is the bin center and `d0 = 1.24·(n−15)^⅓ − 1.8` (Yang & Skolnick's equation 5, with `n` clipped to ≥19 to avoid undefined d0). Two variants are emitted: **global** (n = all real tokens) and **interface** (n = token counts of the two chains involved, computed from `asym_id` equality with careful de-duplication of within-chain pairs). The downstream pTM/ipTM scalars are extracted from these matrices — see [Output & Confidence Scores](5-output-and-confidence-scores) for the user-facing contract.

HelixFold3 adds one wrinkle: its pTM is weighted by the **frame mask**, so an ion or a collinear ligand contributes to neither `d0` nor any pair — the head intersects `seq_mask` with `batch.frames.mask` before calling the TM machinery.

Sources: [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L677-L694), [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L836-L891)

## pLDDT: The Per-Atom Logit Head

pLDDT is the only 1D head that reads the **single** activation (and, for HelixFold3, the atom decoder's features). AF3 predicts a 50-class distribution **per dense atom slot** — logits of shape `(N, A_slots, 50)` from `Linear(50)` over `LayerNorm(single)` — then computes the expectation against uniform bin centers at `1/50` steps and scales by 100.

Granularity differs by vendor, and the port handles it without graph branches where possible:

- **boltz2** predicts pLDDT per *token* `(N, 50)`. Because broadcasting one token-level logit across 24 slots is functionally identical to a per-slot weight with all-equal slots, the converter **tiles the weight** to AF3's slot layout — the graph never learns the difference, though every atom of a token still reports the same number.
- **HelixFold3** runs an atom cross-attention *decoder* over `LN(single)` plus the encoder skips from re-embedding, predicting per-atom pLDDT and resolved logits off those features.
- **Chai-1** predicts over 37 slots, but the per-atom gather must match by **atom name against its own slot table** — CB is slot 3 there and dense slot 4 here, and the permutation is residue-type dependent, so it cannot fold into weights; the code builds a name-matching index tensor and `take_along_axis`.
- Rank-indexed models (`PER_ATOM_HEADS_BY_RANK`) index heads by an atom's **rank among its token's real atoms** rather than dense slot — the two agree until a slot is empty (a nucleotide's dropped OP3), where dense-slot indexing silently reads the neighbour's logit. The parity record quantifies the damage: RNA pLDDT correlation 0.43 → 0.9996 after the fix.

Sources: [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L697-L770), [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L752-L763)

## Experimentally Resolved Head

A two-class per-atom classifier whose `softmax(...)[..., 1]` gives the probability that the atom is resolved in an experimental structure. It mirrors the pLDDT head's structure (same LayerNorm-then-Linear over the single, same slot/rank indexing) but with 2 output classes. Two vendors omit it entirely — Chai-1 has no such head, and models registered under `NO_RESOLVED_HEAD` skip construction. The rationale stated in the code is exact and worth internalising: building the head anyway leaves three parameters at random init and produces a `predicted_experimentally_resolved` output that *looks* like a prediction but is noise. Omitting the key is both honest and what makes the converter's coverage accounting exact. The same principle guards the PDE head under `NO_PDE_HEAD`.

Sources: [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L772-L821)

## From Vectors to Scalars: The confidences.py Post-Processing Layer

The head's outputs leave JAX and enter a NumPy layer that computes the scores users actually sort by. The dependency structure is worth seeing as a graph — note how `rank_metric` fuses the confidence head's PDE with the **distogram head's** contact probabilities ([Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer)), an early signal that confidence is a cross-cutting concern rather than one module's output:

```mermaid
flowchart LR
    subgraph head["ConfidenceHead outputs"]
        PAE["full_pae"]
        PDE["full_pde"]
        PLDDT["predicted_lddt"]
    end
    DG["distogram contact_probs"]
    PDE --> RM["rank_metric =<br/>−Σ(pde·contact)/Σcontact"]
    DG --> RM
    PAE --> PTM["pTM / ipTM scalars"]
    PTM --> RS["ranking_score"]
    subgraph struct["Structure-level metrics"]
        FD["fraction_disordered<br/>(windowed rASA > 0.581)"]
        HC["has_clash<br/>(cKDTree, 1.1 Å, >100 atoms)"]
    end
    FD --> RS
    HC --> RS
    RS --> META["InferenceResult.metadata"]
    PLDDT --> B["B-factor + category (H/M/L/D)"]
    PDE --> CS["chain summaries:<br/>ichain / xchain / chain_pair_pde"]
```

The **ranking_score** is a linear combination with fixed weights: `0.8·ipTM + 0.2·pTM + 0.5·fraction_disordered − 100·has_clash`, where ipTM is NaN for single chains and pTM substitutes. The `fraction_disordered` term is an AlphaFold-RSA computation: DSSP solvent accessibility (via the bundled `mkdssp` binding), normalised by Sander & Rost's per-residue maxima, averaged over a 25-residue reflected-padded window, and thresholded at 0.581; identical chain sequences reuse cached rASA profiles. `has_clash` is geometric: a cKDTree neighbour query at 1.1 Å, counting cross-residue or cross-chain contacts, flagging a chain when it exceeds 100 clashes or 50% of its atoms. Token-level PDE summaries (`pde_single`) partition the PDE matrix by `asym_id` into intra-chain, cross-chain, and full weighted means; `chain_pair_pde` produces `[num_chains, num_chains]` mean/min matrices analogous to the PAE-based chain summaries reported in `StructureConfidenceSummary`.

Sources: [confidences.py](src/alphafold3/model/confidences.py#L57-L60), [confidences.py](src/alphafold3/model/confidences.py#L195-L237), [confidences.py](src/alphafold3/model/confidences.py#L33-L97), [confidences.py](src/alphafold3/model/confidences.py#L100-L192), [confidences.py](src/alphafold3/model/confidences.py#L244-L331)

## Confidence Categories: pLDDT → B-Factor → H/M/L/D

The bridge between model output and mmCIF annotation lives in `confidence_types.py`. `ConfidenceCategory` bins pLDDT deterministically — **≥90 HIGH, 70–90 MEDIUM, 50–70 LOW, <50 DISORDERED** — with `from_confidence_score`/`to_char` round-tripping for JSON serialisation. `AtomConfidence` captures per-atom values (chain id, atom number, rounded score, category) by reading the predicted structure's B-factor column, where pLDDT was written during output assembly. `StructureConfidenceSummary` aggregates the scalar side: `ptm`, `iptm`, `ranking_score`, `fraction_disordered`, `has_clash`, plus `[num_chains × num_chains]` matrices (`chain_pair_pae_min`, `chain_pair_iptm`) and per-chain vectors — the complete vocabulary of the `*_summary` outputs documented in [Output & Confidence Scores](5-output-and-confidence-scores).

Sources: [confidence_types.py](src/alphafold3/model/confidence_types.py#L46-L93), [confidence_types.py](src/alphafold3/model/confidence_types.py#L95-L158), [confidence_types.py](src/alphafold3/model/confidence_types.py#L160-L200)

> [!TIP]
> When debugging confidence mismatches against a vendor, divide the problem by *what each head reads*: pLDDT and resolved are the only heads that consume the **single**, while PAE/PDE/pTM consume only the **pair**. ESMFold2's port history is the canonical case study — a misplaced pooling stage left PAE correlated at 0.9947 while pLDDT sat at 0.1059 (values ~4× too low), because only the per-atom heads could see the wrongly-pooled single.

## Vendor Divergence Gates: The Head as a Registry of Exceptions

The head's `__call__` reads less like one algorithm and more like a **decision table** keyed on `global_config.model`. The gates observed in this module:

| Gate | Effect when set |
|---|---|
| `REEMBED_CONFIDENCE_PAIR` | use boltz2's full s/z rebuild instead of the AF3 dgram additive |
| `PAIR_ONLY_TRUNK` | confidence pairformer drops triangle attention; single is row-pooled from the pair; stack output added residually |
| `NO_PDE_HEAD` | skip PDE construction entirely (checkpoint has no trained head; random init would emit noise) |
| `NO_RESOLVED_HEAD` | omit `predicted_experimentally_resolved` key (Chai-1 and friends) |
| `UNSYMMETRISED_PDE` | PDE logits taken as-is, no transpose add (ESMFold2) |
| `PRE_SYMMETRISED_PDE` | symmetrisation lives inside the head LayerNorm (Protenix, HF3) |
| `PER_ATOM_HEADS_BY_RANK` | index per-atom logits by atom rank, not dense slot |
| `LEARNED_CONFIDENCE_BINS` | re-embedding distance boundaries are trained weights, not `linspace` (ESMFold2) |
| `CHAIN_BUCKET_ON_SAME_CHAIN` | relative-position chain bucket keyed on same-chain vs same-entity (ESMFold2 vs boltz2) |
| `PROTENIX_FAMILY` | LayerNorm+clamp the trunk single; add raw unbinned distance term |

The design philosophy — that model identity lives in named, individually-documented gates rather than scattered `if model == ...` blocks — is the same pattern exploited by the converter layer; see [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping) for how weight transformations pair with these forward branches, and [Porting Notes: Branches vs Weight Transforms](15-porting-notes-branches-vs-weight-transforms) for the decision framework of when a divergence belongs in the graph versus in the weights. Parity evidence for each gate is maintained in [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code).

Sources: [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L421-L543), [confidence_head.py](src/alphafold3/model/network/confidence_head.py#L596-L656)

## Where to Go Next

Having seen how confidence is computed, the natural progressions are: downstream, [Output & Confidence Scores](5-output-and-confidence-scores) covers the user-visible JSON/mmCIF contract these scores populate; upstream, [Diffusion Sampler & Noise Embedding](9-diffusion-sampler-and-noise-embedding) explains where `dense_atom_positions` — the head's structure input — comes from; and sideways into weight engineering, [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping) shows how the boltz2 pLDDT weight-tiling trick and HelixFold3's 833-channel concatenation are expressed as pure tensor transforms. For the AF2 sibling's different confidence philosophy (`lddt.py`, per-recycle heads), see [AlphaFold 2 Sibling Network](17-alphafold-2-sibling-network).