

ColabFold-JAX runs thirteen third-party structure models (AlphaFold 3, Boltz-2, Chai-1, Protenix, OpenFold-3, ESMFold-2, BioEmu2, HelixFold3 and others) as JAX ports of vendor checkpoints. The claim that distinguishes this fork is not "produces plausible structures" but **bit-level agreement with each vendor's stock code** — and that claim is enforced by a purpose-built parity harness in `dev/oracles/`. This page explains how the harness works, how agreement is graded, how the harness stays honest about its own failure modes, and how to re-run the gates. The current results live in `PARITY.md`; the dated investigation log is `docs/parity_log.md`; open items are `dev/oracles/HOLES.md`.

Sources: [PARITY.md](/PARITY.md#L1-L10), [dev/oracles/README.md](/dev/oracles/README.md#L1-L7)

## Core principle: shipped entry points, random-draw injection

Two harnesses implement the gate of record:

- `dev/oracles/vendor_native_parity.py` — covers **every ported model** against its stock vendor.
- `dev/oracles/af3_native_parity.py` — covers `alphafold3` against **DeepMind's own repository**, in a separate interpreter (`~/venv_af3`) because the package names collide.

Both sides run their **shipped entry points** on the same input JSON. The vendor side runs in the vendor's own environment — its own featuriser, model loader and forward pass. Ours runs our featurisation and `Model.__call__`. The harness hands neither side anything except **random draws**: the reference-conformer draw, the samples the confidence head scores, and one noised input for the denoise step. No flag, constructor argument or feature is chosen by the harness. This design is deliberate: its predecessor — hand-built adapters — each re-derived the vendor's setup and could get it wrong *silently* (boltz2's `fix_sym_check` produced a fake 5.8 Å "break" on 2026-10-18). Atoms are matched by `(token, atom name)`, so an atom only one side has is **reported, never silently dropped**.

Sources: [PARITY.md](/PARITY.md#L12-L28), [dev/oracles/vendor_native_parity.py](/dev/oracles/vendor_native_parity.py#L1-L30), [dev/oracles/README.md](/dev/oracles/README.md#L86-L91)

## Harness architecture

```mermaid
flowchart TB
    subgraph DRIVER["vendor_native_parity.py (gate of record)"]
        CASES["af3_native_parity.cases()<br/>23 canonical cases"]
        VENDORS["VENDORS table:<br/>model -> (interpreter, PYTHONPATH, runner)"]
        GRADE["compare() + grade()<br/>corr + max|d|/rms per row"]
    end
    subgraph VENDOR_SIDE["Vendor side (own venv, own process)"]
        RUNNER["*_upstream_runner.py<br/>(boltz2, protenix, chai1, of3, ...)"]
        STOCK["Stock featuriser +<br/>stock forward pass"]
    end
    subgraph OUR_SIDE["Our side (JAX repo)"]
        FEAT["fold_check._fold_setup<br/>(our featurisation)"]
        MODEL["Model.__call__"]
    end
    CASES --> JSON["input JSON +<br/>random draws"]
    JSON --> RUNNER
    JSON --> FEAT
    RUNNER --> STOCK
    FEAT --> MODEL
    STOCK -->|"layout.npz + OUT.npz:<br/>s_inputs, s, z, distogram,<br/>denoised, pae, pde, plddt"| ALIGN["Atom alignment by<br/>(token, atom name)"]
    MODEL -->|"same rows, our order"| ALIGN
    ALIGN --> GRADE
    GRADE --> VERDICT["__VERDICT PASS|FAIL"]
```

The vendor runs in **its own interpreter** (e.g. `~/venv_boltz`, `~/venv_protenix`, `~/venv_of3`, `~/venv_synthyra`, `~/venv_helixfold3`), launched with `python -I` so it is isolated from our tree; a vendor that is a source checkout instead gets *exactly that checkout* on `PYTHONPATH`. All `~/...` paths resolve through `dev_path` in `dev/af3_dev_paths.py`, so a different machine layout only needs `AF3_DEV_HOME` / `AF3_PORTED_DIR` — no script edits.

Sources: [dev/oracles/vendor_native_parity.py](/dev/oracles/vendor_native_parity.py#L121-L157), [dev/oracles/README.md](/dev/oracles/README.md#L29-L36)

## The runner contract

Each vendor family has one upstream runner that speaks a fixed two-command protocol, documented in `boltz2_upstream_runner.py`:

| command | input | output |
|---|---|---|
| `featurise MODEL CASE.json DIR` | the AF3-style case JSON | `DIR/layout.npz`: `atom_name`, `atom_token`, `atom_pad`, `token_pad`, `feat.ref_pos`, `feat.ref_space_uid` |
| `forward MODEL DIR IN.npz OUT.npz` | positions, positions_noisy, noise_level, recycling_steps, precision (in the **vendor's flat atom order**) | s_inputs, s, z, distogram_logits, denoised, pae, pde, plddt |

Inside a runner, *nothing is hand-assembled*: the batch comes from the vendor's own pipeline, the model from its own checkpoint loader with the arguments its own CLI passes, and the forward is the model's own. The **single override** in boltz2's runner is `structure_module.sample` — the only stochastic step — which returns injected coordinates and runs one `preconditioned_network_forward` on an injected `(noised coordinates, sigma)` pair so a denoise step is compared on equal inputs.

Sources: [dev/oracles/boltz2_upstream_runner.py](/dev/oracles/boltz2_upstream_runner.py#L1-L19), [dev/oracles/vendor_native_parity.py](/dev/oracles/vendor_native_parity.py#L16-L30)

## Grading model: correlation and resolution, per row

Each case is graded row-by-row on six objects: `s_inputs`; the trunk single and pair after recycling; distogram logits; one denoise step; and pLDDT/PAE/PDE. Each row is graded on **correlation** *and* **max|d|/rms** (relative magnitude, which catches correlated-but-wrong-scale outputs that correlation alone would pass):

| grade | corr | max\|d\|/rms |
|---|---|---|
| PARITY | ≥ 0.99999 | ≤ 1e-3 |
| CLOSE | ≥ 0.9999 | ≤ 1e-2 |
| LOOSE | ≥ 0.999 | ≤ 1e-1 |
| BAD | otherwise | |

A case PASSes when every row is PARITY or CLOSE; the AF3 harness is stricter and requires PARITY. At the module-gate level, `parity_audit.py --log` classifies each cell into finer statuses: `PARITY`, `FAIL` (worst row named in the headline), `FLOOR` (below the cell's own measured resolution — *not* a pass), `UNGRADED` (printed nothing gradeable), `OK` (self-grading gates), `SCREEN` (accuracy, not parity), `CRASH`, and `SKIP`/`N/A`. A gate may print `__VERDICT PASS|FAIL` to grade itself. This replaced an older rule that counted a cell OK when its script exited 0 — which counted gates that merely *ran*.

Sources: [PARITY.md](/PARITY.md#L29-L40), [dev/oracles/README.md](/dev/oracles/README.md#L44-L63), [dev/oracles/HOLES.md](/dev/oracles/HOLES.md#L7-L14)

## The 23-case suite, plus padding and trajectory

The cases come from `af3_native_parity.cases()` and are deliberately small so each fits a float32 fold on a 23 GB card:

| group | cases |
|---|---|
| chains | `protein` (6MRR), `homodimer`, `heterodimer`, `long_chain` |
| MSA | `msa`, `deep_msa` (>1024 rows), `paired_msa` (species keys) |
| nucleic acids | `rna`, `rna_mod` (PSU), `dna`, `dna_mod` (5CM), `protein_dna` |
| ligands | `ligand_ccd` (ATP), `ligand_smiles`, `ion` (MG), `multi_ligand` |
| modified / unknown | `ptm` (SEP), `unknown` (X) |
| bonds | `covalent` (NAG on Asn), `glycan` (NAG–NAG) |
| templates | `template` (5K9P, carries SEP), `template_std`, `multi_template` |
| cyclic | `cyclic` (only for vendors whose input can express it) |

Two checks run on top: **padding** (`OURS_BUCKET=shipped` pads our side exactly as `run_alphafold.py` does — real tokens must not move) and **full trajectory** (`--trajectory` runs each side's complete sampler with every random draw injected by meaning: initial positions plus each step's augmentation rotation, translation and noise). Trajectory distance is reported as the maximum per-atom distance between final coordinates, alongside the superposed RMS after removing rigid-body difference.

Sources: [PARITY.md](/PARITY.md#L39-L77), [dev/oracles/vendor_native_parity.py](/dev/oracles/vendor_native_parity.py#L266-L316)

## Results by model (status as of PARITY.md, 2026-10-20)

Every model matches its stock vendor on every input that vendor can take; all runs used float32 with `JAX_DEFAULT_MATMUL_PRECISION=highest`, on A10 and A100 GPUs:

| model | stock reference | 23 cases | trajectory |
|---|---|---|---|
| `alphafold3` | DeepMind v3.0.4-49 | 23/23 (PARITY-only rule) | — |
| `boltz2` | boltz 2.2.1 | 23/23 + `cyclic` | CLOSE, 0.025 Å |
| `chai1` | chai_lab 0.6.1 | 20/20, 3 N/A | PARITY, 0.001 Å |
| `protenix2` | Protenix v2.0.0 | 23/23 | CLOSE, 0.012 Å |
| `protenix1` | v1 checkpoint on v2 code | 23/23 | LOOSE (see below) |
| `opendde` | OpenDDE v1.1.0 | 23/23 | PARITY, 0.000 Å |
| `openfold3` / `openbind0` | OF3 0.4.5 / v0.5.0 | 21/21, 2 N/A | PARITY, 0.000 Å |
| `intellifold2` | IntelliFold v2.0.4 | 23/23 | PARITY, 0.005 Å |
| `esmfold2` family (4 releases) | esm 3.4.1 / Synthyra | 20–23/23 | PARITY, 0.000 Å |
| `bioemu2` | BioEmu2 @7846769 | 20/20, 3 N/A | PARITY, 0.000 Å |
| `mol1` | Mol-1 @bfc01fa | 24/24 | CLOSE, 0.066 Å |
| `helixfold3` | PaddleHelix @8e3991a | 20/20 vs its own spread | PARITY, 0.000 Å |
| `af2_ptm`/`af2_multimer` | DeepMind AF2 | 18 gates, all green | — |

The single LOOSE row is instructive: protenix1's difference is almost entirely a 0.9° rigid rotation; after superposition only 0.0066 Å remains. To separate model sensitivity from a port bug, the harness nudges the vendor's *own* trunk outputs by 1e-5 (`TRAJ_FLOOR=trunk`) and protenix1 then rotates *itself* by 0.38° — its sampler amplifies 1e-5-level trunk differences into a global rotation. The raw grade stays LOOSE rather than being relaxed. HelixFold3 needs the same discipline (`CASE_FLOOR=1e-6`) because stock is chaotic under recycling: nudging its initial pair by 1e-6 moves its trunk pair by max|d|/rms 3.3 after two passes.

Sources: [PARITY.md](/PARITY.md#L42-L59), [PARITY.md](/PARITY.md#L79-L99), [PARITY.md](/PARITY.md#L100-L115), [PARITY.md](/PARITY.md#L206-L218)

## Handling what a vendor cannot do: N/A, patches, conventions

A case is **N/A** only when the *stock* vendor has no way to express the input. Its runner exits with code 3 (`VENDOR_NA_EXIT`), which the harness reports as N/A — never as PASS, and never confused with a crash, which is always a FAIL. Our port runs every such input; there is simply nothing to compare against. Examples: chai1 takes ligands as SMILES only; stock OpenFold3 never reads `Query.covalent_bonds`; IntelliFold parses `cyclic: true` but its `RelativePositionEncoding` never reads `cyclic_period`.

Where stock itself is buggy, the harness **patches the vendor** behind a flag rather than letting a correct port read as failure — e.g. OpenFold3 0.4.5's three MSA bugs (`OF3_DIAG_FIX_PROFILE`, `_DELETION`, `_PAIRED`, all fixed upstream in v0.5.0). And where a vendor *deliberately* differs from AlphaFold 3, the port must reproduce the vendor's convention: RF3's TaxID pairing and real-token-count triangle division, chai's numpy 1.26 unstable-quicksort row order (pinned via `NPY_DISABLE_CPU_FEATURES`, without which `paired_msa` read BAD on an AVX-512 CPU), OF3's paired-MSA row stacking. These fixes live in the model's spec or pipeline policy — not in the harness.

Sources: [PARITY.md](/PARITY.md#L102-L137), [dev/oracles/vendor_native_parity.py](/dev/oracles/vendor_native_parity.py#L114-L157), [PARITY.md](/PARITY.md#L139-L204)

## Module-level gates (L0–L7): localising a failure

The whole-model harness *detects* a disagreement but not *where* it is. The older module-gate matrix compares one module at a time on bounded inputs and localises the fault. `bash dev/oracles/run_all_parity.sh` drives all levels serially and resumably:

| level | what it compares |
|---|---|
| L0 | conversion coverage: every checkpoint tensor accounted for, both directions |
| L1 / L1r / L1x | trunk: pairformer, MSA module, templates, distogram; real input; complex |
| L2 | diffusion conditioning, token transformer, atom encoder and decoder |
| L3 | one full denoise step |
| L4 | confidence head: PAE, PDE, pLDDT, resolved |
| L5 / L6 | end-to-end fold vs an experimental structure; modality coverage |
| L7 | the output side: fold → mmCIF → parse back → compare |
| Lg | differentiability in the sequence (design path) |

Last full run: 369 cells — 295 OK, 1 SKIP, 73 N/A, **0 FAIL**; 346 comparisons graded PARITY=304, CLOSE=14, FLOOR=17, DIAG=6, LOOSE=5, BAD=0. `gate_applies.py` decides from the registry whether a cell is a hole or genuinely N/A, so an empty cell can never quietly mean "not run". The driver doesn't call the whole-model harness; its own log summary doubles as the coverage matrix — if it disagrees with `PARITY.md`, the document is stale.

> [!TIP]
> Three rules the module gates learned the hard way, each after producing a wrong number first: **truncate BOTH sides** when shortening a stack (cutting only ours read corr −0.19 twice); **match the storage dtype** (intellifold2's blob stores trunk weights in bf16 on purpose — comparing to fp32 native read plddt corr 0.614); **use the vendor's alphabet** (rf3 transposes G/C against of3, so a wrong permutation disagrees exactly in the nucleic classes).

Sources: [PARITY.md](/PARITY.md#L360-L393), [dev/oracles/README.md](/dev/oracles/README.md#L65-L91), [dev/oracles/run_all_parity.sh](/dev/oracles/run_all_parity.sh#L1-L26)

## The harness audits itself

Roughly half of the recorded parity work was finding faults in the *harness*, not the port — each with a distinguishing signature worth reusing:

| harness fault | signature that exposed it |
|---|---|
| rf3's chirality term disabled on the native side | `ZERO_POS=1` made the encoder exact — the chirality signal is the only gradient w.r.t. noisy coordinates |
| boltz2 fed the dense atom layout when its featuriser packs | `c_atom_cond` (no window) stayed at 0.999999 throughout |
| `SingleConditioning` fed sigma instead of `c_noise(sigma)` | rms 0.4367 of native's with max|d| 6762 — a Fourier embedding with an off-by-huge input |
| BLOCKS truncating only our side | the 1-block run came back *worse* than the 3-block one |
| vendor checkpoint changed under a pinned gate (ESMFold2 hub revision switched upstream) | cells flipped OK→SKIP with nothing of ours changing — the first "dependency moving" fault |
| published HF blobs six days behind the graph | the matrix can't see it: gates read local `~/ported/<model>`, so `dev/audit_published.py --apply` verifies what a *user* downloads |

The provenance guard is structural: `run_all_parity.sh` appends every vendor tree's revision and every venv's jax/haiku/rdkit/torch to `provenance.txt` per invocation, because a moved checkout or new hub revision changed what a gate measured with no trace. Runs also happen **serially, on GPU, never in CI** — two concurrent jobs OOM a 23 GB card, CPU hides the flash-attention path, and the vendor environments exist only on a development machine.

> [!TIP]
> max|d| moves ~20% between processes on the same input because XLA autotunes by timing; in-process reruns are bit-identical. Read **corr and max|d|/rms**, never raw max|d|, when comparing two runs — and never read a SKIP as "always been that way"; comparing classifications *between* runs is what catches silent dependency changes.

Sources: [dev/oracles/HOLES.md](/dev/oracles/HOLES.md#L36-L76), [docs/parity_log.md](/docs/parity_log.md#L7-L40), [docs/parity_log.md](/docs/parity_log.md#L156-L214), [dev/oracles/run_all_parity.sh](/dev/oracles/run_all_parity.sh#L23-L26), [dev/oracles/run_all_parity.sh](/dev/oracles/run_all_parity.sh#L68-L94), [dev/oracles/README.md](/dev/oracles/README.md#L29-L42)

## Re-running the gates

```bash
# one model, all cases (the vendor's environment is looked up in VENDORS)
~/venv/bin/python dev/oracles/vendor_native_parity.py boltz2
# chosen cases; the full sampler; padded like a real run
~/venv/bin/python dev/oracles/vendor_native_parity.py rosettafold3 paired_msa template
~/venv/bin/python dev/oracles/vendor_native_parity.py protenix2 protein --trajectory
# alphafold3 against DeepMind's repository
~/venv/bin/python dev/oracles/af3_native_parity.py
# the module gates, every model, resumable
bash dev/oracles/run_all_parity.sh all
```

Each case runs in its own process, so a case that runs out of memory does not starve the next. Useful environment variables:

| variable | effect |
|---|---|
| `VENDOR_NO_TAPS=1` | skip the vendor's localisation taps (large files) |
| `OPENDDE_CHUNK=64` | chunk OpenDDE's trunk, needed for `long_chain` |
| `TRAJ_FLOOR=trunk` | measure the vendor against itself with its trunk nudged 1e-5 |
| `MODEL_DIR` | use an alternative blob for our side (e.g. an fp32-converted variant) |
| `OURS_BUCKET=shipped` | pad ours exactly as the shipped CLI does |
| `OURS_NO_CONSTRAINTS=1` | negative control for constraint cases — must FAIL |

One dependency is checked at the wall: reference conformers are RDKit embeddings, so both sides must use the same RDKit version, and `af3_native_parity.py` refuses to compare when they differ.

Sources: [PARITY.md](/PARITY.md#L427-L452), [dev/oracles/README.md](/dev/oracles/README.md#L9-L27)

## Where this fits in the porting workflow

Parity testing is the verification half of the porting loop documented across this catalog. The [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors) gates L0 conversion coverage; the [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping) and [Quantization](12-quantization-int8-and-fp16-storage) pages explain what L1–L4 then compare *values* for; [Porting Notes: Branches vs Weight Transforms](15-porting-notes-branches-vs-weight-transforms) explains why many parity fixes land as weight transforms rather than graph branches; and [Adding a New Model Guide](16-adding-a-new-model-guide) treats a green `vendor_native_parity.py` run as the acceptance criterion for a new port. Model-specific parity campaigns are covered in [AlphaFold 2 Sibling Network](17-alphafold-2-sibling-network) (18 AF2 gates), [ESM Language Model Towers in JAX](18-esm-language-model-towers-in-jax), and [BioEmu2 Trunk & Steering Modes](19-bioemu2-trunk-and-steering-modes); the GPU/precision constraints these harnesses run under are covered in [Performance, Memory & GPU Portability](23-performance-memory-and-gpu-portability).