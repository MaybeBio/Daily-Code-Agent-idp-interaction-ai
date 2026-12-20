

This page documents the **timing core** of TOPO's co-translational synthesis pipeline: how each codon's in-vivo dwell time is resolved from a dwell-time table, partitioned into O'Brien's three kinetic sub-stages, sampled stochastically, and converted into exact integration-step counts that drive the synthesis loop. The machinery lives in `topo.csp.kinetics` — pure, side-effect-free math with no OpenMM dependencies — and is consumed by the `topo-csp` runner. Topology, force fields, and the MD primitive itself are out of scope here: see [Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner) and [Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models).

The design position is explicit: the older fixed-rate elongation runner (`topo-elongate`) was **removed** because a fixed per-residue step count is not a physically meaningful synthesis model — codon-resolved kinetics via `topo-csp` is the only supported path. This makes the timing module the single source of truth for *how long each residue's MD segment runs*.

Sources: [kinetics.py](topo/csp/kinetics.py#L1-L35), [core.py](topo/csp/core.py#L14-L17)

## The Timing Pipeline at a Glance

The pipeline answers one question for every residue: **how many integration steps does each of the three elongation sub-stages run for?** The answer is computed in three layers — input resolution (config → codon-time lists), stochastic sampling (exponential first-passage times per stage), and unit conversion (seconds → in-silico steps). The full schedule is drawn once at a fresh start, persisted to `dwell_times.dat`, and re-read verbatim on resume.

```mermaid
flowchart TD
    INI["csp.ini keys<br/>codon_times / mrna"] --> P["parse_codon_times"]
    P -->|"a positive number"| U["Uniform mode<br/>every codon = t seconds"]
    P -->|"a table path"| PC["Per-codon mode<br/>mRNA + dwell table"]
    U --> B["build_codon_time_lists<br/>intrinsic = real"]
    PC --> RT["read_codon_time_table<br/>codon to seconds"]
    PC --> RM["read_mrna<br/>split into 3-nt codons"]
    RT --> CTL["codon_time_list<br/>intrinsic mFPT list"]
    RM --> CTL
    CTL --> B
    B --> S["stage_steps for L = L0..L_max<br/>sample_fpt x3 then seconds_to_steps"]
    S --> DS["dwell_times.dat<br/>immutable schedule + PTC header"]
    DS --> R["3 x run_length per residue<br/>n_steps_override = s1 / s2 / s3"]
```

Module-level responsibilities are cleanly separated: `kinetics.py` holds only the timing math, `synth_mrna.py` prepares synonymous-codon mRNAs, `resume.py` owns the schedule file format, and `protocol.py` orchestrates the loop that calls the MD primitive `run_length` (from `core.py`) three times per residue.

```mermaid
flowchart LR
    A["assets/csp/codon_dwell_times/<br/>organism tables"] --> K["kinetics.py<br/>pure timing math"]
    SM["synth_mrna.py<br/>fastest / slowest / median"] --> P["protocol.py<br/>topo-csp runner"]
    K --> P
    RS["resume.py<br/>dwell_times.dat I/O"] --> P
    P -->|"run_length x3 per residue"| C["core.py<br/>per-length MD primitive"]
```

Sources: [kinetics.py](topo/csp/kinetics.py#L1-L35), [protocol.py](topo/csp/protocol.py#L9-L19), [synth_mrna.py](topo/csp/synth_mrna.py#L1-L16), [core.py](topo/csp/core.py#L1-L40)

## Two Timing Modes: Uniform vs Per-Codon

A single INI key — `codon_times` — selects the timing mode via deliberate overloading: a **positive number of seconds** (e.g. `0.05`) activates *uniform* timing where every codon gets that mean dwell (no mRNA needed), while **anything else** is interpreted as a path to a per-codon time table. An absent or blank value leaves timing unset, and since there is no bundled default table, per-codon timing then fails fast in `build_codon_time_lists` rather than silently mis-timing residues. Numeric values are validated to be positive and finite; `NaN`/`inf`/non-positive values raise `ValueError`.

> [!TIP]
> The overload has a sharp edge: a value that parses as a float is **always** a uniform time in seconds, never a filename. A codon-time table must therefore not be named as a bare number — use names like `trans_times.txt` or `./12345.txt`.

| | **Uniform timing** | **Per-codon timing** |
|---|---|---|
| `codon_times` value | Positive number (seconds) | Path to a dwell-time table |
| mRNA file required | No | Yes (protein-specific) |
| Dwell table required | No | Yes — no bundled default |
| `intrinsic` vs `real` lists | Always identical | Identical unless the traffic binary is enabled |
| Codon logged per residue | `"uniform"` | `codons[L-1]` from the mRNA |
| Typical use | Quick tests, scaled timing probes | Organism-accurate kinetics, codon-optimization studies |

Both modes converge on the same artifact: an intrinsic mean-first-passage-time (mFPT) list in seconds, one entry per codon. `codon_time_list` raises `KeyError` if any mRNA codon is missing from the table, so an incomplete table is caught before the run starts rather than producing a silently wrong schedule.

Sources: [kinetics.py](topo/csp/kinetics.py#L47-L96), [kinetics.py](topo/csp/kinetics.py#L189-L250), [kinetics.py](topo/csp/kinetics.py#L552-L562), [protocol.py](topo/csp/protocol.py#L650-L670)

## Codon Dwell-Time Tables

Tables live under `assets/csp/codon_dwell_times/<organism>/` and are plain text: one row per codon in `CODON  TIME  AMINO_ACID` format — RNA alphabet (`U`, with `T` normalized to `U` on read so DNA-style tables work), `#` comments ignored, 64 rows (61 sense + 3 stop). Times are mean in-vivo translation times in **seconds**; larger time = slower codon; stop codons carry the amino acid `STOP`. The third column (amino acid) is what enables the `fastest`/`slowest`/`median` mRNA modes described below, and every organism directory ships a `*_dwell_time_methods.md` with full provenance (source dataset, references, scaling method).

There is **no bundled default**: you pick a table for your organism and elongation rate. The shipped library:

| Organism | File(s) | Basis | Rate anchor |
|---|---|---|---|
| *E. coli* | `ecoli_codon_dwell_times_310K.txt` | Fluitt, Pienaar & Viljoen (2007) mechanistic decoding times, O'Brien-rescaled | Codon-usage-weighted mean = 0.061 s/codon (16.5 aa/s) at 310 K; the most-validated table |
| *S. cerevisiae* | `yeast_codon_dwell_times.txt` | Gardin et al. (2014) relative decoding rates, frequency-weighted | ~0.108 s/codon (~9.3 codons/s) |
| *S. cerevisiae* | `yeast_codon_dwell_times_OBrien.txt` | O'Brien-lab chemical-kinetic model, absolute | ~0.233 s/codon (~4.3 codons/s); most pipeline-native |
| *S. cerevisiae* | `yeast_codon_dwell_times_OBrien_rescaled_9.3.txt` | O'Brien table rescaled | 9.3 aa/s (matches Gardin) |
| *H. sapiens* | `human_codon_dwell_times.txt` | Gobet et al. (2020) liver ribosome-profiling dwell times | Raw values |
| *H. sapiens* | `human_codon_dwell_times_v2_freqweighted.txt` | Same data, frequency-weighted | R = 5.6 codons/s anchor |
| *N. crassa* | `ncrassa_codon_dwell_times_R{5.35,6.7,8.02}_*.txt` | Yang et al. (2019) relative decoding times (digitized) | Three measured anchors: 5.35 / 6.7 / 8.02 codons/s |

The `v2_freqweighted` variants rescale per-codon times so the **codon-usage-weighted** mean over the organism's transcriptome hits the target elongation rate, rather than an unweighted mean — use them when genome-wide average speed matters more than raw per-codon ratios. Keep the thermostat consistent with the table's temperature: `ref_t` defaults to 310 K to match the *E. coli* table, so switch it if your table was derived at a different temperature.

```ini
pdb_file    = my_protein.pdb
mrna        = my_protein_mrna.txt
codon_times = assets/csp/codon_dwell_times/ecoli/ecoli_codon_dwell_times_310K.txt
```

Sources: [codon_dwell_times.md](docs/usage/codon_dwell_times.md#L10-L53), [codon_dwell_times.md](docs/usage/codon_dwell_times.md#L55-L68), [kinetics.py](topo/csp/kinetics.py#L102-L141)

## The 3-Stage Elongation Cycle

For nascent length `L`, the codon's total dwell time is partitioned into **peptidyl transfer** (stage 1), **translocation** (stage 2), and **tRNA binding / waiting** (stage 3 = the remainder). Each stage's dwell is drawn from an **exponential** distribution about its stage mean — O'Brien's first-passage-time sampling, justified by the physics that a single rate-limiting molecular event has an exponentially distributed waiting time. The protocol maps the three stages onto three consecutive `run_length` calls with distinct restraint geometry:

| Stage | Biology | Restraint target | Mean dwell (seconds) |
|---|---|---|---|
| 1 | Peptidyl transfer / A-site delivery | A-anchor (P-anchor on cold start; new residue placed) | `time_stage_1` (fixed) |
| 2 | Translocation begins | A-anchor; continues stage 1 | `time_stage_2` + max(0, `real[L-1]` − `intrinsic[L-1]`) |
| 3 | Translocation to P-site / wait | P-anchor; continues stage 2 | `intrinsic[L]` − `time_stage_1` − `time_stage_2` |

Two guards protect the formulas. Stage 2's traffic correction is applied **only when positive** — v6's defense against a negative correction arising from sampling noise. Stage 3's remainder is floored to `1e-9` s when a fast codon would make it non-positive (i.e. the fixed stage means already exceed the codon's budget). Sampling itself (`sample_fpt` → `rng.expovariate(1/mean)`) floors non-positive means to `1e-12` s for well-definedness.

**Indexing convention** (mirroring O'Brien v6 exactly): the codon/mFPT lists are **0-indexed**, while `L` is the **1-indexed** nascent length — stage 2 reads `real[L-1]`/`intrinsic[L-1]`, stage 3's budget is `intrinsic[L]` (the *next* codon in list order). The mRNA is truncated at and including the first stop codon (`UAA`/`UAG`/`UGA`) and must carry `N+1` codons (one per residue plus the terminator), which guarantees `intrinsic[L]` is always in range for `L = 1..N`. Per-residue the logged total dwell is `t_total = intrinsic[L]`, and the displayed codon is `codons[L-1]`.

```mermaid
flowchart LR
    subgraph CYC["Residue L: 3 sampled stages"]
        S1["Stage 1<br/>peptidyl transfer<br/>A-site hold"] --> S2["Stage 2<br/>translocation begins<br/>A-site hold"]
        S2 --> S3["Stage 3<br/>P-site translocation / wait<br/>traj_final.pdb"]
    end
    S3 -->|"final coords seed next segment"| NEXT["Residue L+1: stage 1"]
    S3 --> DONE["progress.log DONE<br/>commit point"]
```

Sources: [kinetics.py](topo/csp/kinetics.py#L328-L411), [kinetics.py](topo/csp/kinetics.py#L27-L31), [kinetics.py](topo/csp/kinetics.py#L144-L186), [protocol.py](topo/csp/protocol.py#L21-L38), [protocol.py](topo/csp/protocol.py#L254-L257)

## From Seconds to Integration Steps

The bridge from biology to MD is `seconds_to_steps`, O'Brien's two-step conversion: first compress in-vivo seconds into in-silico nanoseconds via `t_sim_ns = t_s × 1e9 / scale_factor`, then divide by the timestep (`dt_ns = dt_ps × 1e-3`) and truncate to an integer. A larger `scale_factor` therefore yields fewer steps — a faster run — for the same physical dwell time. Units are strict throughout: times are seconds until this conversion, the timestep is picoseconds, `scale_factor` is dimensionless.

`stage_steps` composes sampling and conversion and applies the **test clamps**: `max_steps_per_stage` caps each stage (the tutorials use a small cap so a residue runs ~2000 steps total instead of production ~10⁵–10⁶), and `min_steps_per_stage` floors it (default 1) so every stage does at least a little MD. `None` means uncapped — production behavior. Critically, the clamps limit **MD steps only**; the sampled dwell times in seconds are returned unclamped so the schedule log always records the true kinetic draw.

The runner prints an up-front cost report before synthesizing: total planned MD steps (schedule + stall + ejection phases) with a wall-time estimate, plus a loud banner when the test clamp is active so production runs aren't accidentally capped. Per residue, one concise aligned line shows `L`, codon, dwell and the `s1/s2/s3` split; set `TOPO_CSP_VERBOSE=1` for full per-stage banners.

Sources: [kinetics.py](topo/csp/kinetics.py#L414-L492), [protocol.py](topo/csp/protocol.py#L273-L290), [protocol.py](topo/csp/protocol.py#L293-L301)

## Schedule Determinism & Resume

The kinetic schedule is treated as an **immutable plan**. On a fresh start, the PTC restraint geometry is solved once, then the entire per-residue schedule is drawn from a single seeded RNG (`random.Random(params.random_seed)`) in one pass over `L = L0..L_max`, and both the schedule rows and the PTC header are persisted to `dwell_times.dat`. On resume, the schedule is re-read verbatim — **no RNG, no re-solving** — so an interrupted run continues with a kinetic schedule and restraint geometry identical to the uninterrupted run. This is what makes `resume = auto/yes` bit-reproducible at the schedule level.

Each residue's per-stage outputs land in one shared `L_<L>/` directory (`traj_s{1,2,3}.dcd`, one folded `traj_runinfo.log`, a single `traj_final.pdb`). Stage 3's final structure is the persisted one — it seeds residue `L+1` and is the resume target. The `progress.log` `DONE` line is the crash-safe commit point: a residue marked `RUNNING` when a run dies is dropped and re-run from its predecessor's final coordinates. The full resume file formats and recovery flow are covered in [Synthesis Resume & Movie Tools](24-synthesis-resume-and-movie-tools).

After the last residue, two extra phases consume fixed step counts rather than kinetic draws: a **stall** (restraint ON, held at the PTC) and an **ejection** (restraint OFF free run) — both are their own progress units and are skipped if already completed on resume.

Sources: [protocol.py](topo/csp/protocol.py#L195-L233), [protocol.py](topo/csp/protocol.py#L235-L262), [protocol.py](topo/csp/protocol.py#L319-L362), [protocol.py](topo/csp/protocol.py#L368-L438)

## The Deferred Ribosome-Traffic Correction

An optional per-codon **ribosome-traffic** correction exists in the code but is **off by default and deferred** — not exposed in example configs (tracked in `review/TODO.md`, §B). When enabled, TOPO calls O'Brien's compiled `ribosome_traffic` binary (`binary <mrna> <codon_time_table> <initiation_rate>`), which models upstream-queue effects and prints one traffic-corrected mFPT per codon; those values replace the `real` list used for stage 2's correction term. The `initiation_rate` (1/s) sets how densely ribosomes load the transcript.

The integration is deliberately fault-tolerant: if the binary is missing from `PATH`, fails to execute (missing shared libraries, bad args), or produces no numeric output, the runner prints a diagnostic and **falls back to `real == intrinsic`** rather than taking the synthesis down. Length is still validated when the binary does respond — a short traffic output raises like a short mRNA would.

Sources: [kinetics.py](topo/csp/kinetics.py#L256-L322), [kinetics.py](topo/csp/kinetics.py#L570-L580), [kinetics.py](topo/csp/kinetics.py#L22-L25)

## Synonymous-Codon mRNAs: `fastest` / `slowest` / `median`

Because the mRNA is only a *timing* input (structure comes from the PDB), TOPO can auto-build a synthetic mRNA that encodes your protein with, per residue, the **fastest**-, **slowest**- or **median**-dwell-time synonymous codon from the chosen table — the extremes of the codon-optimization axis, or a neutral middle reference. Set `mrna = fastest|slowest|median` in the INI and the runner performs a one-shot preparation: it reads the amino-acid sequence from the PDB, picks codons from the table's third column, writes `mrna_<mode>.txt` next to the PDB, and hands that file to the normal per-codon path.

Robustness details worth knowing: if a table lacks the amino-acid column, the standard genetic code is used as fallback; non-standard residue names (HIS protonation states across force fields, `MSE`, `SEC`, …) are normalized to standard amino acids; and the mode is rejected with an actionable error if combined with a uniform numeric `codon_times` (synonymous selection needs per-codon *differences*) or if no table path is given. The reserved keywords mean a real mRNA file must not be named `fastest`/`slowest`/`median`. You can also pre-generate standalone:

```bash
topo-make-mrna --pdb my_protein.pdb \
    --codon-times assets/csp/codon_dwell_times/yeast/yeast_codon_dwell_times_OBrien.txt \
    --mode slowest
```

Sources: [synth_mrna.py](topo/csp/synth_mrna.py#L1-L96), [protocol.py](topo/csp/protocol.py#L653-L670), [codon_dwell_times.md](docs/usage/codon_dwell_times.md#L70-L85)

## Timing Invariant Under the Stability Guard

The kinetics feed raw step counts into a 15 fs-timestep integration with flexible (unconstrained) bonds. For a few configurations — when a newly formed native contact introduces a stiff Gō well — that timestep diverges (potential energy → ~10¹³ kJ/mol). Rather than adopting rigid constraints, the per-length MD machinery detects the divergence (|PotE| > 10⁹ kJ/mol limit) and re-runs the stage with a **halved timestep and proportionally more steps**.

> [!TIP]
> The dt-halving retry preserves the physical in-vivo dwell time **exactly** (`dwell = n_steps × dt`), so the kinetic schedule drawn by `kinetics.py` remains the ground truth regardless of how many re-integration attempts a stage needs. Up to 6 halvings (`dt → dt/2^k`) are tried.

Sources: [core.py](topo/csp/core.py#L91-L105)

## Kinetic Configuration Keys Reference

All keys live in the `[OPTIONS]` section of `csp.ini` (parsed by `read_csp_config`); the schedule is printed at startup showing timing mode, `scale_factor`, `dt`, and stage means. Defaults for the MD-side keys follow the shared `RunParams`; here we list verified semantics.

| Key | Role | Notes |
|---|---|---|
| `codon_times` | Timing mode selector | Positive number → uniform seconds; any other string → table path; bare-number filenames are impossible |
| `mrna` | mRNA source | Path, or `fastest`/`slowest`/`median` for synonymous auto-prep |
| `dt` | Timestep (ps) feeding `seconds_to_steps` | 15 fs (0.015 ps) per the stability-guard notes |
| `time_stage_1` | Fixed peptidyl-transfer mean (s) | Stage-1 mean |
| `time_stage_2` | Fixed translocation mean (s) | Stage-2 base, before traffic correction |
| `scale_factor` | In-vivo s → in-silico ns compression | Dimensionless; larger = fewer steps |
| `random_seed` | Seed for the schedule RNG | Draw-once; persisted via `dwell_times.dat` |
| `max_steps_per_stage` | Test clamp (upper) | `None`/unset = uncapped production |
| `min_steps_per_stage` | Floor per stage | Default 1 |
| `ribosome_traffic` | Enable external traffic correction | Off by default (deferred feature) |
| `initiation_rate` | Ribosome loading rate (1/s) | Passed to the traffic binary |

Sources: [protocol.py](topo/csp/protocol.py#L273-L289), [protocol.py](topo/csp/protocol.py#L643-L700), [kinetics.py](topo/csp/kinetics.py#L473-L476), [core.py](topo/csp/core.py#L92-L93)

## Where to Go Next

The kinetics documented here are the shared timing layer for both synthesis runners. To see the stages executed against the explicit coarse-grained ribosome (anchors, PTC targets, tether geometry), continue to [Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner); for the analytic-cylinder variant that reuses the same timing core with a simplified confinement model, see [Analytic Tunnel Runner](22-analytic-tunnel-runner). For ribosome structure preparation and the full codon-table pipeline (including the `topo-make-mrna` workflow), read [Ribosome Prep & Codon Tables](23-ribosome-prep-and-codon-tables), and for the `dwell_times.dat` format, `progress.log` recovery, and movie generation over per-stage trajectories, see [Synthesis Resume & Movie Tools](24-synthesis-resume-and-movie-tools). The broader context — why per-codon timing matters for co-translational folding — is developed in [Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models).
