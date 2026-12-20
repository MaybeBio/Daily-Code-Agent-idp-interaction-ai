

The co-translational synthesis workflow consumes two preparation asset families: **coarse-grained ribosome structures** (rigid, oriented, truncated large subunits) and **codon dwell-time tables** (per-codon translation times that also drive synthetic mRNA construction). This page documents what ships in the repository, the scripted pipeline that builds it, and the preparation step that turns a protein PDB plus a dwell-time table into a codon-resolved mRNA input. Engine-side consumption is covered by [Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner), [Analytic Tunnel Runner](22-analytic-tunnel-runner), and [Codon Kinetics & Timing](20-codon-kinetics-and-timing).

Sources: [ribosome_preparation.md](docs/usage/ribosome_preparation.md#L1-L8), [synth_mrna.py](topo/csp/synth_mrna.py#L1-L17)

## Preparation Assets at a Glance

Both asset families live under `assets/csp/` and are strictly **preparation** — a one-shot step that produces files consumed later by the `topo.csp` engine. The ribosome is only a timing-and-geometry scaffold for the explicit runner; the cylinder runner needs none of it. The mRNA is only a *timing* input: the protein structure always comes from the PDB, never from translation of the mRNA sequence.

```mermaid
flowchart TD
    subgraph prep["Preparation assets (this page)"]
        R["ribosome *_cg_trunc.pdb<br/>rigid CG large subunit"]
        T["codon dwell-time table<br/>codon / time_s / amino acid"]
        M["mRNA file<br/>one codon per residue"]
    end
    subgraph engine["topo.csp synthesis engine"]
        K["codon kinetics<br/>elongation timing"]
        RUN["synthesis run<br/>synth_out/"]
    end
    T --> M
    T --> K
    M --> RUN
    R --> RUN
```

Sources: [synth_mrna.py](topo/csp/synth_mrna.py#L1-L17), [ribosome_preparation.md](docs/usage/ribosome_preparation.md#L1-L8)

## The TOPO Tunnel Frame

Every shipped ribosome is oriented in a canonical coordinate system: the **peptidyl-transferase center (PTC) at the origin**, the **exit tunnel along +x**, and the **tRNA tails along +y**. The tunnel axis *is* the X-axis, so the radial distance from any bead to the tunnel is simply `d = sqrt(y² + z²)`. This convention is what makes the truncation geometry below expressible in a few inequalities, and it is enforced by a verified rigid transform during preparation (next sections) rather than trusted by convention.

Sources: [ribosome_preparation.md](docs/usage/ribosome_preparation.md#L9-L10), [fix_orient.py](assets/csp/prepare_ribosome/fix_orient.py#L5-L14), [truncate_ribosome.py](assets/csp/prepare_ribosome/truncate_ribosome.py#L14-L20)

## Ready-Made Reference Ribosomes

The bundle ships two files per organism under `assets/csp/prepare_ribosome/structures/<organism>/`: `*_model_cg.pdb` (the **full** oriented CG large subunit — the re-truncation master) and `*_model_cg_trunc.pdb` (the **default** exit-tunnel crop, ready to run). Both carry the TOPO segID convention (`23S`/`25S`/`26S`/`28S`, `5.8S`, `5S` for rRNAs; `L#` for proteins; `PtR`/`AtR` for the P-/A-site tRNAs) and have the tRNA 3′ acceptor renumbered to residue 76.

| Organism | Large subunit (PDB) | A-site tRNA | PTC landmark | Exit landmark (uL24) | Full CG beads | Trunc beads |
|----------|--------------------|-------------|--------------|----------------------|--------------:|------------:|
| *E. coli* | 50S / 4V9D (3.0 Å) | graft 5JTE | `23S:2602:N6` | `L24:51:N` | 14 662 | 4 575 |
| *S. cerevisiae* | 60S / 6Q8Y (3.1 Å) | graft 8G61 (cross-species) | `25S:2971:N6` | `L26:91:N` | 18 970 | 5 199 |
| *N. crassa* | 60S / 7R81 (2.7 Å) | native (auth `t1`) | `26S:2931:N6` | `L26:91:N` | 18 978 | 5 578 |
| *H. sapiens* | 60S / 8G61 (2.94 Å) | native (chain `At`) | `28S:4548:N6` | `L26:93:N` (RPL26) | 21 244 | 5 795 |

Per-organism provenance (chain→segID maps, landmark confirmation, grafts) ships as `PROVENANCE.md` next to each structure; the catalog is `MANIFEST.md`. Documented caveats you should cite: the yeast A-site tRNA is a cross-species graft from the human 8G61 decoding complex; eukaryotic exit landmarks are homology-assigned to RPL26's vestibule loop (±2 residues — orientation is insensitive at <3°); *N. crassa* keeps its native A/P tRNAs but drops the bound nascent peptide; the human P-site tRNA is a 77-nt tRNA renumbered so its acceptor sits at 76. The *E. coli* bundle reproduces the hand-built reference bit-exactly (oriented best-fit RMSD 0.16 Å).

Sources: [MANIFEST.md](assets/csp/prepare_ribosome/MANIFEST.md#L19-L44), [README.md](assets/csp/prepare_ribosome/README.md#L12-L20), [ribosome_preparation.md](docs/usage/ribosome_preparation.md#L12-L41)

> [!TIP]
> The tRNA 3′ acceptor is renumbered to **residue 76** in every shipped model because the CSP engine looks the anchor up as `PtR`/`AtR : 76 : R/P/BR2`. If you prepare your own ribosome, preserve this convention (or the `last`-acceptor landmark syntax, which `gen_subunit` reconciles to 76) or the engine will fail to find the peptide-exit anchor.

## The Five-Stage Preparation Pipeline

Building a new organism from a raw PDB deposition is a five-stage pipeline: **acquire → gen → orient → coarse-grain → truncate**, driven by a single command (`run.py -c configs/<organism>.ini`). All stage scripts live in the bundle; intermediates are written to git-ignored `./out/`, and the curated `structures/` copies are refreshed from `out/<organism>/` after a successful run.

```mermaid
flowchart LR
    A["Stage 1 acquire<br/>fetch_cifs.sh<br/>raw CIF"] --> B["Stage 2 gen<br/>gen_subunit.py<br/>all-atom subunit + tRNAs"]
    B --> C["Stage 3 orient<br/>fix_orient.py<br/>PTC to origin, tunnel +x"]
    C --> D["Stage 4 coarse-grain<br/>cg_ribosome.py<br/>C-alpha and P/R/BR beads"]
    D --> E["Stage 5 truncate<br/>truncate_ribosome.py<br/>exit-tunnel crop"]
```

| Stage | Script | Input → Output |
|-------|--------|----------------|
| 1 acquire | `fetch_cifs.sh` | PDB depositions → `raw/<org>/*.cif` (git-ignored) |
| 2 gen | `gen_subunit.py` | CIFs → `*_model.pdb` (large subunit + A/P tRNAs, TOPO segIDs) |
| 3 orient | `fix_orient.py` | `*_model.pdb` → `*_oriented.pdb` (tunnel frame) |
| 4 coarse-grain | `cg_ribosome.py` | all-atom → `*_cg.pdb` (protein→Cα; RNA→P/R/BR beads) |
| 5 truncate | `truncate_ribosome.py` | `*_cg.pdb` → `*_cg_trunc.pdb` (cylinder + exit cap) |

Regeneration requires `gemmi` in addition to `topo`. The two shipped deliverables per organism are curated copies of the stage-4/5 outputs, so re-running the pipeline never silently overwrites the repository assets.

Sources: [RUNBOOK.md](assets/csp/prepare_ribosome/RUNBOOK.md#L10-L17), [run.py](assets/csp/prepare_ribosome/run.py#L5-L44), [README.md](assets/csp/prepare_ribosome/README.md#L43-L63)

## Orientation: Four Landmarks, One Rigid Transform

Stage 3 applies a single rigid-body transform (proper rotation only — `det(R) = +1` and `R^T R = I` are checked, and the post-transform landmark positions are asserted before writing anything). The transform is defined by four landmarks read from the `[orient]` section of the organism config:

1. **Translate** the PTC adenine landmark (`P_PTC`, e.g. `28S:4548:N6`) to the origin.
2. **Rotate** so the tunnel vector `P_exit − P_PTC` (the uL24-homolog backbone `N`, e.g. `L26:93:N`) lies along **+x**.
3. **Rotate about the fixed x-axis** so the tRNA-tail vector (the P-minus-A 3′-acceptor ribose centroids) points along **+y**; z follows from right-handedness.

A landmark is either `segid:resid:atom` (single atom) or `segid:resid:ribose` — the centroid of `C1'…C5'`, deliberately the same atom set that defines the CG `R` bead, so landmark and bead agree. `resid` may be the literal `last`, making the tail landmark numbering-robust. Note that uL24 is the universal name and the eukaryotic homolog is **RPL26** (segID `L26`) — a different protein from eL24.

Sources: [fix_orient.py](assets/csp/prepare_ribosome/fix_orient.py#L5-L43), [RUNBOOK.md](assets/csp/prepare_ribosome/RUNBOOK.md#L33-L51), [configs/human.ini](assets/csp/prepare_ribosome/configs/human.ini#L147-L158)

## Truncation: an Exact Crop of the Exit Tunnel

The default crop removes the bulk of the ribosome while staying **exact for the nascent-chain dynamics**: the ribosome is rigid (mass-0) and non-bonded interactions cut off at 2 nm, so beads far from any reachable nascent-chain position exert no force and can be deleted without approximation. This mirrors the O'Brien-lab procedure. The keep rule is decided **per residue** — a residue is kept whole if *any* of its beads qualifies, so P/R/BR units stay intact:

1. **Tunnel cylinder**: `d ≤ r_cyl` and `x_lo ≤ x ≤ x_exit`;
2. **Exit half-space**: `x ≥ x_exit` (kept regardless of radial distance);
3. **Force-kept segIDs**: any residue whose segID is listed in `--keep-segids` (e.g. the tRNAs `PtR,AtR`).

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `--r-cyl` | 30 Å | radial cutoff from the tunnel axis (X-axis) |
| `--x-lo` | −8 Å | low-x bound of the cylinder (PTC side) |
| `--x-exit` | 58 Å | exit plane; all beads beyond are kept (follows O'Brien et al.) |
| `--keep-segids` | none | segIDs always kept whole (e.g. `PtR,AtR`) |

Because the shipped full CG is already oriented, you can re-crop with different criteria **without re-running the pipeline**:

```bash
python truncate_ribosome.py \
    -i structures/human/8g61_60S_model_cg.pdb -o my_human_trunc.pdb \
    --r-cyl 35 --x-lo -8 --x-exit 70 --keep-segids PtR,AtR
```

The tool writes the rule into `REMARK` header lines of the output, renumbers serials, inserts `TER` between chains, and prints per-segID kept/total statistics for verification. One related asset: the **flexible exit-tunnel loop** (`ribo_free_mask` key) frees a portion of the uL24-family protein as a structure-based Gō loop, which requires an **all-atom** carved chain (`L24_atomistic.pdb` / `L26_atomistic.pdb` per organism) since the Cα-only CG truncation cannot supply STRIDE hydrogen bonds or heavy-atom contacts; carving and per-organism mask ranges are tabulated in `MANIFEST.md`.

Sources: [truncate_ribosome.py](assets/csp/prepare_ribosome/truncate_ribosome.py#L5-L28), [truncate_ribosome.py](assets/csp/prepare_ribosome/truncate_ribosome.py#L45-L96), [truncate_ribosome.py](assets/csp/prepare_ribosome/truncate_ribosome.py#L170-L182), [README.md](assets/csp/prepare_ribosome/README.md#L46-L58), [MANIFEST.md](assets/csp/prepare_ribosome/MANIFEST.md#L45-L80)

> [!TIP]
> Truncation is a *lossless* optimization only because of two coupled invariants — ribosome rigidity and the 2 nm non-bonded cutoff. If you modify the engine to make ribosome beads mobile, a deeper crop is no longer exact; keep the default `r_cyl 30 / x_lo −8 / x_exit 58` window unless you re-derive the reachable region.

## Adding a New Organism

Adding an organism is a four-step recipe, with one hard rule: **landmarks must be verified, not guessed** — rRNA/protein numbering differs between organisms. The bundle provides homology-based verification helpers (`helpers/scan_landmarks.py` superposes the P-site tRNA acceptor arm onto the validated *E. coli* oriented frame; `verify_landmarks.py` confirms the resulting PTC/exit picks) and a VMD script (`helpers/view_trunc.tcl`) to eyeball the X-axis alignment.

1. **Fetch** the CIF(s): add the accession to `fetch_cifs.sh` and run it.
2. **Write the config**: for a eukaryote, `python make_euk_config.py <org>` auto-selects the 60S rRNAs and proteins (by proximity to the large rRNA) plus the tRNAs; for a bacterium, hand-write the `[mol:*]` chain→segID map following `configs/ecoli.ini`.
3. **Verify landmarks** by structural homology with the helper scripts.
4. **Run** `python run.py -c configs/<org>.ini` and refresh `structures/<org>/`.

The config has three sections: `[assembly]` (tag, main CIF, tRNA segIDs), one `[mol:<segid>]` block per molecule mapping an author chain to a TOPO segID, and `[orient]` (output path plus the four landmarks). The human config illustrates the shape — `[assembly]` declares `tag = 8g61_60S` and `trna_segids = PtR,AtR`, while `[orient]` pins `ptc = 28S:4548:N6`, `exit = L26:93:N`, and ribose-centroid tail landmarks:

```ini
[assembly]
tag = 8g61_60S
main_cif = ../raw/human/8g61.cif
trna_segids = PtR,AtR

[orient]
ptc    = 28S:4548:N6
exit   = L26:93:N
a_site = AtR:last:ribose
p_site = PtR:last:ribose
```

Sources: [RUNBOOK.md](assets/csp/prepare_ribosome/RUNBOOK.md#L53-L80), [ribosome_preparation.md](docs/usage/ribosome_preparation.md#L64-L90), [configs/human.ini](assets/csp/prepare_ribosome/configs/human.ini#L5-L11)

## Codon Dwell-Time Tables

Dwell-time tables live under `assets/csp/codon_dwell_times/<organism>/` and provide the codon → mean-translation-time mapping (in seconds) plus, in column 3, the codon's amino acid. The format is one row per codon — `CODON<TAB>TIME_SECONDS<TAB>AMINO_ACID` — with `#` comments, 61 sense codons plus 3 stops (`UAA`/`UAG`/`UGA`), and an RNA alphabet: the parser upper-cases and converts `T → U` on read. If a row omits the amino-acid column, the standard genetic code embedded in `synth_mrna.py` fills it in as a fallback; unparsable rows, unknown codons, or empty tables raise `ValueError`.

| Organism | File | Method / anchor | Mean s/codon |
|----------|------|-----------------|--------------|
| *E. coli* | `ecoli_codon_dwell_times_310K.txt` | Fluitt, Pienaar & Viljoen 2007 chemical kinetics, redistributed with O'Brien's `continuous_synthesis_v6` | ~0.068 (≈15 aa/s) |
| *S. cerevisiae* | `yeast_codon_dwell_times.txt` | Gardin et al. 2014 RRT (frequency-weighted), anchored at R = 9.3 codons/s | ~0.108 |
| *S. cerevisiae* | `yeast_codon_dwell_times_OBrien.txt` (+ `_rescaled_9.3`) | Sharma/O'Brien chemical-kinetic model (absolute) | ~0.233 |
| *N. crassa* | `ncrassa_codon_dwell_times_R5.35_low / R6.7_mid / R8.02_high.txt` (+ `_v2_freqweighted` variants) | ribosome-profiling derived, three growth rates | — |
| *H. sapiens* | `human_codon_dwell_times.txt` (+ `_v2_freqweighted`) | — | — |

Two facts about provenance matter when choosing a table. First, the *E. coli* table is **protein-independent** and serves as the default codon-time table when a CSP `.ini` supplies no `trans_times`; each entry is the *mean total per-codon elongation-cycle* first-passage time — dominated by aminoacyl-tRNA decoding/selection — not merely the decoding step. Second, the two yeast tables differ ~2× in absolute scale because they encode different rate assumptions (9.3 vs ~4.3 codons/s); both are internally consistent, and the O'Brien table is the pipeline-native one (same chemical-kinetic framework as the default *E. coli* table). The per-organism `*_dwell_time_methods.md` files document sources and conversion arithmetic.

Sources: [ecoli_codon_dwell_times_310K.txt](assets/csp/codon_dwell_times/ecoli/ecoli_codon_dwell_times_310K.txt#L1-L19), [Yeast_dwell_time_methods.md](assets/csp/codon_dwell_times/yeast/Yeast_dwell_time_methods.md#L3-L12), [synth_mrna.py](topo/csp/synth_mrna.py#L63-L96)

## Synthetic mRNA: the Codon-Optimization Axis

Because the mRNA is only a timing input, `topo.csp.synth_mrna` provides a one-shot preparation command (`topo-make-mrna`) that encodes a target protein with, for every residue, the **fastest**, **slowest**, or **median**-dwell-time synonymous codon for that amino acid — spanning the synonymous-mutation (codon-optimization) axis while holding the protein sequence fixed, with `median` as a neutral non-extreme reference.

| Mode | Codon chosen per amino acid | Intent |
|------|----------------------------|--------|
| `fastest` | smallest dwell time among synonymous codons | codon-optimized endpoint |
| `slowest` | largest dwell time among synonymous codons | codon-deoptimized endpoint |
| `median` | lower median — for even codon counts, the faster of the two central entries, index `(n−1)//2` of the time-sorted list | neutral reference |

Selection is fully **deterministic**: codons are sorted by `(time, codon string)`, so ties always break on the codon itself. The reader also normalizes non-standard residue names to standard amino acids — HIS protonation/tautomer variants across force fields (`HSD/HSE/HSP`, `HID/HIE/HIP`, `HISD/HISE/HISH`, …), selenomethionine `MSE→MET`, and disulfide/protonation forms `CYX/CYM→CYS`, `GLH→GLU`, `ASH→ASP`, `LYN→LYS` — so real force-field PDBs map cleanly onto codons; a genuinely non-standard residue raises an error rather than silently corrupting the sequence.

```mermaid
flowchart TD
    P["protein PDB<br/>source of AA sequence"] --> S["read_protein_sequence<br/>one AA per residue"]
    T["dwell-time table<br/>codon / time / amino acid"] --> C["read_codon_table<br/>codon to time, aa"]
    S --> B["build_synthetic_codons<br/>pick codon per residue + STOP"]
    C --> B
    B --> W["write_synthetic_mrna<br/>mrna_mode.txt, 60-column wrap"]
```

A terminating stop codon is generated in the same mode as the body codons; the builder errors if the table lacks any stop codon or if a residue's amino acid has no codon in the table. The output file (`mrna_<mode>.txt`, written next to the PDB by default) carries a self-documenting header (mode, source PDB, table path, codon/residue counts) and the raw-nucleotide sequence wrapped at 60 characters:

```bash
topo-make-mrna --pdb my_protein.pdb \
    --codon-times assets/csp/codon_dwell_times/ecoli/ecoli_codon_dwell_times_310K.txt \
    --mode fastest
```

Sources: [synth_mrna.py](topo/csp/synth_mrna.py#L20-L59), [synth_mrna.py](topo/csp/synth_mrna.py#L135-L188), [synth_mrna.py](topo/csp/synth_mrna.py#L191-L258)

## Wiring the Assets into a Run

Both assets enter a CSP control file as plain paths: the `ribosome` key points at a truncated structure and the mRNA/timing files sit next to the protein PDB — exactly the layout of the Tutorial B.2 systems, where `ribosome_trunc.pdb`, `*_mrna.txt`, and `trans_times.txt` appear as first-class inputs alongside the PDB and domain definition. Once preparation is done, the engine handles loading (`topo.csp.ribosome.load_ribosome`), codon-resolved kinetics, and ejection; post-run tooling (resume, movie stitching) is covered in [Synthesis Resume & Movie Tools](24-synthesis-resume-and-movie-tools).

![Synthesis on the coarse-grained ribosome](https://github.com/vuqv/topo/blob/main/tutorials/B2_ribosome_synthesis/4c5c/img/process.gif?raw=true)

*The 4c5c validation case from Tutorial B.2: the nascent chain grows through the truncated CG ribosome built by the pipeline above, N-terminal residues folding while the C-terminus is still inside.*

```ini
# csp.ini
pdb_file   = my_protein.pdb
ribosome   = assets/csp/prepare_ribosome/structures/human/8g61_60S_model_cg_trunc.pdb
domain_def = my_protein.yaml
```

Sources: [ribosome_preparation.md](docs/usage/ribosome_preparation.md#L42-L50), [README.md](tutorials/B2_ribosome_synthesis/README.md#L42-L50)

## Reading Progression

Preparation is the tail of the synthesis track. Sensible next steps from here: [Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models) for the two runner paradigms, [Codon Kinetics & Timing](20-codon-kinetics-and-timing) for how dwell times drive elongation, then the runner pages — [Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner) and [Analytic Tunnel Runner](22-analytic-tunnel-runner) — and finally [Synthesis Resume & Movie Tools](24-synthesis-resume-and-movie-tools). For hands-on practice, Tutorial B.2 applies every asset on this page end-to-end.