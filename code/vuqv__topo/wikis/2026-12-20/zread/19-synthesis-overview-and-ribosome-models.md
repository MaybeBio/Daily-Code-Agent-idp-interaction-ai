

TOPO can grow a protein **vectorially, N-terminus first**, out of a ribosome while the nascent chain folds *as it emerges* — reproducing co-translational folding under codon-resolved kinetics. This page is the map of the synthesis subsystem: the biology being modelled, the layered architecture of the `topo.csp` package, and the **two ribosome models** that differ only in how the exit tunnel is represented. Runner mechanics, kinetics internals, and preparation pipelines are covered by their own dedicated pages and are linked throughout.

Sources: [synthesis_overview.md](docs/usage/synthesis_overview.md#L1-L9), [__init__.py](topo/csp/__init__.py#L1-L11)

## The Biology Being Modelled

A ribosome synthesizes a protein one residue at a time, N→C, threading the growing ("nascent") chain out through the ~80 Å exit tunnel, where it begins to fold **before the full sequence exists**. How long the ribosome dwells on each codon sets how much time each segment has to sample conformations before the next residue arrives; slow (rare) codons act as **translational pauses** that can change folding outcomes. Each residue is added through one *elongation cycle*: (1) codon-dependent aminoacyl-tRNA decoding at the A site (usually rate-limiting), (2) peptidyl transfer at the peptidyl-transferase centre (PTC), (3) translocation (A→P→E). TOPO times each residue from its mRNA codon and, in the explicit model, splits the cycle into these three sub-stages.

Sources: [synthesis_overview.md](docs/usage/synthesis_overview.md#L11-L21), [protocol.py](topo/csp/protocol.py#L6-L11)

## Subsystem Architecture: One Core, Two Runners

The synthesis subsystem lives entirely in `topo.csp` and follows a strict three-layer design. The bottom layer is a pair of **shared libraries with no CLI**: `topo.csp.core` holds the per-length/per-stage MD building blocks (`run_length`, build-once contact subsets, coordinate seeding, a per-stage stability guard), and `topo.csp.kinetics` is a pure, OpenMM-free timing core that answers one question per residue — *how many integration steps does each elongation sub-stage run for?* On top sit two interchangeable **runners** that implement the outer loop: `topo.csp.protocol` (the `topo-csp` CLI, explicit ribosome, three MD sub-stages per residue) and `topo.csp.cylinder` (the `topo-cylinder` CLI, analytic tunnel, one MD segment per residue). The explicit model additionally draws its ribosome scenery from `topo.csp.ribosome`, which both runners wire through the shared core before delegating all simulation plumbing to `topo.engine`.

```mermaid
graph TB
    subgraph inputs["Inputs"]
        PDB["protein PDB + domain.yaml<br/>(contact nscale)"]
        RIBO["ribosome_trunc.pdb<br/>(4 organisms bundled)"]
        MRNA["mRNA + codon dwell table<br/>or fastest/slowest/median"]
    end

    subgraph runners["Runners — the outer loops"]
        CSP["topo.csp.protocol — topo-csp<br/>3 MD sub-stages / residue"]
        CYL["topo.csp.cylinder — topo-cylinder<br/>1 MD segment / residue"]
    end

    subgraph shared["Shared synthesis core (topo.csp)"]
        KIN["kinetics.py<br/>codon → dwell time → steps"]
        CORE["core.py<br/>run_length · build-once contacts<br/>seeding · stability guard"]
        RIB["ribosome.py<br/>rigid scenery · EV · electrostatics<br/>tRNA tether · tunnel wall"]
    end

    ENG["topo.engine<br/>build / minimize / run / finalize"]

    MRNA --> KIN
    KIN --> CSP
    KIN --> CYL
    PDB --> CORE
    RIBO --> RIB
    RIB --> CORE
    CSP --> CORE
    CYL --> CORE
    CORE --> ENG
```

Reading the diagram: the timing path (green input → `kinetics.py` → runners) and the MD path (PDB → `core.py` → `topo.engine`) are fully independent, which is exactly what makes the two ribosome models possible — the cylinder runner reuses the unchanged per-length MD machinery and swaps **only the confinement** (analytic tunnel instead of ribosome beads) and the segment structure (one segment instead of three). Both runners also share the resume machinery (`topo.c.resume`... precisely `topo.csp.resume`) and write identical output layouts, so interruption recovery works the same way for both.

> [!TIP]
> `topo.csp.core` is deliberately a *library*, not a runner — it exposes no CLI. Both runners add **only** their kinetic loop and confinement model; all MD is delegated to `run_length`. This means the two models are guaranteed to share identical force-field handling, contact subsets, seeding, and output conventions, because they literally call the same functions.

Sources: [core.py](topo/csp/core.py#L1-L28), [kinetics.py](topo/csp/kinetics.py#L1-L11), [protocol.py](topo/csp/protocol.py#L14-L22), [cylinder.py](topo/csp/cylinder.py#L4-L29), [__init__.py](topo/csp/__init__.py#L12-L41)

## Model 1 — The Explicit Coarse-Grained Ribosome

The explicit model represents the exit tunnel as a **real truncated, coarse-grained large ribosomal subunit** (~4,600 rigid beads) loaded from a prepared PDB (`ribosome_trunc.pdb`). The `topo.csp.ribosome` module appends these beads to the system as **rigid, mass-0 scenery** — frozen particles that are never integrated — and wires two ribosome↔nascent interactions: a 12-10-6 excluded-volume potential (`ε = 0.000132 kcal/mol`, O'Brien's sum combination rule) restricted to the `{nascent}×{ribosome}` group, and an extension of the existing Yukawa electrostatics force to include ribosome charges (rRNA phosphates −1e, charged residues ±1e). Because the ribosome is held rigid, **no intra-ribosome forces are ever computed**.

Sources: [ribosome.py](topo/csp/ribosome.py#L1-L33), [synthesis_overview.md](docs/usage/synthesis_overview.md#L24-L35)

On top of the wall interactions, the explicit model reproduces the elongation-cycle chemistry mechanically. The nascent chain's C-terminus is held at the PTC either by O'Brien's **tRNA tether** (a harmonic bond of 0.476 nm at 83680 kJ/mol/nm² plus orienting angles and an improper, with per-site A-/P-site resting geometry) or by a simpler **position restraint** to A/P anchor *points* — and the restraint target **switches A→A→P across the three sub-stages**, reproducing translocation. A one-sided **planar tunnel wall** keeps the nascent chain at x ≥ x₀ so it can only extrude forward toward the exit; the plane is auto-derived per structure from the PTC-optimized A/P target points. Each residue then runs as **three MD sub-stages** — peptidyl transfer / A-site delivery, translocation begins, and tRNA binding / waiting (the remainder of the codon dwell) — with stage 3's final structure seeding the next residue.

![Residue-by-residue synthesis of 4c5c on the explicit CG ribosome](https://github.com/vuqv/topo/blob/main/tutorials/B2_ribosome_synthesis/4c5c/img/process.gif?raw=true)

*The chain (coloured beads) grows through the coarse-grained ribosome (translucent grey); already-emerged N-terminal residues fold while the C-terminus is still being added inside.*

Sources: [ribosome.py](topo/csp/ribosome.py#L40-L54), [protocol.py](topo/csp/protocol.py#L31-L46), [core.py](topo/csp/core.py#L70-L74), [B2 README](tutorials/B2_ribosome_synthesis/README.md#L9-L18)

> [!TIP]
> The mass-0 scenery trick is what keeps the explicit model affordable: ribosome beads are never integrated, never involved in any distance constraint (the nascent chain uses flexible bonds), and are given a dummy `addParticle` entry so the L×L contact table never evaluates them. The ~4,600 extra beads therefore cost only the nascent×ribosome cross terms, not full particle dynamics.

## Model 2 — The Analytic Cylinder Tunnel

The cylinder model replaces every ribosome bead with a **pure boundary condition**: an analytic exit tunnel — a bore of radius *r* through an otherwise-infinite wall, with a closed PTC end — implemented as a single `CustomExternalForce` over the nascent beads (`add_tunnel_cylinder`). The force penalises the penetration depth into the solid region `S = {x < x_exit AND d > r} ∪ {x < x_lo}` via whichever face is nearer — a radial inward push at the bore wall (which keeps the in-tunnel segment extended) or a +x push at the exit face (so a cytosolic bead can only re-enter through the bore). The 90° inner corner at the tunnel mouth is rounded by a fillet of radius ρ so the potential is continuous — a deliberate numerical-stability choice for MD.

Sources: [cylinder.py](topo/csp/cylinder.py#L31-L88)

Because there are no ribosome beads, no tRNA tether, and no A/P translocation, **each residue is a single MD segment** whose length is simply the codon dwell time mapped to integration steps. The C-terminus is held on the tunnel axis at the PTC by a harmonic position restraint (the wall stiffness `TUNNEL_CYL_K = 8368 kJ/mol/nm²` matches the explicit model's tunnel wall). After `L_max`, the same runner releases the restraint for an **ejection** phase — and the analytic tunnel is deliberately *kept on* during the free run, so the finished protein can only leave via the exit, never off-axis through the wall.

![Cylinder-tunnel synthesis](https://github.com/vuqv/topo/blob/main/tutorials/B1_translation_cylinder/img/process.gif?raw=true)

Sources: [cylinder.py](topo/csp/cylinder.py#L318-L330), [cylinder.py](topo/csp/cylinder.py#L226-L232), [cylinder.py](topo/csp/cylinder.py#L160-L169)

## Side-by-Side: Choosing the Right Model

Both models grow the same structure-based (Gō-like) Cα nascent chain — see [Gō-like Energy Function](8-go-like-energy-function) — and use the identical codon kinetics; they differ **only in how the exit tunnel is represented**:

| Dimension | Explicit CG ribosome | Analytic cylinder |
|---|---|---|
| CLI | `topo-csp -f csp.ini` | `topo-cylinder -f cylinder.ini` |
| Module | `topo.csp.protocol` | `topo.csp.cylinder` |
| Tunnel | real truncated CG large subunit (~4,600 rigid beads) | analytic cylindrical bore through an infinite wall |
| Ribosome↔nascent physics | 12-10-6 excluded volume + Yukawa electrostatics | geometric confinement only |
| C-terminus control | tRNA tether or position restraint; **A→P switch** | harmonic restraint on the tunnel axis; no A/P sites |
| MD segments per residue | **3** (transfer / translocation / wait) | **1** |
| Needs a structure? | yes: `ribosome_trunc.pdb` | no |
| Post-synthesis phases | stall (hold at PTC) then ejection | ejection |
| Cost / robustness | heavier; realistic tunnel wall | fast; never jams |

**Which to use:** choose the **cylinder** for fast exploration of how *tunnel geometry + codon kinetics* shape folding, or when you have no ribosome structure — it is the simplest starting point. Choose the **explicit** model when tunnel-wall charge, tunnel shape (constriction site / vestibule), or translocation-coupled forces matter to your scientific question.

> [!TIP]
> The two models are comparable only in the *mean* per-residue dwell time — not in confinement chemistry. The cylinder omits ribosomal electrostatics and surface excluded volume and has a uniform straight bore; do not compare folding observables (folding order, Q-vs-length, Rg) across models without accounting for those missing terms.

Sources: [synthesis_overview.md](docs/usage/synthesis_overview.md#L24-L49), [cylinder.py](topo/csp/cylinder.py#L1-L29), [ribosome.py](topo/csp/ribosome.py#L86-L89), [topo/csp/README.md](topo/csp/README.md#L24-L32)

## The Shared Timing Layer

Both runners consume the same `topo.csp.kinetics` module: the mRNA is split into codons, a per-codon dwell-time table gives each residue an intrinsic mean first-passage time, each stage's dwell is drawn from an **exponential** distribution about its mean (first-passage-time sampling), and times are compressed to integration steps via `scale_factor` and the time step. The explicit protocol partitions each residue's total dwell into the three sub-stages (stage 3 = the remainder); the cylinder driver uses the same numbers un-split. If you set `mrna = fastest` / `slowest` / `median`, TOPO auto-builds a synonymous-codon mRNA — every residue encoded by its fastest/slowest/median-dwell codon per the chosen table — so the protein sequence is held fixed while the *timing* axis is swept. The internals of this layer are documented separately in [Codon Kinetics & Timing](20-codon-kinetics-and-timing).

Sources: [kinetics.py](topo/csp/kinetics.py#L1-L37), [synth_mrna.py](topo/csp/synth_mrna.py#L1-L21), [topo/csp/README.md](topo/csp/README.md#L15-L32)

## What Ships With TOPO

Everything needed for both models ships in the repository, so a first synthesis run needs no external downloads:

| Asset | Location | Contents |
|---|---|---|
| Prepared CG ribosomes | `assets/csp/prepare_ribosome/structures/<organism>/` | E. coli, yeast, N. crassa, human — each with a full oriented CG subunit (`*_model_cg.pdb`) and the default truncation (`*_model_cg_trunc.pdb`, r_cyl 30 Å, x_lo −8, x_exit 58) ready for `topo-csp` |
| Codon dwell-time tables | `assets/csp/codon_dwell_times/` | per-codon mean translation times for E. coli, yeast, human, N. crassa (no bundled *default* — a table path or a uniform time must be set in the INI) |
| Runnable tutorials | `tutorials/B1_translation_cylinder/`, `tutorials/B2_ribosome_synthesis/` | cylinder synthesis of P0CX28; ribosome synthesis of 4c5c (306 residues, the main validation case) and P0CX28 |
| Ribosome build pipeline | `assets/csp/prepare_ribosome/` | scripted gen → orient → coarse-grain → truncate stages for new organisms; all shipped ribosomes are pre-oriented in the **tunnel frame** (PTC at origin, exit tunnel on +x, tRNA tails on +y) |

Both runners write the same consolidated output layout — one `<outdir>/L_<L>/` folder per residue, the immutable `dwell_times.dat` schedule drawn once up front, and the append-only `progress.log` — which is what makes interruption recovery (residue-level resume) uniform across the subsystem.

Sources: [prepare_ribosome/README.md](assets/csp/prepare_ribosome/README.md#L1-L57), [codon_dwell_times tree](assets/csp), [B2 README](tutorials/B2_ribosome_synthesis/README.md#L27-L44), [topo/csp/README.md](topo/csp/README.md#L113-L125)

## Reading Progression

This page is the entry point to the six-page synthesis track in the Deep Dive section. A logical path from here:

1. **[Codon Kinetics & Timing](20-codon-kinetics-and-timing)** — how `dwell_times.dat` schedules are drawn, the FPT sampler, and the `scale_factor` compression. Read this before touching any INI.
2. **[Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner)** — the `topo-csp` deep dive: RNC force field, tether/PTC anchors, 3-stage mechanics, stability guard.
3. **[Analytic Tunnel Runner](22-analytic-tunnel-runner)** — the `topo-cylinder` deep dive: tunnel geometry parameters and the single-segment driver.
4. **[Ribosome Prep & Codon Tables](23-ribosome-prep-and-codon-tables)** — using the bundled organisms or building/truncating your own ribosome; picking and interpreting dwell-time tables.
5. **[Synthesis Resume & Movie Tools](24-synthesis-resume-and-movie-tools)** — residue-level resume semantics and stitching per-stage trajectories into a VMD movie.

For hands-on practice, start with the cylinder tutorial `tutorials/B1_translation_cylinder/` (simplest), then the ribosome tutorial `tutorials/B2_ribosome_synthesis/`. The synthesis models build on the isolated-protein machinery of the Gō-like force field ([Gō-like Energy Function](8-go-like-energy-function)), the contact `nscale` definition consumed by `domain_def` ([nscale Ladder Optimizer](17-nscale-ladder-optimizer)), and — for mixed folded/disordered targets — the IDR energetic terms the cylinder runner slices per emerged length ([Intrinsically Disordered Regions](15-intrinsically-disordered-regions)).
