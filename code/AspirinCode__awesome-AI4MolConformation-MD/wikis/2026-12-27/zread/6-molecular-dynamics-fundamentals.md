

This page is your methodological ground floor for physics-based molecular simulation. It maps and dissects the **"Molecular dynamics"** section of the [awesome-AI4MolConformation-MD](https://github.com/AspirinCode/awesome-AI4MolConformation-MD) catalog — eight hand-picked entries that define the *numerical, sampling, and engine-design* fundamentals every intermediate developer must internalize before touching force fields, machine-learned potentials, or generative conformation models. If the curated list is a library, this page is the card catalog entry for its classical-simulation wing.

![AlphaFold reveals the structure of the protein universe](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

The repo's hero figure frames the problem this entire catalog attacks: AlphaFold gave the community *static* structures — everything downstream (this page included) is about recovering *dynamics* from them.

Sources: [README.md](README.md#L1-L10), [README.md](figure/README#L1-L2)

## Where This Page Sits in the Catalog

The catalog's dependency structure is deliberate: you cannot meaningfully evaluate a neural network potential or a diffusion-based conformer generator without understanding what classical MD computes and how it is numerically realized. This page supplies that substrate. It draws from the `Molecular dynamics` section of the master catalog (8 entries), while explicitly deferring adjacent material to sibling pages.

```mermaid
graph TD
    R["Reviews & Survey Literature<br/>(page 4)"] --> MDF["Molecular Dynamics Fundamentals<br/>(THIS PAGE)"]
    DBP["Datasets & Benchmarks<br/>(page 5)"] --> MDF
    MDF --> FF["Classical & Molecular<br/>Force Fields (page 7)"]
    MDF --> ENG["MD Engines & Frameworks<br/>(page 8)"]
    FF --> NNP["Neural Network Potentials<br/>(page 12)"]
    ENG --> AI4MD["AI4MD Simulation<br/>Frameworks (page 9)"]
    ENG --> TRJ["Trajectory Analysis<br/>(page 10)"]
    NNP --> GEN["Generative Conformation<br/>Modeling (pages 16-22)"]
```

**Reading position**: treat [Reviews & Survey Literature](4-reviews-and-survey-literature) and [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) as prerequisites; treat [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields) and [MD Engines & Frameworks](8-md-engines-and-frameworks) as the natural next steps after this page.

Sources: [README.md](README.md#L13-L38)

## The Curated Section at a Glance

The `Molecular dynamics` section is compact but architecturally significant: it is the only catalog section that addresses simulation *methodology itself* rather than a model family or an application domain. All eight entries were published 2024–2026, and three ship production code. Note the deliberate boundary at line 315: force field construction entries (e.g., Martini3-IDP, SO3LR) live under `Molecular Force Fields` and are documented separately in [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields).

| # | Entry | Year | Venue | Theme | Code |
|---|-------|------|-------|-------|------|
| 1 | Porting Amber ff14SB/ff19SB to GROMACS | 2026 | J. Chem. Theory Comput. | Engine portability & validation | ✅ [workflow repo](https://gitlab.mpcdf.mpg.de/barnsteen/workflow) |
| 2 | PySTARC: GPU Brownian dynamics | 2026 | bioRxiv | Alternative dynamics regime | ✅ [PySTARC](https://github.com/anandojha/PySTARC) |
| 3 | Large time-step artificially enhances hydrophobic interaction | 2026 | arXiv | Numerical integration fidelity | — |
| 4 | CTMD: reversible-work c(t) in metadynamics | 2026 | bioRxiv | Enhanced sampling | ✅ [CTMD](https://github.com/mrinal-shekhar/CTMD) |
| 5 | Gaussian Accelerated MD in GROMACS | 2026 | bioRxiv | Enhanced sampling | — |
| 6 | Ab initio MD for organic chemists | 2026 | J. Am. Chem. Soc. | Quantum-level dynamics | — |
| 7 | Semiempirical excited-state MD | 2025 | ChemRxiv | Quantum-level dynamics | — |
| 8 | STORMM: topology-replica molecular mechanics | 2024 | J. Chem. Phys. | Engine architecture | ✅ [stormm](https://github.com/psivant/stormm) |

Sources: [README.md](README.md#L270-L309), [README.md](README.md#L315)

> [!TIP]
> Entry #1 appears in *both* the `Molecular dynamics` and `Molecular Force Fields` sections of the catalog (README L277–279 vs. L334–336). That duplication is intentional signal: it sits at the methodology/parametrization interface. For this page, read it as an *engine portability* study; for force field specifics, follow [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields).

## Thematic Decomposition: Four Pillars of MD Fundamentals

The eight entries are not a flat list — they decompose cleanly into four methodological pillars. This is the conceptual map you should retain:

```mermaid
graph LR
    subgraph P1["Pillar 1 — Integration Fidelity"]
        TS["Time-step artifacts<br/>(hydrophobic bias)"]
    end
    subgraph P2["Pillar 2 — Enhanced Sampling"]
        GAMD["GaMD (GROMACS)"]
        MTMD["Metadynamics c(t)"]
    end
    subgraph P3["Pillar 3 — Alternative Dynamics Regimes"]
        BD["Brownian Dynamics"]
        AIMD["Ab initio MD"]
        ESMD["Excited-state MD"]
    end
    subgraph P4["Pillar 4 — Engine Engineering"]
        PORT["Amber→GROMACS porting"]
        STORMM["STORMM engine"]
    end
    TS --> PORT
    GAMD --> TRAJ["Trajectory quality"]
    MTMD --> TRAJ
    BD --> TRAJ
    AIMD --> TRAJ
    ESMD --> TRAJ
    TRAJ --> VAL["Validated conformal ensembles"]
    PORT --> VAL
```

Sources: [README.md](README.md#L270-L309)

### Pillar 1 — Numerical Integration Fidelity

The single most transferable lesson for a developer writing or configuring MD code: **the integrator is not neutral**. Asthagiri's 2026 preprint demonstrates that large integration time-steps *artificially enhance* the strength of hydrophobic interactions — meaning a seemingly harmless performance tuning decision (bigger `dt`) silently biases the physics you are measuring. For intermediate developers, this entry is the canonical citation whenever someone proposes increasing timestep "just a little" for speed.

Sources: [README.md](README.md#L285-L287)

### Pillar 2 — Enhanced Sampling

Standard MD is trapped in free-energy basins; two 2026 entries attack this from complementary directions. **Gaussian Accelerated Molecular Dynamics (GaMD)** adds a harmonic boost potential to smooth the energy landscape and is now implemented in GROMACS — making boost-potential sampling accessible to the largest open biomolecular engine user base. **CTMD** (reversible-work *c(t)* estimation in metadynamics) targets a distinct problem: early-enrichment hit discovery, where the collective-variable statistics extracted from biased runs become a drug-screening signal rather than just a sampling aid.

| Dimension | GaMD in GROMACS | Metadynamics CTMD |
|-----------|-----------------|-------------------|
| Biasing mechanism | Harmonic boost potential on energy landscape | History-dependent CV bias + reversible-work c(t) estimation |
| Primary output | Unbiased-reconstructible accelerated trajectories | Early-enrichment hit ranking signal |
| Best suited for | Broad conformational smoothing in biomolecular pipelines | Ligand discovery / binding kinetics |
| Code available | No (engine-integrated method paper) | Yes — [CTMD repo](https://github.com/mrinal-shekhar/CTMD) |
| Deeper context | [Free Energy Perturbation Methods](14-free-energy-perturbation-methods) | [Free Energy Perturbation Methods](14-free-energy-perturbation-methods) |

Sources: [README.md](README.md#L289-L295)

> [!TIP]
> Both enhanced-sampling entries are 2026 bioRxiv preprints — flag their conclusions as *provisional* when citing in production methodology docs. The mature, peer-reviewed treatment of this pillar is the catalog's "Enhanced Sampling in the Age of Machine Learning" survey (README L99–101), which bridges these methods to the ML-augmented algorithms covered in [Neural Network Potentials](12-neural-network-potentials).

### Pillar 3 — Alternative Dynamics Regimes

Atomistic Newtonian MD is one point in a design space, and the catalog deliberately populates three neighbors. **PySTARC** implements GPU-accelerated Brownian dynamics for bimolecular association rate constants — the regime where inertial dynamics is unnecessary and diffusive motion dominates, trading force-field detail for throughput. **Ab initio MD for organic chemists** (JACS 2026) and **High-Performance Semiempirical Excited-State MD** (ChemRxiv 2025) push dynamics to the quantum electronic-structure level, covering bond breaking/forming and photodynamics that classical potentials structurally cannot represent.

| Regime | Entry | Physics captured | Typical timestep scale | When to choose |
|--------|-------|------------------|------------------------|----------------|
| Classical atomistic | STORMM, Amber↔GROMACS porting | Non-reactive conformational dynamics | ~1–4 fs (see Pillar 1 caveat) | Default for biomolecular ensembles |
| Brownian (diffusive) | PySTARC | Association kinetics, long-time diffusion | Coarse (ps-scale) | Rate constants, docking-adjacent screening |
| Ab initio / semiempirical ground state | Ab initio MD for organic chemists | Reactive chemistry, electronic structure | <1 fs, short trajectories | Bond-making/breaking events |
| Excited-state semiempirical | Semiempirical excited-state MD | Photochemistry, non-adiabatic photodynamics | fs-scale, specialized | Light-activated processes |

Sources: [README.md](README.md#L281-L303)

### Pillar 4 — Engine Engineering & Validation

Two entries address the *software* layer of MD. **STORMM** ("Structure and Topology Replica Molecular Mechanics") is a new engine from the Psivant/boothroyd lineage designed around topology replicas for chemical simulations — relevant to developers evaluating engine architectures for extensibility. The **Amber-to-GROMACS porting study** is arguably the most operationally valuable entry on this page: it documents the full validation lifecycle of translating a production force field between engines, from parameter conversion to energy-equivalence testing, with the complete workflow published at the MPCDF GitLab.

Sources: [README.md](README.md#L277-L279), [README.md](README.md#L305-L307)

For a practitioner, Pillar 4 defines the *reproducibility contract*: the porting paper's lesson is that cross-engine agreement must be demonstrated at the energy-distribution level, not just "it runs." This directly connects to the FAIR-data practices push in the catalog's Reviews section (see below) and to tooling evaluated in [MD Engines & Frameworks](8-md-engines-and-frameworks) and [Trajectory Analysis & Visualization](10-trajectory-analysis-and-visualization).

Sources: [README.md](README.md#L277-L279)

## Prerequisite Grounding From the Reviews Section

Three survey entries in the catalog's `Reviews` section function as direct fundamentals background — read them *before or alongside* this page's primary entries rather than treating them as separate literature. They establish the methodological baseline (simulation best practices), the ML-hybrid frontier (enhanced sampling meets machine learning), and the umbrella synthesis (AI-enhanced molecular simulations).

| Review entry | Role for this page | Catalog location |
|--------------|--------------------|------------------|
| Good Practices for MD Simulations in the Era of FAIR Data [2026] | Baseline methodology & reproducibility standards | README L55–57 |
| Advancing Molecular Simulations: Merging Physical Models, Experiments, and AI [2025] | Multiscale context connecting classical MD to AI methods | README L135–137 |
| Enhanced Sampling in the Age of Machine Learning [2025] | Peer-reviewed companion to Pillar 2 | README L99–101 |
| Artificial Intelligence Enhanced Molecular Simulations [2023] | Canonical AI4MD integration survey | README L175–177 |

The full survey corpus (30+ entries) is cataloged in [Reviews & Survey Literature](4-reviews-and-survey-literature) — consult it for breadth once you have this page's fundamentals in place.

Sources: [README.md](README.md#L47-L185)

## Recommended Reading Path for Intermediate Developers

Sequence the eight primary entries by *conceptual dependency*, not by year or alphabet. Numerics come first because every downstream decision inherits integrator artifacts; engine engineering comes last because it assumes fluency with all three physical pillars.

```mermaid
flowchart TD
    A["1. Time-step artifacts<br/>(what can silently bias your results)"] --> B["2. Amber→GROMACS porting<br/>(how engines are validated)"]
    B --> C["3. GaMD in GROMACS<br/>(smoothing the landscape)"]
    C --> D["4. CTMD metadynamics<br/>(biasing toward discovery)"]
    D --> E["5. PySTARC Brownian dynamics<br/>(when Newtonian MD is overkill)"]
    E --> F["6. Ab initio MD + 7. Excited-state MD<br/>(when classical MD is insufficient)"]
    F --> G["8. STORMM<br/>(how engines are architected)"]
```

After completing this path, route to these catalog destinations by intent:

| Your next goal | Go to |
|----------------|-------|
| Understand the potentials MD integrates | [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields) |
| Pick/build the actual simulation software | [MD Engines & Frameworks](8-md-engines-and-frameworks) |
| Replace classical potentials with learned ones | [Neural Network Potentials](12-neural-network-potentials) |
| Rigorous free-energy methodology | [Free Energy Perturbation Methods](14-free-energy-perturbation-methods) |
| Analyze the trajectories these methods produce | [Trajectory Analysis & Visualization](10-trajectory-analysis-and-visualization) |

Sources: [README.md](README.md#L270-L309)

## Boundary Map: What Deliberately Lives Elsewhere

To keep this page methodologically pure, the following adjacent topics are excluded from its scope and documented on their own pages. Recognizing these boundaries is part of navigating the catalog correctly.

| Topic | Why it's not here | Correct page |
|-------|-------------------|--------------|
| Force field parametrization (Martini3-IDP, SO3LR, SURFF) | Potential *definition*, not dynamics *method* | [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields) |
| Neural molecular force fields | Learned potentials, a model family | [Neural Network Potentials](12-neural-network-potentials) |
| MD engine catalog (GROMACS, AMBER as tools) | Tool inventory, not fundamentals | [MD Engines & Frameworks](8-md-engines-and-frameworks) |
| MD datasets (mdCATH, DynaRepo, PED) | Data resources for training/benchmarking | [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) |
| Coarse-grained MD | A scale regime with its own literature | [Coarse-Grained MD Resources](11-coarse-grained-md-resources) |

Sources: [README.md](README.md#L187-L315)

## Summary

The `Molecular dynamics` section condenses the operational core of physics-based simulation into eight entries spanning integration numerics, enhanced sampling, alternative dynamics regimes, and engine engineering. Its value for an intermediate developer lies in the cross-cutting cautionary lessons: integrator settings bias measured physics, cross-engine results demand energy-level validation, and the choice of dynamics regime (Newtonian, Brownian, quantum) is itself a modeling decision. Master these fundamentals here, then proceed to [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields) to learn what is being integrated, or to [MD Engines & Frameworks](8-md-engines-and-frameworks) to learn where it runs.
