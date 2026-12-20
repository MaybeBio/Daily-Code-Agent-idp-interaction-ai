

Q — the fraction of native contacts formed — is the verdict function of the TOPO nscale optimizer. While the [nscale Ladder Optimizer](17-nscale-ladder-optimizer) page covers *which* contact strengths are tested and how the search terminates, this page documents *how a candidate is judged*: how native contacts are defined from the all-atom reference, how they are partitioned into per-domain and per-interface scoring units, how per-frame Q is computed from coarse-grained trajectories, and the three-level decision logic (frame → trajectory → unit) that turns raw Q time series into a keep-or-climb verdict. All of the machinery lives in two modules: `topo.analysis.native_contacts` (the Q metric itself) and the `Scorer` class inside `topo.optimize` (its reuse inside the optimizer loop).

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L1-L32), [optimize.py](topo/optimize/optimize.py#L255-L261)

## What Q Measures

For a candidate CG model, Q quantifies how much of the native fold survives thermal motion. Native contacts are defined **once** from the all-atom reference structure: residues *i* and *j* form a native contact when they are more than `local_separation` residues apart in sequence (`|i − j| > 3` by default) **and** at least one pair of heavy atoms (one per residue) lies within `cutoff` = 4.5 Å. The reference Cα–Cα distance `d_native` of each contact is stored alongside the pair. Then, for every frame of the CG trajectory, a contact counts as *formed* when the instantaneous Cα–Cα distance satisfies `d_CG(i, j) ≤ tolerance × d_native(i, j)` with `tolerance = 1.2`, and Q for a group is simply the fraction of that group's native contacts formed. A group with zero native contacts reports `NaN` rather than 0 — an important distinction explored below.

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L9-L21), [native_contacts.py](topo/analysis/native_contacts.py#L241-L251)

Three geometric parameters fully parameterize the metric, and the optimizer pins them as fixed constants so that every candidate nscale is scored identically:

| Parameter | Default | Meaning |
|---|---|---|
| `cutoff` | 4.5 Å | Heavy-atom distance defining a native contact in the reference |
| `local_separation` | 3 | Minimum sequence separation (`\|i − j\| >` this) for a contact |
| `tolerance` | 1.2 | Cα-distance stretch factor for a "formed" contact when scoring |

Note that `local_separation = 3` is the *analysis* convention, deliberately stricter than the energy model's own parameterization (`nonbonded.LOCAL_SEPARATION = 2`, i.e. `|i − j| ≥ 3` pairs carry energy). The Q denominator therefore does not exactly match the set of contacts the force field rewards — a conscious choice to exclude trivially stable local pairs from the score. Pass `--local-separation 2` to the standalone CLI if you want the two to coincide.

Sources: [optimize.py](topo/optimize/optimize.py#L258-L259), [native_contacts.py](topo/analysis/native_contacts.py#L279-L286)

## From Reference Structure to Scoring Units

The optimizer does not score one global Q per protein; it scores **one Q per structural unit**, because the whole point of nscale calibration is that domains and interfaces stabilize at different strengths (see [Gō-like Energy Function](8-go-like-energy-function) for where `nscale` acts). The unit decomposition follows `domain.yaml`: each named `intra_domains` entry becomes a `("domain", name)` unit containing all contacts with both residues inside it, and every pair of domains — built automatically with `itertools.combinations` — becomes an `("interface", (a, b))` unit containing contacts with one residue in each. Interfaces are never listed by hand; an `inter_domains` block in the seed file is ignored. Residues assigned to no domain only emit a warning and never become a scoring unit, so they are never tuned.

Sources: [optimize.py](topo/optimize/optimize.py#L295-L316), [optimization_control.rst](docs/usage/optimization_control.rst#L111-L137), [native_contacts.py](topo/analysis/native_contacts.py#L120-L128)

One filter deserves emphasis: when `domain.yaml` declares a `disordered:` section, any native contact touching a disordered residue is **dropped from the Q denominator**, mirroring the energy path where IDR pairs carry no native contact (spec §2.7 — "disorder wins"). This means Q measures only the *foldable core*; a protein with a floppy C-terminal tail is not penalized for the tail's randomness. It also means a fully-disordered protein (or one whose contacts are entirely masked) yields a Scorer with zero total contacts, and the optimizer exits cleanly with "nothing to optimize" instead of pretending to converge.

Sources: [native_contacts.py](topo/analysis/native_contacts.py#L156-L235), [optimize.py](topo/optimize/optimize.py#L495-L503)

```mermaid
flowchart LR
    subgraph reference["Native definition (once)"]
        PDB["All-atom reference PDB"] --> HA["Heavy-atom pairs ≤ 4.5 Å<br/>|i−j| > 3"]
        YAML["domain.yaml<br/>residues + disordered"] --> GRP
        HA --> GRP["Group by unit:<br/>intra-domain / interface<br/>IDR contacts dropped"]
        GRP --> LISTS["pairs[] + d_native[]<br/>per unit"]
    end
    subgraph scoring["Per trajectory, per frame"]
        DCD["CG DCD frames"] --> FR["fraction_native_contacts:<br/>d_CG ≤ 1.2 × d_native"]
        LISTS --> FR
        FR --> Q["Q per unit per frame"]
    end
    Q --> CSV["Q_&lt;k&gt;.csv<br/>(evidence)"]
    Q --> FF["folded_fraction<br/>(decision input)"]
```

## The Scorer: Build Once, Score Every Round

Inside `topo.optimize`, class `Scorer` is the bridge between the generic Q functions and the optimizer loop. Its `__init__` loads the reference universe, builds all domain and interface contact lists **once**, and validates that `domain.yaml`'s `n_residues` matches the reference protein — so the expensive reference-side work (heavy-atom neighbor search, pair collapsing, IDR masking) happens a single time per optimization, not once per round. Every subsequent round reuses `self.units`, a dict mapping unit keys to `(pairs, native_dist)` tuples.

Sources: [optimize.py](topo/optimize/optimize.py#L252-L316)

The per-round scoring path is deliberately simple. `q_per_frame(psf, dcd)` opens one per-copy DCD, checks that the CG bead count equals the reference residue count (a cheap guard against domain/reference mismatches), and loops over frames calling `fraction_native_contacts` for every unit — returning `{unit_key: np.array of Q per frame}`. The optimizer immediately reduces this to the decision statistic via the static `Scorer.folded_fraction(series, q_threshold)`, which computes, per unit, the mean of `isnan(Q) | (Q > q_threshold)` over frames. That expression encodes the NaN policy: a unit with no native contacts reports a folded fraction of exactly 1.0 and therefore never fails the stability test — a weakly structured unit cannot block convergence on its own.

Sources: [optimize.py](topo/optimize/optimize.py#L350-L379)

```mermaid
flowchart TB
    subgraph topo["topo.optimize (driver, page 17)"]
        LOOP["round loop: write md.ini + domain.yaml"]
        MD["topo.mdrun subprocess<br/>(n_copies = ntraj)"]
        SPLIT["split_chains<br/>(combined DCD → traj_&lt;k&gt;.dcd)"]
        SC["Scorer.q_per_frame<br/>+ Scorer.folded_fraction"]
        DEC["stability verdict + ladder climb"]
        LOOP --> MD --> SPLIT --> SC --> DEC
        DEC -->|"unstable → level+1"| LOOP
    end
    subgraph nc["topo.analysis.native_contacts (Q machinery)"]
        BNC["build_native_contacts<br/>(once, in Scorer.__init__)"]
        FNC["fraction_native_contacts<br/>(per frame)"]
        LD["load_domains<br/>(units + IDR mask)"]
    end
    SC --> FNC
    SC -.->|"contact lists reused<br/>every round"| BNC
    BNC --> LD
```

## The Stability Verdict: Three Nested Levels

The decision is a two-level reduction followed by a conjunction across trajectories, and it is worth keeping the three levels distinct because they have different failure modes:

| Level | Statistic | Threshold | Question answered |
|---|---|---|---|
| **Frame** | per-unit Q value | `q_threshold` (default 0.6688) | Is the unit folded *right now*? |
| **Trajectory** | fraction of frames folded | `frame_fraction` (default 0.98) | Did the unit *stay* folded for the whole run? |
| **Unit** | min over all `ntraj` trajectories | — (logical AND) | Is stability *reproducible* across independent starts? |

A unit is declared **stable** only when *all* `ntraj` trajectories keep its folded fraction at or above `frame_fraction` — implemented literally as `all(f >= frame_fraction for f in fracs)` over the per-trajectory folded fractions. The 0.6688 threshold is not arbitrary: it descends from the Leininger et al. (PNAS 2019) calibration on 19 single-domain proteins, the same training set behind the nscale ladder ([nscale Ladder Optimizer](17-nscale-ladder-optimizer)). The 98% frame fraction makes the test near-deterministic — a unit that transiently unfolds even 2% of the time fails, which biases the search toward scales with real kinetic stability rather than marginally folded ensembles.

Sources: [optimize.py](topo/optimize/optimize.py#L374-L379), [optimize.py](topo/optimize/optimize.py#L619-L639), [tutorials/A5_opt_nscal/README.md](tutorials/A5_opt_nscal/README.md#L54-L59), [stability_optimization.rst](docs/usage/stability_optimization.rst#L92-L107)

```mermaid
flowchart TD
    START["per-frame Q arrays<br/>per trajectory k"] --> FF["folded fraction per unit:<br/>mean( NaN or Q > 0.6688 )"]
    FF --> AND{"all ntraj trajs<br/>≥ frame_fraction (0.98)?"}
    AND -->|"yes"| STABLE["STABLE →<br/>unit freezes at current level"]
    AND -->|"no"| UNSTABLE["unstable →<br/>climb one ladder level<br/>(if below fallback index)"]
    UNSTABLE --> NEXT["next round re-simulates"]
    STABLE --> CHECK{"all units stable?"}
    CHECK -->|"yes"| DONE["converged"]
    CHECK -->|"no"| NEXT
    UNSTABLE --> FALL{"already at<br/>level 5?"}
    FALL -->|"yes"| PIN["pinned at median fallback;<br/>if nothing can climb → stop"]
```

The consequence of the AND-across-trajectories rule is that the verdict grows stricter with `ntraj`: with 10 independent trajectories, a single unlucky unfolding event in one copy sinks the whole unit. This is intentional — the optimizer is searching for the *smallest* nscale that is robustly stable, and letting one good trajectory out of ten carry a unit would systematically under-stabilize the final model.

Sources: [optimize.py](topo/optimize/optimize.py#L629-L636), [tutorials/A5_opt_nscal/README.md](tutorials/A5_opt_nscal/README.md#L163-L167)

## Reading the Evidence: Q CSVs and the Log

Every scoring decision is auditable. For each trajectory the optimizer writes `round_N/traj/Q_<k>.csv` next to its `traj_<k>.dcd`, with a `frame` column plus one `Q_<unit>` column per scoring unit (`Q_D1` for domains, `Q_D1-D2` for interfaces). The `optimization.log` at the optimization root echoes the native-contact count per unit (so you can spot units about to be flagged by `min_contacts`), prints each unit's folded fraction per trajectory as a list like `[1.00, 0.97, 1.00, ...]` followed by the `STABLE`/`unstable` verdict, and closes with the final nscales — or a WARNING listing units that never stabilized. Since NaN units read as folded fraction 1.00, a suspiciously constant `1.00` column in a CSV is a hint that the unit had zero detectable contacts (check the contact counts in the log header instead).

Sources: [optimize.py](topo/optimize/optimize.py#L35-L38), [optimize.py](topo/optimize/optimize.py#L605-L633), [tutorials/A5_opt_nscal/README.md](tutorials/A5_opt_nscal/README.md#L210-L219)

The CSVs are also the debugging surface for the most common scoring pitfall: **too few frames**. The implicit protocol defaults are a smoke-test length (`md_steps = 10 000`, `nstxout = 5000`), which yields only *two* frames per trajectory — far too short to distinguish folded from unfolded, and the optimizer will happily report "converged" on meaningless statistics. `nstxout` drives the frames that feed Q, so production runs must raise `md_steps` (the published protocol is ~1 µs per trajectory, ≈ 6.7×10⁷ steps at `dt = 0.015` ps) while *lowering* `nstxout` proportionally to keep a dense Q time series.

> [!TIP]
> Before trusting a "CONVERGED" report, open any `Q_<k>.csv` and count rows: a two-row file means the round ran at smoke-test defaults and the stability verdict is statistically vacuous — set `md_steps` explicitly in `optimize.ini`.

Sources: [optimize.py](topo/optimize/optimize.py#L136-L143), [optimization_control.rst](docs/usage/optimization_control.rst#L90-L98)

## Tuning the Score

The score itself has no free parameters, but the optimizer exposes five controls that reshape the verdict around it. All live in the flat `optimize.ini` and are consumed there — they never leak into the generated per-round `md.ini`:

| Control | Default | Effect on the Q-based verdict |
|---|---|---|
| `ntraj` | 10 | Independent trajectories per round (= `n_copies`); more copies → stricter AND across trajectories |
| `q_threshold` | 0.6688 | Frame-level foldedness bar; raising it demands a tighter fold |
| `frame_fraction` | 0.98 | Fraction of frames folded per trajectory; lowering it tolerates transient unfolding |
| `min_contacts` | 0 (off) | Units with fewer native contacts are frozen at ladder level 1 and *excluded* from scoring-driven climbing |
| `max_rounds` | 6 | Round budget; heuristically 5 ladder levels + fallback, but raise it for strongly coupled multidomain proteins |

Sources: [optimize.py](topo/optimize/optimize.py#L157-L169), [optimization_control.rst](docs/usage/optimization_control.rst#L22-L34)

`min_contacts` is the score's structural sanity valve: an interface between domains that barely touch, or a tiny sub-domain, has too few native contacts for Q to be a meaningful folding statistic — it would read as "unstable" spuriously and waste rounds climbing a ladder it can never satisfy. Setting `min_contacts` (≈ 25 is the recommended heuristic) pins such units at level 1 before any simulation runs, and they appear in the log as `frozen` rather than receiving a per-round verdict. The full ladder-climbing semantics that consume these verdicts are documented on the [nscale Ladder Optimizer](17-nscale-ladder-optimizer) page.

Sources: [optimize.py](topo/optimize/optimize.py#L505-L508), [tutorials/A5_opt_nscal/README.md](tutorials/A5_opt_nscal/README.md#L169-L179)

## Boundary Conditions and Known Limits

Two behaviors follow from the scoring design and are worth internalizing. First, the NaN-as-folded policy means a protein with *no* foldable contacts anywhere short-circuits the whole loop: the optimizer returns the input `domain_def` unchanged with `converged = True` and an explicit "nothing to optimize" message, rather than a vacuous convergence claim. Second, because the Q machinery imports `topo.analysis.native_contacts` as a module and reuses prebuilt contact lists, the score for a given unit is *identical across rounds by construction* — any change in Q between rounds reflects the physics of the new nscale, not re-derived contact definitions, which is what makes the ladder comparison fair.

Sources: [optimize.py](topo/optimize/optimize.py#L495-L503), [optimize.py](topo/optimize/optimize.py#L59-L61)

The principal operational limitation is that the optimization — and therefore the scoring history — is **not resumable**: each `topo-optimize` invocation starts fresh, and a crash mid-round discards all previous Q evidence (the design note flags optimization-level restart as the one open item). For post-hoc or standalone Q analysis outside the optimizer — e.g. measuring Q on a production trajectory against the calibrated model — use the same machinery directly via the CLI; that workflow is covered on [Native Contact Q Analysis](25-native-contact-q-analysis).

> [!TIP]
> The standalone scorer and the optimizer share byte-identical defaults (`4.5 Å / > 3 / × 1.2`), so a Q value from `python -m topo.analysis.native_contacts` on a production DCD is directly comparable to the `Q_<k>.csv` evidence that justified the calibration — one more reason not to override `--tolerance` on just one side.

Sources: [optimize.py](topo/optimize/optimize.py#L40-L42), [tutorials/A5_opt_nscal/optimization_design.md](tutorials/A5_opt_nscal/optimization_design.md#L1-L11), [native_contacts.py](topo/analysis/native_contacts.py#L24-L27)

## Where to Go Next

- [nscale Ladder Optimizer](17-nscale-ladder-optimizer) — the search loop that consumes these verdicts: ladder levels, freezing, fallback, and `max_rounds` under unit coupling.
- [Native Contact Q Analysis](25-native-contact-q-analysis) — using the same Q scorer for post-hoc trajectory analysis rather than optimization.
- [md.ini Configuration Reference](11-md-ini-configuration-reference) — `md_steps` / `nstxout`, the two keys that control how much Q evidence each round produces.
- [Outputs & Log Files](5-outputs-and-log-files) — where `Q_<k>.csv`, `optimization.log`, and `domain_optimized.yaml` fit into the package's output catalog.
- Tutorial [A5_opt_nscal](4-tutorial-roadmap) — a hands-on run of the whole score-then-climb loop on a two-domain protein.