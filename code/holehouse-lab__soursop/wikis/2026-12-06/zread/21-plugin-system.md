

SOURSOP's extensibility story is deliberately *convention-based* rather than framework-based. This page documents how the plugin system in `soursop/plugins/` actually works: the loading model, the two sanctioned integration patterns, the dependency-isolation rules, and the SSProtein API contract that plugins consume. Unlike heavyweight plugin architectures, there is no registry, no hook table, and no dynamic discovery — understanding what the system *omits* is as important as what it provides.

## Design Philosophy: Convention Over Framework

The plugin system's foundational decision is visible in the package's own `__init__.py`, which consists of only five lines: it exists solely so that `soursop.plugins` is a bona fide Python module, and explicitly **does not import any plugins by default** to keep import cost low. This means plugins never slow down `import soursop`, never create import-order hazards, and are activated only when a user explicitly imports them.

Sources: [__init__.py](/soursop/plugins/__init__.py#L1-L5), [development.rst](/docs/usage/development.rst#L1-L12)

The upstream documentation states the intent plainly: SOURSOP is designed to be highly extendable, third parties are invited to contribute plugins directly into the `soursop/plugins` directory, and "the bar to developing and sharing a plugin is deliberately kept as low as possible." There is no plugin API to implement — a plugin is simply a Python subpackage containing functions or classes that accept SOURSOP objects as arguments. Verification confirms this minimalism extends through the runtime: `configs.py` holds only global knobs (`MAXCORES`, `DEBUGGING`, `TMP_DIR`) with no plugin registry, and the top-level package `__init__.py` never touches `soursop.plugins`.

Sources: [development.rst](/docs/usage/development.rst#L1-L12), [configs.py](/soursop/configs.py#L14-L34), [__init__.py](/soursop/__init__.py#L1-L51)

The following concept map shows how a plugin relates to the rest of the system. Prerequisite reading: an `SSProtein` is the single-chain analysis object obtained via `SSTrajectory.proteinTrajectoryList`, and `SSProtein` is where sequence access lives — see [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein).

```mermaid
graph TD
    subgraph Core["SOURSOP core (always loaded)"]
        SST["SSTrajectory<br/>(system-level object)"]
        SSP["SSProtein<br/>(single-chain analysis engine)"]
        SST -->|"proteinTrajectoryList[i]"| SSP
    end

    subgraph Plugins["soursop.plugins (imported on demand)"]
        INIT["plugins/__init__.py<br/>bare module marker,<br/>imports nothing"]
        SP["sparrow_plugin<br/>(reference plugin)"]
        INIT -.->|"no auto-import"| SP
    end

    subgraph External["Third-party dependency (optional)"]
        SPROW["sparrow.Protein"]
    end

    User["User code"] -->|"explicit import"| SP
    SP -->|"receives SSProtein as argument"| SSP
    SP -->|"try/except-guarded import"| SPROW
```

Sources: [__init__.py](/soursop/plugins/__init__.py#L1-L5), [overview.rst](/docs/usage/overview.rst#L188-L193)

## Loading Model: Explicit Import, Zero Runtime Magic

Because the plugins package imports nothing by default, plugin activation is entirely in the user's hands. The documented usage pattern loads a trajectory through the normal `SSTrajectory` path, extracts a chain, then imports the plugin module directly and calls its functions with the `SSProtein` object as an argument. This makes plugin invocation traceable in the call stack and keeps the plugin's dependencies (here, `sparrow`) out of SOURSOP's own dependency graph entirely.

Sources: [development.rst](/docs/usage/development.rst#L138-L161), [__init__.py](/soursop/plugins/__init__.py#L1-L5)

```python
from soursop.sstrajectory import SSTrajectory
T = SSTrajectory('ntl9.xtc', 'ntl9.pdb')

NTL9_CP = T.proteinTrajectoryList[0]

# import the sparrow_plugin module
from soursop.plugins import sparrow_plugin

print(sparrow_plugin.get_protein_net_charge(NTL9_CP))

spobj = sparrow_plugin.SparrowProtein(NTL9_CP)
print(spobj.NCPR)
```

Sources: [development.rst](/docs/usage/development.rst#L138-L161)

## The Reference Plugin: Two Integration Patterns

The bundled `sparrow_plugin` serves as the canonical template, and its header comments state the recommendation directly: place user-facing plugin code within the package's `__init__.py`, either as a **stateless function** or as a **stateful class**. Both patterns are demonstrated side by side, achieving the same outcome (net charge per residue, NCPR, computed via the `sparrow` sequence-analysis library). The stateless pattern is a plain function that receives an `SSProtein`, extracts the one-letter sequence, and returns a value; the stateful pattern is a class whose constructor consumes the `SSProtein` and stores a wrapped third-party object, exposing results through properties.

Sources: [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L1-L7), [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L25-L48), [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L50-L95)

| Dimension | Stateless function | Stateful class |
|---|---|---|
| Reference implementation | `get_protein_net_charge(ssprotein_obj)` | `SparrowProtein(ssprotein_obj)` |
| Interface | Takes an `SSProtein`, returns a `float` | Takes an `SSProtein` in `__init__`, stores wrapped object |
| Third-party object lifetime | Created and discarded per call | Held on `self.protein` for repeated queries |
| Result access | Direct return value | Read via properties (e.g. `.NCPR`) |
| Best suited for | One-shot calculations | Multiple related queries on the same chain |

Sources: [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L25-L48), [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L50-L95)

The interaction between the stateful wrapper and the objects it bridges looks like this:

```mermaid
sequenceDiagram
    participant U as User code
    participant SP as SparrowProtein (plugin)
    participant SSP as SSProtein (core)
    participant SPROW as sparrow.Protein (external)

    U->>SP: SparrowProtein(ssprotein_obj)
    SP->>SSP: get_amino_acid_sequence(oneletter=True)
    SSP-->>SP: sequence string with > / < cap markers
    SP->>SP: strip ">" and "<" cap characters
    SP->>SPROW: Protein(sequence)
    SPROW-->>SP: stored as self.protein
    U->>SP: .NCPR
    SP->>SPROW: delegate to wrapped Protein
    SPROW-->>U: net charge per residue
```

Sources: [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L50-L95)

## Rule One: Guard Every External Import

The plugin's most load-bearing convention is stated in its header: **plugins must not be hard dependencies of SOURSOP**. Because `soursop.plugins` may be imported by users who have not installed every plugin's requirements, any plugin that needs an optional third-party package must wrap that import in a `try/except ModuleNotFoundError` block that prints an actionable message — here pointing to the upstream repository — and then re-raises. A bare `import sparrow` at module top-level would crash any user who imported the plugin without the dependency installed, with no hint about how to fix it.

Sources: [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L9-L21)

The same block establishes the naming convention: imports use the `as _<name>` alias format (`from sparrow import Protein as _Protein`). The leading underscore prevents the imported module from being re-exported through the plugin's namespace, preserving modularity — users reach `sparrow` through the plugin's methods rather than accidentally through `soursop.plugins.sparrow_plugin.Protein`.

> [!TIP]
> This `try/except`-plus-private-alias combination is what makes the plugin directory safe to ship inside the core package: SOURSOP's own dependency list stays untouched, yet any plugin can lean on arbitrary external libraries as long as their absence degrades gracefully. When writing your own plugin, treat both halves as mandatory — a guarded import without the `_` alias pollutes the plugin namespace, and an alias without the guard turns a missing optional dependency into a confusing bare traceback.

Sources: [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L9-L21)

## Rule Two: Respect the SSProtein Sequence Contract

Both plugin patterns begin identically: extract the amino acid sequence via `ssprotein_obj.get_amino_acid_sequence(oneletter=True)`, then strip the terminal cap markers with `tmp.replace(">", "")` and `tmp.replace("<", "")`. This is not defensive paranoia — it reflects a real convention in SOURSOP's sequence representation. `SSProtein` residue indexing *includes* peptide caps (ACE at the N-terminus, NME at the C-terminus) when present, and the one-letter sequence flags these pseudo-residues with the `>` (N-terminal) and `<` (C-terminal) sentinel characters. Caps are inferred structurally: `ncap` is `True` when resid 0 has no CA atom, and `ccap` is `True` when the final resid has no CA atom.

Sources: [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L28-L43), [ssprotein.py](/soursop/ssprotein.py#L134-L136), [ssprotein.py](/soursop/ssprotein.py#L340-L377)

For plugin authors, the caps system defines a precise contract about what the sequence handed to third-party tools actually contains:

| Property | Meaning | Relevance to plugins |
|---|---|---|
| `oneletter` sequence | Includes `>` / `<` sentinels for ACE / NME caps | Must be stripped before feeding sequence-based tools |
| `n_residues` | Counts cap residues | Differs from the "real" residue count of a capped chain |
| `resid_with_CA` | Resids of genuine amino-acid residues; caps excluded | The authoritative list for iterating over real residues |
| `ncap` / `ccap` | Boolean flags for terminal caps | Lets a plugin branch on whether stripping is needed |

Sources: [ssprotein.py](/soursop/ssprotein.py#L318-L338), [ssprotein.py](/soursop/ssprotein.py#L340-L377), [ssprotein.py](/soursop/ssprotein.py#L479-L493)

> [!TIP]
> The reference plugin strips caps unconditionally with string replacement rather than checking `ncap`/`ccap` first — a pragmatic choice, since on an uncapped chain those `replace` calls are no-ops. If your plugin needs index-aligned output (one value per *real* residue), prefer filtering by `resid_with_CA` instead of relying on string surgery, because `resid_with_CA` is the single source of truth SOURSOP itself uses to exclude ACE/NME from per-residue analyses.

Sources: [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L28-L43), [ssprotein.py](/soursop/ssprotein.py#L318-L338)

## Contributing a New Plugin

The upstream contribution workflow is a four-step process with no intermediate gates: fork the repository, add code into `soursop/plugins`, write standalone PyTest tests, and open a pull request. The documentation explicitly invites contributors to reach out to the maintainers if writing tests is challenging, and the design philosophy section frames plugins as the primary vehicle for community contribution — "simple stand-alone functions or entire classes that implement stateless or stateful functionality."

Sources: [development.rst](/docs/usage/development.rst#L124-L136), [development.rst](/docs/usage/development.rst#L1-L12)

```mermaid
flowchart TD
    A["Fork SOURSOP repository"] --> B["Add plugin code in<br/>soursop/plugins/&lt;your_plugin&gt;/__init__.py"]
    B --> C{"Plugin needs optional<br/>third-party package?"}
    C -->|Yes| D["Wrap import in try/except<br/>ModuleNotFoundError + message + raise<br/>alias as _&lt;name&gt;"]
    C -->|No| E["Write functions/classes taking<br/>SSProtein / SSTrajectory arguments"]
    D --> E
    E --> F["Write standalone PyTest tests"]
    F --> G["Tests pass?"]
    G -->|Yes| H["Open pull request to main branch"]
    G -->|No| F
```

Sources: [development.rst](/docs/usage/development.rst#L124-L136), [sparrow_plugin/__init__.py](/soursop/plugins/sparrow_plugin/__init__.py#L9-L21)

Because plugins are ordinary subpackages, the same repository conventions apply as for any other change: public functions should carry numpy-style docstrings, `numpy` is preferred over `pandas` for numerical data, and the full PyTest suite should pass before the pull request. The repository's regression suite recomputes every public observable against stored reference pickles, which is the mechanism that keeps plugin-visible `SSProtein` behaviour stable across releases — a plugin written against today's sequence and dimension APIs should not silently break tomorrow.

Sources: [development.rst](/docs/usage/development.rst#L138-L167), [development.rst](/docs/usage/development.rst#L118-L122)

## Where the Boundary Lies: What the Plugin System Is Not

It is worth stating explicitly what this architecture does *not* include, because the omission is intentional. There is no entry-point discovery (unlike `setuptools` entry points), no hook lifecycle invoked by core code, no plugin configuration surface in `configs.py`, and no lazy-loading machinery dedicated to plugins — the cost-minimization achieved at the `soursop.plugins` level is simply "import nothing until asked." A plugin cannot override or intercept built-in `SSProtein` behaviour; it can only add parallel functionality alongside it. This keeps the core's numerical contract fully governed by the regression suite, which is why the maintainers can accept community plugins with a low review bar.

Sources: [__init__.py](/soursop/plugins/__init__.py#L1-L5), [configs.py](/soursop/configs.py#L14-L34), [development.rst](/docs/usage/development.rst#L108-L122)

If your extension goal falls outside this boundary — for example, new reweighting algorithms or trajectory I/O formats — those belong in the core modules rather than `soursop/plugins`; the reweighting primitives shared between `ssbme` and `sscoper` via `ssutils` are the pattern to follow for cross-module functionality. For the surrounding context of how SOURSOP layers its own analysis on MDTraj, see [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj), and for the import-cost rationale that motivates the plugins package's empty `__init__.py`, see [Lazy Loading and Performance Design](22-lazy-loading-and-performance-design). To see how the codebase validates the behaviour plugins depend on, continue to [Testing and CI Practices](23-testing-and-ci-practices).
