

The Protein Ensemble Database (PED, https://proteinensemble.org) is the primary public repository of conformational ensembles for intrinsically disordered proteins, and `soursop.ped` is SOURSOP's client for it. The sub-package wraps PED's REST API (API version 5.0, documented via OpenAPI at proteinensemble.org/api) so that ensembles can be discovered by search, inspected as typed metadata records, downloaded as multi-model PDB files, and loaded directly into `SSTrajectory` objects — one frame per conformer — where every standard SOURSOP analysis applies. All network access happens over HTTPS, every failure surfaces as `PEDError`, and the module depends only on the Python standard library for transport (no `requests`, no extra dependencies). This page covers the client's architecture, its identifier grammar, the search and entry layers, ensemble loading and caching, weighted ensembles, PED's server-side analysis assets, and error handling.

Sources: [__init__.py](soursop/ped/__init__.py#L1-L35), [_http.py](soursop/ped/_http.py#L1-L11), [ped.rst](docs/modules/ped.rst#L1-L9)

## Architecture: A Four-Layer Client

The module is organized as a strict layering, where each file has exactly one responsibility and depends only on the layers below it. This makes the client auditable: all URL construction, timeouts, and network error translation live in one place (`_http.py`), all identifier parsing lives in another (`identifiers.py`), and the three user-facing concerns — search, entry metadata, ensemble download — sit on top as independent modules. The public facade in `__init__.py` re-exports a curated `__all__` list so users work with `from soursop import ped`.

The prerequisite for reading the diagram below: arrows mean "calls into", and the dashed arrow marks the boundary where PED data becomes a native SOURSOP object that flows onward into MDTraj-based analysis (see [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj)).

```mermaid
flowchart TB
    subgraph user["Your code"]
        U["from soursop import ped"]
    end
    subgraph facade["Public facade"]
        INIT["ped/__init__.py<br/>search · get_entry · load_ensemble<br/>get_ensemble_weights · get_ensemble_asset"]
    end
    subgraph service["Service layers"]
        S["search.py<br/>paging + criteria mapping"]
        E["entry.py<br/>PEDEntry · PEDEnsembleSummary<br/>PEDChainStats (frozen dataclasses)"]
        EN["ensemble.py<br/>load_ensemble · download_ensemble<br/>weights · assets"]
        I["identifiers.py<br/>parse · normalise · full_identifier"]
    end
    subgraph transport["Transport (stdlib only)"]
        H["_http.py<br/>get_json · get_bytes · PEDError<br/>PED_API_URL · DEFAULT_TIMEOUT=120s"]
    end
    subgraph remote["PED REST API"]
        API["https://deposition.proteinensemble.org/v1<br/>/entries · /entries/{id} · /entries/{id}/ensembles/{ens}/{asset}"]
    end
    subgraph soursopCore["SOURSOP core"]
        TRJ["SSTrajectory → MDTraj"]
    end
    U --> INIT
    INIT --> S & E & EN
    S --> E
    S & E & EN --> I
    S & E & EN --> H
    H --> API
    EN -.->|one frame per conformer| TRJ
```

Layer-by-layer, the responsibilities are:

| Layer | File | Responsibility |
|---|---|---|
| Facade | `soursop/ped/__init__.py` | Curated public API; imports from all service layers |
| Transport | `soursop/ped/_http.py` | URL building, GET requests, timeouts, error → `PEDError` translation |
| Identifiers | `soursop/ped/identifiers.py` | Parsing/normalising `PED00001` / `eNNN` identifiers |
| Search | `soursop/ped/search.py` | Criteria → query parameters, automatic pagination |
| Entry metadata | `soursop/ped/entry.py` | Typed, frozen dataclasses for entry/ensemble/chain records |
| Ensemble data | `soursop/ped/ensemble.py` | PDB download/extraction, caching, weights, per-ensemble assets |
| Core bridge | `soursop/sstrajectory.py` | `SSTrajectory` target for loaded ensembles |

Sources: [__init__.py](soursop/ped/__init__.py#L37-L78), [_http.py](soursop/ped/_http.py#L13-L28), [ensemble.py](soursop/ped/ensemble.py#L13-L31), [entry.py](soursop/ped/entry.py#L16-L21)

## The Identifier System

PED distinguishes two kinds of identifier: an **entry** — `PED` followed by five or more digits (e.g. `PED00001`) — which groups one or more ensembles deposited together, and an **ensemble** — `e` followed by three digits (e.g. `e001`) — which is only unique *within* its entry. The two are commonly written together as a full ensemble identifier such as `PED00001e001`. Every client function that needs an ensemble accepts either the full string, or an entry plus a separate `ensemble_id` argument. Parsing is deliberately forgiving: case and surrounding whitespace are ignored, `ensemble_id` accepts `"e001"`, `"E1"`, `"1"`, or the integer `1`, and `normalise_ensemble_id` canonicalises all of these to PED's `eNNN` form.

| Helper | Input → Output | Purpose |
|---|---|---|
| `normalise_ensemble_id(x)` | `"E2"`, `"2"`, or `2` → `"e002"` | Canonical `eNNN` form; rejects zero/negatives and bools |
| `parse_identifier(id, ensemble_id=None)` | `"ped00001E001"` → `("PED00001", "e001")` | Splits into entry + optional ensemble parts |
| `full_identifier(entry, ens)` | `("PED00001", 1)` → `"PED00001e001"` | Joins the two parts back into one string |

One behavior worth knowing: if an identifier already embeds an ensemble (`"PED00001e001"`) and a *conflicting* `ensemble_id` is also passed, `parse_identifier` raises an `SSException` rather than silently preferring one — ambiguity is treated as an error, not as a resolution rule. Malformed identifiers raise `SSException` (the SOURSOP-wide base exception), while network-level problems raise `PEDError`; the split lets callers distinguish "I asked for something nonsense" from "PED didn't answer".

Sources: [identifiers.py](soursop/ped/identifiers.py#L4-L22), [identifiers.py](soursop/ped/identifiers.py#L25-L62), [identifiers.py](soursop/ped/identifiers.py#L65-L123), [identifiers.py](soursop/ped/identifiers.py#L126-L147)

## Searching the Database

The search layer exposes two functions sharing identical criteria: `search()` returns plain identifier strings, while `search_entries()` returns fully parsed `PEDEntry` records. Keyword arguments map onto PED's own `/entries` query parameters through a fixed translation table — for example, `query` becomes PED's `free_text` parameter — and results are **paged through automatically** using `limit`/`offset` requests (100 entries per page by default, tunable via `page_size`), so callers never see pagination. The loop stops when a page comes back empty, `max_results` is reached, or the server-reported total count is exhausted, and it also tolerates a bare JSON list from PED with no pagination wrapper. A truly unfiltered search is expensive: PED holds over 25,000 entries (mostly AlphaFold and molecular-dynamics ensembles) and fetching them all takes several minutes, hence the `max_results` escape hatch.

| `search()` keyword | PED query parameter | Matches |
|---|---|---|
| `query` | `free_text` | Free text across the entry (e.g. `"alpha-synuclein"`, `"SAXS"`) |
| `protein_name` | `protein_name` | Protein name (e.g. `"Sic1"`) |
| `uniprot` | `uniprot_acc` | UniProt accession (e.g. `"P37840"`) |
| `term` | `term` | IDPO ontology term — a measurement or generation method (e.g. `"NMR"`) |
| `author` | `data_owner` | The *depositor*, not the paper's author list |
| `publication` | `publication_identifier` | PubMed ID or DOI |
| `publication_title` | `publication_html` | Publication title |
| `cross_ref` | `cross_ref` | Database cross-reference (DisProt, BMRB, …) |

Two of PED's server-side filters behave unexpectedly, and the client documents this rather than hiding it. First, `author` matches PED's *data owner* field (who deposited the entry), which is frequently not the publication's author — searching a paper author's name through `author` often finds nothing, while a free-text `query` for the same name works. Second, at the time of writing `cross_ref` triggers an HTTP 500 server error inside PED itself; the documented workaround is to search the identifier as free text, e.g. `ped.search("DP00631")`.

```python
from soursop import ped

ped.search("alpha-synuclein")                  # -> ['PED00024', ...]   (entry IDs)
ped.search(uniprot="P37840", ensembles=True)   # -> ['PED00024e001', ...] (ensemble IDs)
entries = ped.search_entries(query="SAXS", max_results=50)  # -> list[PEDEntry]
```

The `ensembles=True` flag on `search()` changes the *granularity* of results rather than the query: internally it runs the same entry search and then flattens every entry into its per-ensemble identifiers via `entry.identifiers`, yielding IDs ready to pass straight to `load_ensemble`.

Sources: [search.py](soursop/ped/search.py#L19-L31), [search.py](soursop/ped/search.py#L34-L104), [search.py](soursop/ped/search.py#L105-L153), [search.py](soursop/ped/search.py#L156-L229), [ped.rst](docs/modules/ped.rst#L32-L45)

## Entry Metadata: Typed Views Over Raw JSON

`get_entry(identifier)` fetches `/entries/{id}` and parses the JSON into a `PEDEntry` — a frozen dataclass exposing the fields users usually want: `entry_id`, `title`, `version`, `creation_date`, `authors`, `uniprot_accessions`, `protein_names`, `publication`, `ontology_terms`, `cross_references` (as `(database, identifier)` tuples from both entry-level and experimental cross-references), and `ensembles`. Crucially, the untouched JSON record is retained as the `raw` attribute, so nothing PED returns is ever inaccessible through the typed view.

The dataclasses form a small containment hierarchy, with two escape hatches that shortcut straight to loading:

```mermaid
classDiagram
    class PEDEntry {
        +str entry_id
        +str title
        +Tuple authors
        +Tuple uniprot_accessions
        +Tuple~PEDEnsembleSummary~ ensembles
        +Dict raw
        +from_json(data) PEDEntry$
        +ensemble(ensemble_id) PEDEnsembleSummary
        +load(ensemble_id, **kwargs) SSTrajectory
        +identifiers Tuple
    }
    class PEDEnsembleSummary {
        +str entry_id
        +str ensemble_id
        +Optional~int~ n_models
        +Tuple~PEDChainStats~ chains
        +Optional~bool~ only_ca
        +Dict ped_statistics
        +identifier str
        +load(**kwargs) SSTrajectory
    }
    class PEDChainStats {
        +str chain_name
        +Optional~str~ sequence
        +Optional~float~ rg_mean
        +Optional~float~ entropy_dssp_mean
        +Optional~float~ relative_asa_mean
    }
    PEDEntry "1" o-- "1..*" PEDEnsembleSummary : ensembles
    PEDEnsembleSummary "1" o-- "0..*" PEDChainStats : chains
```

Parsing is defensive in two directions. `from_json` tolerates missing fields because *search results omit fields that direct entry fetches include* (e.g. `version` is only present from `get_entry`), so the same parser serves both code paths. Ensemble parsing (`_parse_ensemble`) reads chain information from whichever of two locations the live API actually populates — PED's live API nests chain names, sequences, the Cα-only flag, and summary statistics under `ensemble_details`, while PED's API description shows per-chain statistics under `chains` — and merges both if present. The client also digs PED's own summary row out of `analysis.summary_dataframe`, preferring the row whose `ensemble_code` equals `"input_ensemble"`.

> [!TIP]
> Unit mismatch warning: `PEDEnsembleSummary.ped_statistics` reports distances in **nanometres** (as PED serves them), while SOURSOP observables computed from loaded coordinates are in **Ångströms**. Compare `ped_statistics["rg_mean"]` against `get_radius_of_gyration()` only after converting units (×10).

Convenience accessors round out the model: `entry.ensemble_ids` / `entry.identifiers` return tuple forms (`"e002"` / `"PED00001e002"`), `entry.ensemble(1)` does normalised lookup with a helpful error listing available ensembles, and both `PEDEntry.load()` and `PEDEnsembleSummary.load()` delegate to `load_ensemble` — `PEDEntry.load()` may omit the `ensemble_id` only if the entry contains exactly one ensemble, otherwise it raises an error that names the candidates.

Sources: [entry.py](soursop/ped/entry.py#L40-L120), [entry.py](soursop/ped/entry.py#L123-L168), [entry.py](soursop/ped/entry.py#L170-L239), [entry.py](soursop/ped/entry.py#L311-L376), [entry.py](soursop/ped/entry.py#L379-L391), [entry.py](soursop/ped/entry.py#L394-L453)

## Loading Ensembles as SSTrajectory

`load_ensemble` is the workhorse: it downloads the ensemble's multi-model PDB from `/entries/{id}/ensembles/{ens}/ensemble-pdb`, extracts valid PDB text, and constructs `SSTrajectory(path, path)` — the PDB file serves as *both* the trajectory and the topology argument, since a multi-model PDB contains coordinates and atom metadata in one file. Each conformer becomes one frame, and chains land in `traj.proteinTrajectoryList[0]` as usual. Because everything downstream is a standard `SSTrajectory`, PED ensembles feed directly into the full analysis stack (see [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein)). `load_ensemble` also guards its own keyword space: passing `trajectory_filename`, `pdb_filename`, or `TRJ` raises an `SSException`, since the client sets those itself.

The download path is intentionally paranoid, because PED's API description does not pin down the payload container. `_extract_pdb` accepts a plain PDB file, a gzip-compressed one (detected by the `\x1f\x8b` magic bytes), or a (possibly compressed) tar archive holding exactly one PDB member (detected via the `ustar` marker at byte offset 257). mmCIF payloads are explicitly rejected with a clear message — SOURSOP cannot read mmCIF yet — and any payload lacking `ATOM  `/`HETATM`/`MODEL` records fails validation. On disk, writes are **atomic**: the file is written to a temporary name and moved into place with `os.replace`, so an interrupted download can never leave a truncated PDB that a later call would silently reuse.

The prerequisite for the flowchart: the branch point is `cache_dir`. With `cache_dir=None` (default), the PDB is downloaded into a `TemporaryDirectory` that is *deleted immediately after reading*, so each `load_ensemble` call re-downloads. With a `cache_dir` given, the file persists and repeat calls are satisfied from disk (`download_ensemble` returns early if the file exists, unless `overwrite=True`).

```mermaid
flowchart TB
    A["load_ensemble('PED00001e001', cache_dir=...)"] --> B{"cache_dir given?"}
    B -- "No" --> C["download into TemporaryDirectory<br/>(deleted after read)"]
    B -- "Yes" --> D{"PEDxxxxxeNNN.pdb<br/>already in cache_dir?"}
    D -- "yes, overwrite=False" --> F["reuse file on disk"]
    D -- "no / overwrite=True" --> E["GET /entries/.../ensemble-pdb"]
    C --> E
    E --> G["_extract_pdb: gzip? tar? mmCIF? PDB?"]
    G --> H["atomic write: tmp file + os.replace"]
    H --> F
    F --> I["SSTrajectory(path, path, **kwargs)"]
    I --> J["one frame per conformer;<br/>proteinTrajectoryList ready"]
```

```python
from soursop import ped

# one-off: file is deleted after loading
traj = ped.load_ensemble("PED00001e001")
rg = traj.proteinTrajectoryList[0].get_radius_of_gyration()

# repeated analysis: keep the download
traj = ped.load_ensemble("PED00001e001", cache_dir="ped_data")

# metadata-first alternative
entry = ped.get_entry("PED00001")
traj2 = entry.ensemble("e001").load(cache_dir="ped_data")
```

> [!TIP]
> Always pass `cache_dir` when you will load the same ensemble more than once (iterative development, notebooks, batch scripts). The default temporary-file mode re-downloads tens of MB on every call — the generous 120-second `DEFAULT_TIMEOUT` exists precisely because ensemble downloads are large.

If you only need the raw file rather than a trajectory, `download_ensemble` saves it as `<directory>/PEDxxxxxeNNN.pdb` with the same extraction and atomic-write logic. Extra keyword arguments to `load_ensemble` are forwarded to the `SSTrajectory` constructor (e.g. `protein_grouping`, `extra_valid_residue_names`).

Sources: [ensemble.py](soursop/ped/ensemble.py#L88-L149), [ensemble.py](soursop/ped/ensemble.py#L152-L225), [ensemble.py](soursop/ped/ensemble.py#L228-L311), [ped.rst](docs/modules/ped.rst#L52-L55), [test_ped.py](soursop/tests/test_ped.py#L430-L452)

## Weighted Ensembles

Some PED ensembles are **weighted**: their conformers are not equally probable, and unbiased averages would misrepresent the ensemble. `get_ensemble_weights` fetches the per-conformer weights from the `weights` asset and returns a numpy array in model order, normalised to sum to 1 by default (`normalise=False` returns raw values); if PED has no weights for the ensemble — signaled by an HTTP 404 — the function returns `None`, meaning "uniformly weighted". Weight parsing is format-agnostic because PED has served several shapes: a JSON list of numbers, a JSON object with a `weights` list, a list of records each carrying a `weight` field, or delimited text with the weight in the last column (comment and header lines skipped). Weights that are negative or non-finite raise `PEDError` rather than propagating nonsense downstream.

The payoff is that the returned array drops straight into SOURSOP's standard `weights=` arguments — a deliberate seam with the frame-weighting system described in [Frame Weights System](14-frame-weights-system), and the same workflow exercised end-to-end in the demo notebook `demo_examples/ped_examples/07_weighted_ensembles_and_downloads.ipynb`:

```python
w = ped.get_ensemble_weights("PED00001e001")            # None if unweighted
rg = traj.proteinTrajectoryList[0].get_radius_of_gyration(weights=w)  # w=None -> unweighted
```

This contract is verified in the test suite: with equal weights, `get_radius_of_gyration(weights=w)` matches the plain `.mean()` of per-frame Rg, and all four weight payload formats parse to the same values.

Sources: [ensemble.py](soursop/ped/ensemble.py#L392-L440), [ensemble.py](soursop/ped/ensemble.py#L443-L501), [ped.rst](docs/modules/ped.rst#L57-L63), [test_ped.py](soursop/tests/test_ped.py#L455-L494)

## PED's Server-Side Analysis Assets

Beyond the coordinates themselves, PED's API exposes per-ensemble analysis files, and `get_ensemble_asset` fetches any of them by name from `/entries/{id}/ensembles/{ens}/{asset}`. The asset catalogue is codified in two module constants: `ENSEMBLE_ASSETS` (all 16 names, including `ensemble-pdb`, `ensemble-sample`, `weights`, DSSP consensus/data, Cβ deviations, clash counts, bond-angle/length geometry, Ramachandran and rotamer statistics, gyration chains/global, and Dmax chains/global) and `TABULAR_ASSETS` (the 13 analysis tables that accept a `response_format` of `'json'` or `'csv'`). Unknown asset names or formats raise `SSException` locally, before any network call. For bulk archiving, `download_all_data` fetches every asset for an ensemble as a single `<id>_all_data.tar.gz` (also cached on disk with the same overwrite rules).

Two honesty notes come straight from the code. At the time of writing, PED no longer serves most of these assets separately — for example the gyration and Dmax endpoints return 404 — so `get_ensemble_asset` is best understood as full API coverage rather than a guarantee that every asset resolves; the reliable path to PED's summary statistics is `PEDEnsembleSummary.ped_statistics` obtained via `get_entry`. And `dssp-consensus` uniquely accepts the `only_features` boolean parameter. If you want these server-side observables *recomputed locally* instead, SOURSOP's own forward models cover the same ground — DSSP/BBSEG in [Secondary Structure: DSSP and BBSEG](9-secondary-structure-dssp-and-bbseg) and Rg/dimensions in [Global Dimensions and Gyration Tensor](6-global-dimensions-and-gyration-tensor).

| Asset group | Names | Returned as |
|---|---|---|
| Structure | `ensemble-pdb`, `ensemble-sample` | raw bytes |
| Secondary structure | `dssp-consensus` (supports `only_features`), `dssp-data` | JSON or CSV |
| Geometry/validation | `cb-dev`, `clash`, `geom-angles`, `geom-bonds`, `geom-carbons`, `ramachandran`, `rotamer` | JSON or CSV |
| Dimensions | `gyration-chains`, `gyration-global`, `dmax-data`, `dmax-global` | JSON or CSV (often 404 today) |
| Weighting | `weights` | bytes → parsed by `get_ensemble_weights` |

Sources: [ensemble.py](soursop/ped/ensemble.py#L36-L70), [ensemble.py](soursop/ped/ensemble.py#L314-L389), [ensemble.py](soursop/ped/ensemble.py#L504-L560), [ped.rst](docs/modules/ped.rst#L64-L67)

## Errors, Timeouts, and Network Behavior

Every HTTP request SOURSOP makes to PED flows through a single `_request` function, which means error handling is uniform by construction. The request carries a `User-Agent` identifying soursop and its version, so PED can see client telemetry. Failures become `PEDError`, a subclass of the SOURSOP-wide `SSException` — catching `SSException` catches PED errors too — with a `status` attribute preserving the HTTP status code when the server responded at all. Client-side misuse (bad identifiers, unknown assets, ambiguous ensembles) raises plain `SSException` instead, giving callers a clean two-way split between local and remote failure modes.

| Situation | Exception | `status` |
|---|---|---|
| PED answered with 404 (no such entry/asset) | `PEDError` with targeted message | `404` |
| PED answered with any other HTTP error | `PEDError` with code and reason | `e.g. 500` |
| PED unreachable (DNS, connection, timeout) | `PEDError` with connection advice | `None` |
| Response is not valid JSON | `PEDError` from `get_json` | — |
| Malformed identifier / unknown asset | `SSException` (no network occurred) | — |

The timeout default is deliberately generous — `DEFAULT_TIMEOUT = 120.0` seconds — because ensemble downloads run to tens of MB; every public function accepts a `timeout=` override. The special-cased 404 path is the one place error handling becomes *semantics* rather than failure: `get_ensemble_weights` treats a 404 on the weights asset as "this ensemble is unweighted" and returns `None` rather than raising, which is what makes the `weights=` integration ergonomic.

Sources: [_http.py](soursop/ped/_http.py#L23-L51), [_http.py](soursop/ped/_http.py#L54-L88), [_http.py](soursop/ped/_http.py#L91-L132), [_http.py](soursop/ped/_http.py#L164-L198), [ssexceptions.py](soursop/ssexceptions.py#L25-L31), [ped.rst](docs/modules/ped.rst#L69-L72)

## How the Client Is Verified

The module ships with an offline test strategy: `soursop/tests/test_ped.py` replaces the network with a small `FakePED` server that answers requests in the shape PED's API describes, so identifier handling, pagination, container extraction, weight formats, and asset queries all run without internet access. A separate opt-in tier of `live` tests — activated only by setting `SOURSOP_PED_LIVE=1` — exercises `get_entry`, `search`, and `summary.load()` against the real PED server, including asserting that loaded frame counts match `PEDEnsembleSummary.n_models`. This two-tier pattern (deterministic offline coverage plus opt-in live verification) is detailed in [Testing and CI Practices](23-testing-and-ci-practices).

Sources: [test_ped.py](soursop/tests/test_ped.py#L1-L11), [test_ped.py](soursop/tests/test_ped.py#L455-L512), [test_ped.py](soursop/tests/test_ped.py#L514-L540)

## Where to Go Next

The client is the *ingestion* end of the pipeline; everything it produces feeds the analytical pages of this catalog. A natural reading progression from here:

- **Analyze what you loaded**: [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein) for the object model, then [Global Dimensions and Gyration Tensor](6-global-dimensions-and-gyration-tensor) and [Contact and Distance Maps](8-contact-and-distance-maps) for the standard ensemble observables.
- **Handle weighted PED ensembles correctly**: [Frame Weights System](14-frame-weights-system) explains how `weights=` propagates through analysis, and [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting) shows the reweighting workflow those weights plug into.
- **Worked PED notebooks**: the runnable walkthroughs live in `demo_examples/ped_examples/` (01 through 07, covering getting started, searching, one protein/many methods, dimensions, maps, local structure/NMR, and weighted ensembles + downloads), summarized under [Worked Examples and Notebooks](4-worked-examples-and-notebooks).
- **If you need local file formats instead of remote databases**: [Trajectory I/O and Format Handling](18-trajectory-i-o-and-format-handling) covers the same loading machinery from the filesystem side.