

This page documents the `cookiecutter/` directory: a one-command project generator that scaffolds a complete, ready-to-run NanoPulldown bait × prey screen. For beginners: **Cookiecutter** is a Python command-line tool that reads a `cookiecutter.json` file, asks you a series of questions, and renders a directory template — filling in `{{ ... }}` placeholders with your answers — before running optional Python "hooks" before and after generation. NanoPulldown uses this to turn a handful of answers (project name, baits, preys, options) into a full pipeline checkout plus your run-specific configuration.

Sources: [cookiecutter/README.md](cookiecutter/README.md#L1-L14), [cookiecutter.json](cookiecutter/cookiecutter.json#L1-L50)

## Generation Flow at a Glance

The template follows a strict pipeline: your answers are validated first, then only run-specific files are rendered, and finally a post-generation hook assembles the pipeline itself from the git checkout the template lives in. This design means the template never stores a second copy of the pipeline code — a new project always receives the pipeline exactly as it exists at the moment of generation, so the template can never go stale.

```mermaid
flowchart TD
    A["cookiecutter gh:EtienneReboul/NanoPulldown<br/>--directory cookiecutter"] --> B["cookiecutter.json<br/>prompts and defaults"]
    B --> C["Interactive prompts:<br/>name, baits, preys, options"]
    C --> D{"pre_gen_project.py<br/>validate answers"}
    D -- invalid --> E["ERROR list printed<br/>generation aborts"]
    D -- valid --> F["Render skeleton:<br/>README header, config_run.yaml,<br/>baits/preys lists, starter YAMLs"]
    F --> G["post_gen_project.py:<br/>copy pipeline from git checkout<br/>tracked files only"]
    G --> H["Adapt copies: append README,<br/>empty the pairs list"]
    H --> I["Stamp .nanopulldown-template.json<br/>source path + commit"]
    I --> J{"init_git yes?"}
    J -- yes --> K["git init + initial commit"]
    J -- no --> L["Print next-steps commands"]
    K --> L
```

Nothing from the source project's own work — its run overlays, pair lists, results, notebooks, or slides — is copied into your new project; you start from a clean slate containing only infrastructure plus your answers.

Sources: [cookiecutter/README.md](cookiecutter/README.md#L16-L29), [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L1-L9)

## Installing the Generator and Scaffolding a Project

Install cookiecutter with any of `pipx install cookiecutter`, `pip install cookiecutter`, or `conda install -c conda-forge cookiecutter`, then invoke the template either remotely from GitHub or from a local clone:

```bash
pipx install cookiecutter        # or: pip install / conda install -c conda-forge cookiecutter
cookiecutter gh:EtienneReboul/NanoPulldown --directory cookiecutter   # from GitHub
cookiecutter ~/projects/NanoPulldown/cookiecutter                     # or from a local checkout
```

The `--directory cookiecutter` flag matters because the template lives in a subdirectory of the pipeline repository, not at its root. To pin a specific pipeline version, add `cookiecutter --checkout <tag-or-branch>` when using the remote form.

> [!TIP]
> Run `cookiecutter` from the directory where you want the new project folder to appear — the hook resolves a relative local template path against your shell's current directory (`$PWD`), not the template's own location, and it always generates into `./<project_slug>/` relative to where you invoked the command.

Sources: [cookiecutter/README.md](cookiecutter/README.md#L3-L9), [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L20-L24), [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L63)

## The Interactive Prompts

Every question, its default, and its meaning are declared in `cookiecutter.json`. The derived fields (`project_slug`, `run_name`) are computed automatically from your free-text project name, so you typically only type the name and the protein lists. Each answer flows into the skeleton through `{{ cookiecutter.<variable> }}` placeholders — for example, your `run_name` becomes the suffix of `config_<run>.yaml`, `results_<run>/`, and the bait/prey list filenames.

| Variable | Prompt (what it asks) | Default | Lands in |
| --- | --- | --- | --- |
| `project_name` | Free-text project name | `My bait screen` | New project's README title |
| `project_slug` | Directory name (derived, lowercase) | derived from name | Folder name |
| `run_name` | Run name suffix (derived from slug) | derived | `config_<run>.yaml`, list files, output dirs |
| `author_name` / `author_email` | Contact (EBI's InterProScan API requires an e-mail) | placeholder values | README header, `config.local.yaml`, git identity fallback |
| `baits` | Bait specs, comma-separated | `Q9M548` | `configs/baits_<run>.txt` |
| `preys` | Prey specs, comma-separated | `Q9ZVD5, O22607` | `configs/preys_<run>.txt` |
| `organism_taxon` | NCBI taxon id (decoy pool, same-organism partners); 3702 = Arabidopsis | `3702` | `controls.decoys.organism` |
| `fragment_mode` | Cut baits/preys into domains (two-hybrid style)? | `no` | `fragments.enabled` |
| `positive_controls` | Add baits' known direct partners as positives? | `yes` | `controls.positives.enabled` |
| `decoys` | Add a matched decoy prey set? | `yes` | `controls.decoys.enabled` |
| `n_decoys` | Number of decoy preys | `500` | `controls.decoys.n` |
| `max_tokens` | ESFold2 total-residue limit per pair (memory grows ~quadratically) | `1050` | `esmfold2.max_tokens` |
| `figure_theme` | Report figure theme | `dark` | `report.figure_theme` |
| `docker_heavy_pool` | Concurrent minimize/PLIP jobs | `2` | `scheduling.docker_heavy_pool` |
| `init_git` | `git init` the new project? | `yes` | Post-hook behavior |

Sources: [cookiecutter.json](cookiecutter/cookiecutter.json#L2-L32), [cookiecutter.json](cookiecutter/cookiecutter.json#L33-L50)

The `fragment_mode`, `decoys`, and `positive_controls` answers toggle features explained in depth in [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting) and [Matched Decoy Set Design](14-matched-decoy-set-design); here it suffices to know they become plain `true`/`false` values in the generated run overlay.

Sources: [config_{{cookiecutter.run_name}}.yaml](cookiecutter/{{cookiecutter.project_slug}}/config_{{cookiecutter.run_name}}.yaml#L27-L39)

## Answer Validation (Pre-Generation Hook)

Before a single file is written, `hooks/pre_gen_project.py` checks your answers and aborts with a single consolidated error list if anything is malformed. Validation is all-or-nothing: nothing is generated on failure, so a typo can never leave a half-written project behind.

| Rule | Applies to | Check | Example rejection |
| --- | --- | --- | --- |
| Slug format | `project_slug`, `run_name` | `^[a-z0-9][a-z0-9_]*$` — lowercase letters, digits, underscore | `My-Screen!` |
| Whole numbers | `organism_taxon`, `n_decoys`, `max_tokens`, `docker_heavy_pool` | `isdigit()` | `3.5`, `five hundred` |
| Protein spec syntax | `baits`, `preys` | `^[A-Za-z0-9_.-]+(:\d+)?(:\d+-\d+)*$` — AlphaPulldown specs: `ID`, `ID:N`, `ID:start-stop`, `ID:N:start-stop` | `Q9M548;extra chunk` |
| Non-empty baits | `baits` | At least one item after splitting on `,` or `;` | empty string |

Sources: [pre_gen_project.py](cookiecutter/hooks/pre_gen_project.py#L1-L13), [pre_gen_project.py](cookiecutter/hooks/pre_gen_project.py#L14-L29)

## What the Scaffold Produces

After validation, cookiecutter renders the skeleton inside a new `<project_slug>/` directory. The template's own directory holds remarkably little — just the files that differ per run:

```text
my_bait_screen/                        # {{cookiecutter.project_slug}}/
├── README.md                          # your header + run table, then the pipeline README appended
├── config_<run>.yaml                  # the run overlay (see below)
├── configs/
│   ├── baits_<run>.txt                # rendered from your baits answer
│   ├── preys_<run>.txt                # rendered from your preys answer
│   ├── protein_names.yaml             # empty starter: display-name overrides
│   └── fragment_domains.yaml          # empty starter: hand-curated domain cuts
├── .nanopulldown-template.json        # provenance stamp (written by the hook)
└── Snakefile, config.yaml, src/, envs/, report/, ...   # copied by the hook
```

Sources: [cookiecutter/README.md](cookiecutter/README.md#L16-L22), [get_repo_structure on cookiecutter/{{cookiecutter.project_slug}}](cookiecutter/{{cookiecutter.project_slug}})

The bait and prey lists are rendered directly from your comma-separated answers using a Jinja loop that accepts both `,` and `;` as separators and writes one protein spec per line, with a syntax reminder comment at the top. The two starter YAML files ship as empty dictionaries (`{}`) with worked examples in comments: `protein_names.yaml` for overriding report display names (e.g. `Q9LMA8: {short: JAZ1}`), and `fragment_domains.yaml` for pinning exact domain coordinates when a published two-hybrid construct set must be reproduced.

Sources: [baits_{{cookiecutter.run_name}}.txt](cookiecutter/{{cookiecutter.project_slug}}/configs/baits_{{cookiecutter.run_name}}.txt#L1-L5), [protein_names.yaml](cookiecutter/{{cookiecutter.project_slug}}/configs/protein_names.yaml#L1-L7), [fragment_domains.yaml](cookiecutter/{{cookiecutter.project_slug}}/configs/fragment_domains.yaml#L1-L11)

### The Run Overlay: `config_<run>.yaml`

The heart of the scaffold is the **run overlay** — a small YAML file that is deep-merged on top of the pipeline's shared `config.yaml` (plus your private `config.local.yaml`), letting every run live side by side in one project. You select it explicitly with `nanopulldown --run-config` or the `NANOPULLDOWN_RUN_CONFIG` environment variable, and any `config.yaml` key can be overridden in it.

| Overlay key | Set from prompt | Purpose |
| --- | --- | --- |
| `run_name` | `run_name` | Names the run everywhere (results, logs, reports) |
| `dirs.annotation/postproc/reports/logs` | derived | Per-run directories: `data/annotation_<run>/`, `results_<run>/`, `reports_<run>/`, `logs_<run>/` |
| `inputs.baits` / `inputs.preys` | `baits` / `preys` | Points the input resolver at your list files |
| `pairs_file` | derived | `configs/pairs_<run>.txt` — written by `inputs expand` for the Snakefile |
| `fragments.enabled` | `fragment_mode` | Domain-cutting on/off |
| `controls.positives.enabled` | `positive_controls` | Known direct partners as positive controls |
| `controls.decoys.enabled` / `.n` / `.organism` | `decoys`, `n_decoys`, `organism_taxon` | Matched decoy set and its taxon pool |
| `esmfold2.max_tokens` | `max_tokens` | Residue cap per pair (folding memory limit) |
| `scheduling.docker_heavy_pool` | `docker_heavy_pool` | Concurrent minimize/PLIP job slots |
| `report.figure_theme` | `figure_theme` | `dark` or `light` report figures |

The overlay also embeds a caution: the default decoy pool contains compartments a nuclear bait never reaches, including PLANT terms (chloroplast stroma, thylakoid lumen) — if your screen is not Arabidopsis, review `controls.decoys.compartments` in `config.yaml`.

Sources: [config_{{cookiecutter.run_name}}.yaml](cookiecutter/{{cookiecutter.project_slug}}/config_{{cookiecutter.run_name}}.yaml#L1-L13), [config_{{cookiecutter.run_name}}.yaml](cookiecutter/{{cookiecutter.project_slug}}/config_{{cookiecutter.run_name}}.yaml#L19-L39), [config_{{cookiecutter.run_name}}.yaml](cookiecutter/{{cookiecutter.project_slug}}/config_{{cookiecutter.run_name}}.yaml#L41-L49)

## Inside the Post-Generation Hook

`hooks/post_gen_project.py` is where a handful of template files become a complete project. It first locates the repository root containing the template (`git rev-parse --show-toplevel`), lists all git-tracked files, records the current commit hash, and checks whether the checkout has uncommitted modifications — failing with a clear error if the template does not live inside a git checkout of the pipeline.

Sources: [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L52-L61)

Each tracked file is then routed through a three-way filter:

| Filter | Members | Effect |
| --- | --- | --- |
| `INCLUDE` (patterns) | `Snakefile`, `pyproject.toml`, `config.yaml`, `config.local.yaml.example`, `.gitignore`, `README.md`, `src/*`, `envs/*`, `report/*`, `configs/_schema.md`, `configs/curated_domains.yaml` | Candidate for copying |
| `KEEP` (never overwrite) | `config.local.yaml`, `configs/protein_names.yaml`, `configs/fragment_domains.yaml` | Already rendered by the template; skips the copy |
| `EXCLUDE` (source-project artifacts) | `envs/esmfold2_notebook.yaml`, `envs/presentation.yaml` | Notebooks/slides of the source project — never copied |

Three files receive special treatment: `README.md` is *appended* to (your header stays on top, the full pipeline documentation follows after a `---` divider), `config.yaml` has its `pairs:` block rewritten to an empty list — because a run's pairs come from its overlay's `pairs_file`, not from the shared config — and everything else is copied verbatim with `shutil.copy2`.

Sources: [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L29-L35), [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L42-L49), [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L62-L76)

Finally, the hook writes the provenance stamp `.nanopulldown-template.json` (source path, commit, `uncommitted_changes` flag), optionally initializes a git repository with an initial commit — using your global git identity if one is set, otherwise falling back to the author name/e-mail you entered — and prints the exact next-steps commands personalized with your run name.

Sources: [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L78-L101)

## Version Pinning and Provenance

Every generated project carries `.nanopulldown-template.json`, recording exactly which pipeline snapshot it was built from:

```json
{ "source": "/path/to/NanoPulldown", "commit": "<full sha>", "uncommitted_changes": false }
```

This answers "which pipeline version produced these results?" months later. When scaffolding from GitHub, `cookiecutter --checkout <tag-or-branch>` generates the project from a different release of the template — and therefore of the pipeline — while a local scaffold simply inherits whatever commit is currently checked out (the stamp's `uncommitted_changes: true` warns you when that checkout was dirty).

Sources: [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L54-L57), [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L78-L81), [cookiecutter/README.md](cookiecutter/README.md#L24-L29)

> [!TIP]
> Your contact e-mail is not optional decoration: EBI's InterProScan API rejects annotation requests without one, which is exactly why the hook copies `config.local.yaml.example` into your project with the e-mail prompt's answer pre-filled as the default, and why the generated README's table marks `config.local.yaml` as the place for "your contact e-mail (gitignored)".

Sources: [cookiecutter.json](cookiecutter/cookiecutter.json#L37), [config.local.yaml.example](config.local.yaml.example#L6-L8), [README.md (template)](cookiecutter/{{cookiecutter.project_slug}}/README.md#L10)

## First Commands in Your New Project

The hook closes by printing a personalized command sequence — the same steps appear in your project's README. Follow them in order:

| Step | Command | What it does |
| --- | --- | --- |
| 1 | `conda env create -f envs/controller.yaml && conda activate nanopulldown && pip install -e .` | Creates the controller environment once; puts the `nanopulldown` CLI on PATH |
| 2 | `nanopulldown --run-config config_<run>.yaml inputs expand --dry-run` | Previews pair counts without writing (needs internet) |
| 3 | `nanopulldown --run-config config_<run>.yaml inputs expand` | Resolves baits/preys/controls and writes the pair list to `pairs_file` |
| 4 | `NANOPULLDOWN_RUN_CONFIG=config_<run>.yaml snakemake --use-conda --cores 4 --resources gpu=1 docker_heavy=<N>` | Folds and analyses everything |

Step 4 deserves emphasis: `--resources gpu=1` is required, not optional — it caps ESMFold2-Fast at one ~25 GB model in memory at a time, and omitting it risks an out-of-memory crash. The full rationale and safe-invocation patterns are covered in [Launching Long Runs Safely](4-launching-long-runs-safely); what `inputs expand` builds is detailed in [CLI Command Reference](23-cli-command-reference) and [Configuration Reference](22-configuration-reference).

Sources: [post_gen_project.py](cookiecutter/hooks/post_gen_project.py#L93-L101), [README.md (template)](cookiecutter/{{cookiecutter.project_slug}}/README.md#L13-L30)

## Where to Go Next

A suggested reading path from here: if you have not yet run the pipeline directly, [Quick Start](2-quick-start) shows the manual equivalent of what the template just automated. Before launching real screens, read [Launching Long Runs Safely](4-launching-long-runs-safely) for GPU and cluster hygiene. When you start customizing your scaffold, [Pair Specification Schema](11-pair-specification-schema) explains the `ID | ID:N | ID:start-stop` syntax the template validated for you, and [Configuration Reference](22-configuration-reference) documents every key your run overlay can override.
