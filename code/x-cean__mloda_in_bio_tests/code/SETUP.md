# Setup

## Quick start on a fresh machine

```bash
# Linux (Debian/Ubuntu)                         # the only step needing sudo
sudo apt install python3.12-venv default-jre
# macOS (Homebrew)
brew install python@3.12 openjdk

git clone git@github.com:x-cean/mloda_in_bio_tests.git
cd mloda_in_bio_tests
./setup.sh                                       # venv + deps + PScore data + tests
.venv/bin/python main.py --uniprot P35637        # writes Protein_P35637_molphase_profile.png
```

`setup.sh` is idempotent — re-run it any time.

## What the prerequisites are for

- **Python 3.12** — the dependency pins target it. `setup.sh` prefers `python3.12`
  over a bare `python3`, which is often newer (3.13 on many Macs). On Debian/Ubuntu
  the `python3.12-venv` package is needed because the system Python ships without
  `ensurepip`.
- **A Java runtime** — PLAAC (the PLD panel) is a Java program run as a subprocess.
  OpenJDK 8 and 21 are both verified working. On macOS, `/usr/bin/java` exists even
  with no JDK installed, so `setup.sh` checks that `java -version` actually runs.

No C compiler is needed: every pinned dependency ships a wheel or is pure Python.

## Manual setup (what setup.sh does)

```bash
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt

# PScore's database: 26 MB download, ~135 MB unpacked, deliberately not in git
curl -fL -o /tmp/pscore.tgz \
  https://cdn.elifesciences.org/articles/31486/elife-31486-code2-v2.tgz
tar -xzf /tmp/pscore.tgz -C /tmp
mv /tmp/SourceCodeS2/DBS vendor/pscore/DBS

.venv/bin/python -m pytest tests/     # 95 tests, ~13s
```

## Running

```bash
.venv/bin/python main.py --uniprot P35637     # exact accession, no lookup (recommended)
.venv/bin/python main.py FUS --organism 9606  # gene symbol + NCBI taxon id
.venv/bin/python main.py MORF8                # symbol alone, if unambiguous
.venv/bin/python cli.py                       # interactive, prompts for organism
```

Flags shared by both entry points:

- `--out DIR` — write the PNG and `mloda_audit_trace.log` to `DIR` (default: the CWD)
- `--refresh` — ignore cached API responses
- `--debug` — on failure, show mloda's full traceback instead of the two-line root cause

Accessions are checked against UniProt's format before any request, so a typo
fails immediately.

A bare symbol often matches many species — `FUS` alone resolves to reviewed entries
in human, mouse, fly, *E. coli* and more, so the run stops and prints the candidates
rather than guessing. Pass `--organism` or `--uniprot` to disambiguate.

Output: `<gene_id>_molphase_profile.png` and `mloda_audit_trace.log` in `--out`
(the CWD by default). A `--uniprot` run names the file `Protein_<accession>_...`.

## Network, cache, and degradation

The pipeline calls UniProt, MobiDB, and IUPred3, and runs PScore and PLAAC locally.
Raw responses and subprocess results are cached in `.mloda_cache/` (gitignored), so
only the first run per accession touches the network: a cold FUS run is ~13s, a warm
one under 2s.

If a source is unavailable the figure says so on the affected panel and the rest is
still drawn. Two exceptions are deliberate hard failures: both disorder sources down
(nothing left to draw on panel 1), and any residue-alignment mismatch (a silently
dropped panel would hide a broken mapping).

Skipping the PScore download or the JRE therefore costs you panel 2 or panel 3,
annotated on the figure — not the whole run.

## Vendored tools (not on PyPI)

- **PLAAC** — precompiled JAR (MIT) from https://github.com/whitehead/plaac, committed at `vendor/plaac/plaac.jar` with its license. Needs the JRE above.
- **PScore** — the Vernon et al. eLife 31486 supplement program, committed at `vendor/pscore/` with a `NOTICE` giving its source and citation; its `DBS` data directory is fetched by `setup.sh` (see above). Runs on Python 3 with numpy only.

## Continuous integration

`.github/workflows/tests.yml` runs the suite on every push and pull request,
with a JRE and the PScore database (cached after the first run), so the two
real-binary tests run there instead of skipping.

See CLAUDE.md for what each tool backs on the figure.
