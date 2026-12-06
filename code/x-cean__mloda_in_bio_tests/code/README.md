# Phase-separation profile viewer

[![tests](https://github.com/x-cean/mloda_in_bio_tests/actions/workflows/tests.yml/badge.svg)](https://github.com/x-cean/mloda_in_bio_tests/actions/workflows/tests.yml)

Give it one protein (a gene symbol or a UniProt accession) and it draws a
single figure of the sequence features linked to liquid-liquid phase
separation: disorder, prion-like domains, pi-pi contacts, charge, hydropathy,
and sequence complexity, all on one residue axis.

The pipeline is a DAG of [mloda](https://github.com/mloda-ai/mloda) feature
groups. Nothing wires the steps together by hand: each plugin declares which
features it provides and which it needs, and mloda resolves the order.

![FUS phase-separation profile](https://github.com/x-cean/mloda_in_bio_tests/raw/HEAD/docs/FUS_profile.png)

*FUS (P35637). The long N-terminal prion-like domain (PLAAC ≈ 1 over residues
1–240) and the folded RRM and zinc finger (gray, low disorder, low PLD) read
straight down the columns.*

## Quick start

```bash
git clone https://github.com/x-cean/mloda_in_bio_tests.git
cd mloda_in_bio_tests
./setup.sh                                   # venv, dependencies, PScore data, tests
.venv/bin/python main.py --uniprot P35637    # writes Protein_P35637_molphase_profile.png
```

Prerequisites are Python 3.12 and a Java runtime (for PLAAC). See
[SETUP.md](https://github.com/x-cean/mloda_in_bio_tests/blob/HEAD/SETUP.md) for Linux and macOS details.

```bash
.venv/bin/python main.py FUS --organism 9606           # gene symbol + NCBI taxon id
.venv/bin/python main.py --uniprot P04637 --out figs/  # choose the output directory
.venv/bin/python cli.py                                # interactive, resolves ambiguity
```

A bare symbol such as `FUS` matches reviewed entries in many species. The run
stops and lists them instead of guessing; pass `--organism` or `--uniprot`.

## What each panel is

Every panel comes from a published method or an exact formula. Nothing is
fabricated to fill a gap: if a source is unavailable the panel says so.

| Panel | Source |
|---|---|
| Feature track | UniProt curated features (Pfam via MobiDB as a cross-check) |
| Disorder | MobiDB-lite consensus and IUPred3-long; their disagreement is shaded |
| PLD | **PLAAC**, Lancaster *et al.*, *Bioinformatics* 2014 (authors' JAR) |
| Pi-Pi | **PScore**, Vernon *et al.*, *eLife* 2018 (authors' program) |
| NCPR / FCR | net and total charge per 10-residue window (Das & Pappu convention) |
| Hydropathy | Kyte & Doolittle 1982, window 21 |
| Entropy | Shannon entropy, window 21, with curated SEG low-complexity regions |
| Header | **localCIDER** κ, Ω, FCR and Das-Pappu region (Holehouse *et al.* 2017) |

Gray shading marks folded domains through every row, and the tan rule along
each panel's top edge marks AlphaFold high-confidence (pLDDT) regions.

The figure deliberately gives **no verdict** on whether a protein phase
separates. It reports measurements, each traceable to its source.

## How it works

```
gene_id / uniprot_query
  └─ ProteinSequence ── sequence, UniProt annotation
       ├─ DomainTrack ─────── feature track
       ├─ MolPhaseFeatures ── disorder, NCPR, FCR, entropy, MobiDB marks
       ├─ PScore ──────────── pi-pi profile + whole-protein score
       ├─ Plaac ───────────── prion-like domain posterior
       ├─ Interactions ────── hydropathy
       ├─ ChargePattern ───── κ, Ω, FCR, Das-Pappu region
       └─ Infographic ──────── PNG
```

```python
mloda.run_all(features=["protein_profile_infographic"], ...)
```

Asking for that one feature makes mloda walk the graph backwards and run only
what it needs. Adding a panel means adding a `FeatureGroup` subclass; there is
no pipeline wiring to edit. An mloda `Extender` times every node into
`mloda_audit_trace.log`.

Remote responses (UniProt, MobiDB, IUPred3) and tool output are cached in
`.mloda_cache/`. A cold run takes about 15–30 s depending on the network; a
cached run takes about 2 s. `--refresh` ignores the cache.

## Design choices worth knowing

- **Residue alignment is checked, never assumed.** PScore numbers residues
  from the second position, PLAAC from the first. Both outputs are verified
  letter by letter against the sequence, and a mismatch raises instead of
  silently shifting a curve.
- **Missing data is loud.** One disorder source down: that curve is dropped and
  the panel says so. Both down: the run fails. Non-standard residues (`U`,
  `X`, `B`) skip only the tools that cannot score them, with the reason on the
  panel.
- **Every panel has a reference line** (0.5, zero, the Das-Pappu thresholds,
  or the whole-protein PScore), so no curve is shown without a scale to read it
  against.
- **Every window size is printed on the figure.** Windows truncate at the
  termini instead of zero-padding.

## Tests

```bash
.venv/bin/python -m pytest tests/
```

Around 95 tests cover the residue mapping of each external tool, failure
handling, a DAG contract (every provided feature is consumed and every input
has exactly one provider), and figure layout invariants. The tests use no
network; the two that run the real PScore and PLAAC binaries skip when those
are not installed.

## Before and after

[`docs/before/`](https://github.com/x-cean/mloda_in_bio_tests/blob/HEAD/docs/before) keeps the first version of the figure for
comparison. It used composition heuristics for PLD and pi-pi, a homemade
disorder curve, and no feature track.

## License

MIT for this repository's code; see [LICENSE](https://github.com/x-cean/mloda_in_bio_tests/blob/HEAD/LICENSE). The vendored tools keep
their own terms: PLAAC is MIT ([vendor/plaac/LICENSE.TXT](https://github.com/x-cean/mloda_in_bio_tests/blob/HEAD/vendor/plaac/LICENSE.TXT)),
and PScore is the *eLife* supplementary code ([vendor/pscore/NOTICE](https://github.com/x-cean/mloda_in_bio_tests/blob/HEAD/vendor/pscore/NOTICE)).
