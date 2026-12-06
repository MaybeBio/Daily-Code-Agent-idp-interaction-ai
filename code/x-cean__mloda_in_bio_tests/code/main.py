"""Non-interactive single-protein run. See cli.py for the guided version.

    python main.py --uniprot P35637            # exact, no lookup, recommended
    python main.py FUS --organism 9606         # symbol + NCBI taxon id
    python main.py MORF8                       # symbol alone (must be unambiguous)
    python main.py FUS --organism 9606 --out figures/
"""

import argparse

from pipeline import PipelineError, fail, normalize_accession, run
from bio_plugins.sequence import AmbiguousGeneError, resolve_gene_symbol


def resolve(gene, organism_id):
    """Symbol -> the single matching reviewed accession, or exit with the list.

    Resolved here rather than inside the DAG so an ambiguity reaches the user
    as the candidate list, not as an exception mloda has wrapped.
    """
    candidates = resolve_gene_symbol(gene, organism_id)
    if not candidates:
        fail(f"No reviewed UniProt entry matches {gene!r}"
             + (f" for organism_id {organism_id}." if organism_id else "."),
             code=2)
    if len(candidates) > 1:
        fail(str(AmbiguousGeneError(gene, candidates)),
             "Rerun with --organism <taxid> or --uniprot <accession>.", code=2)
    c = candidates[0]
    print(f"Resolved {gene} -> {c['accession']} ({c['organism']}: {c['name']})")
    return c["accession"]


def main():
    parser = argparse.ArgumentParser(
        description="Generate a phase-separation infographic for one protein."
    )
    parser.add_argument("gene", nargs="?", help="gene symbol, e.g. FUS")
    parser.add_argument("--uniprot", help="UniProt accession, e.g. P35637")
    parser.add_argument("--organism", help="NCBI taxon id, e.g. 9606 for human")
    parser.add_argument("--out", default=".",
                        help="directory for the PNG and audit log (default: .)")
    parser.add_argument("--refresh", action="store_true",
                        help="ignore cached API responses")
    parser.add_argument("--debug", action="store_true",
                        help="show mloda's full traceback on failure")
    args = parser.parse_args()

    if not args.gene and not args.uniprot:
        parser.error("give a gene symbol or --uniprot ACCESSION")

    if args.uniprot:
        try:
            accession = normalize_accession(args.uniprot)
        except ValueError as exc:
            fail(str(exc), code=2)
    else:
        accession = resolve(args.gene, args.organism)

    print(f"Running the mloda pipeline for {accession}...", flush=True)
    try:
        path = run(accession, args.gene, args.out, args.refresh, args.debug)
    except PipelineError as exc:
        fail(str(exc), "Rerun with --debug for the full traceback.")
    print(f"Saved {path}")


if __name__ == "__main__":
    main()
