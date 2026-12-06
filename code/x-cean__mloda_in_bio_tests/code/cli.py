"""Interactive single-protein run. See main.py for the scriptable version."""

import argparse
import sys

from pipeline import PipelineError, fail, normalize_accession, run
from bio_plugins.sequence import resolve_gene_symbol

# Short list for the organism prompt; anything else is entered as a raw
# NCBI taxon id. No filter is allowed but ambiguity then falls to the
# candidate picker below.
ORGANISMS = [
    ("9606", "Homo sapiens (human)"),
    ("10090", "Mus musculus (mouse)"),
    ("3702", "Arabidopsis thaliana"),
    ("559292", "Saccharomyces cerevisiae (S288C)"),
]


def ask(prompt):
    """input() that exits cleanly on EOF (piped or closed stdin)."""
    try:
        return input(prompt).strip()
    except EOFError:
        print("\nNo input available. Exiting.")
        sys.exit(1)


def print_banner():
    print("="*60)
    print("      Welcome to the MLODA Bio-Pipeline CLI")
    print("="*60)
    print("\nBefore we begin, a quick primer on Identifiers:")
    print(" - Gene Symbol (e.g. TP53): A friendly name given to a gene.")
    print("   (Our tool will try to find the canonical sequence for this).")
    print(" - UniProt ID  (e.g. P04637): A precise accession number for")
    print("   a *specific* protein sequence or isoform.\n")
    print("If you want exact physics profiles for a specific sequence variant,")
    print("we highly recommend using the UniProt ID directly.\n")
    print("-" * 60)


def ask_organism():
    print("\nOrganism filter (a bare symbol can match many species):")
    for i, (_, label) in enumerate(ORGANISMS, 1):
        print(f"{i}: {label}")
    print(f"{len(ORGANISMS) + 1}: Other (enter an NCBI taxon id)")
    print("Enter: no filter")

    choice = ask("\nOrganism [no filter]: ")
    if not choice:
        return None
    if choice.isdigit() and 1 <= int(choice) <= len(ORGANISMS):
        return ORGANISMS[int(choice) - 1][0]
    if choice == str(len(ORGANISMS) + 1):
        taxid = ask("NCBI taxon id: ")
        return taxid or None
    # Tolerate a raw taxon id typed directly at the first prompt.
    if choice.isdigit():
        return choice
    print("Unrecognized organism choice. Exiting.")
    sys.exit(1)


def resolve_symbol_interactive(symbol, organism_id):
    """Resolve a symbol to one accession, asking the user on ambiguity."""
    candidates = resolve_gene_symbol(symbol, organism_id)

    if not candidates:
        print(f"\nNo reviewed UniProt entry matches {symbol!r}"
              + (f" for organism_id {organism_id}." if organism_id else "."))
        sys.exit(1)

    if len(candidates) == 1:
        c = candidates[0]
        print(f"\nResolved {symbol} -> {c['accession']} "
              f"({c['organism']}: {c['name']})")
        return c["accession"]

    print(f"\n{symbol!r} matches {len(candidates)} reviewed entries"
          + (" (first 10 shown)" if len(candidates) == 10 else "") + ":")
    for i, c in enumerate(candidates, 1):
        print(f"{i}: {c['accession']:<10} {c['organism']:<35} {c['name']}")

    pick = ask("\nChoose an entry number: ")
    if not (pick.isdigit() and 1 <= int(pick) <= len(candidates)):
        print("Invalid choice. Exiting.")
        sys.exit(1)
    return candidates[int(pick) - 1]["accession"]


def main():
    parser = argparse.ArgumentParser(description="MLODA Bio-Pipeline CLI")
    parser.add_argument("--out", default=".",
                        help="directory for the PNG and audit log (default: .)")
    parser.add_argument("--refresh", action="store_true",
                        help="ignore cached API responses for this run")
    parser.add_argument("--debug", action="store_true",
                        help="show mloda's full traceback on failure")
    args = parser.parse_args()

    print_banner()

    print("Select input type:")
    print("1: Gene Symbol (e.g., FUS, TP53)")
    print("2: UniProt Accession ID (e.g., P04637)")

    choice = ask("\nEnter choice (1 or 2): ")
    if choice not in ("1", "2"):
        print("Invalid choice. Exiting.")
        sys.exit(1)

    identifier = ask("\nEnter the ID: ")
    if not identifier:
        print("ID cannot be empty. Exiting.")
        sys.exit(1)

    # Both paths end at an explicit accession: the symbol path resolves it
    # here so ambiguity is settled interactively rather than mid-pipeline.
    if choice == "1":
        organism_id = ask_organism()
        accession = resolve_symbol_interactive(identifier, organism_id)
        display_name = identifier
    else:
        try:
            accession = normalize_accession(identifier)
        except ValueError as exc:
            fail(str(exc))
        display_name = None

    print("\nExecuting MLODA pipeline...\n")
    try:
        path = run(accession, display_name, args.out, args.refresh, args.debug)
    except PipelineError as exc:
        fail(str(exc), "Rerun with --debug for the full traceback.")
    print(f"\nPipeline complete. Saved {path}")


if __name__ == "__main__":
    main()
