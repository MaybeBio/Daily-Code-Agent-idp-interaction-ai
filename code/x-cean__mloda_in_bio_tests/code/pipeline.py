"""The one place both entry points (main.py, cli.py) run the DAG from.

Each entry point only gathers an accession and a display name, its own way
(flags vs prompts); validation, output location, the mloda call and error
reporting live here so the two cannot drift apart.
"""

import logging
import re
import sys
from pathlib import Path

from bio_plugins import *  # noqa: F401,F403  registers every FeatureGroup
from bio_plugins._cache import set_refresh
from bio_plugins._output import set_output_dir
from bio_plugins.audit_extender import ComplianceAuditExtender
from mloda.user import PluginLoader, mloda

# UniProt's published accession format (uniprot.org/help/accession_numbers).
# Checked before any network call: a typo used to cost three HTTP requests
# and an 88-line traceback.
ACCESSION_RE = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)


class PipelineError(RuntimeError):
    """A run failed; the message is the root cause, not mloda's wrapper."""


def normalize_accession(text):
    """Upper-cased, stripped accession, or ValueError naming the problem."""
    accession = text.strip().upper()
    if not ACCESSION_RE.match(accession):
        raise ValueError(
            f"{text!r} is not a UniProt accession (expected e.g. P35637, "
            f"Q9Y6K9 or A0A023GPI8)."
        )
    return accession


def _root_cause(exc):
    """The original error message from inside the DAG.

    mloda re-raises plugin errors as Exception(traceback_text, message), with
    the message as "An error occurred: <original>\\nFull traceback: ...".
    """
    if len(exc.args) == 2 and isinstance(exc.args[1], str):
        message = exc.args[1]
        prefix = "An error occurred: "
        if message.startswith(prefix):
            return message[len(prefix):].split("\nFull traceback")[0].strip()
    return str(exc)


def run(accession, display_name=None, out_dir=".", refresh=False, debug=False):
    """Render the infographic for one accession; return the output path.

    display_name is the gene symbol when the user gave one. Without it the
    figure titles itself from the UniProt protein name and the file is named
    after the accession.
    """
    set_refresh(refresh)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    set_output_dir(out)

    PluginLoader.all()
    columns = {
        # gene_id names the output file and the figure title. It must never
        # reuse a produced feature name (uniprot_id), or the DAG acquires a
        # cycle; see CLAUDE.md "Known gotchas".
        "gene_id": [display_name or f"Protein_{accession}"],
        "uniprot_query": [accession],
    }
    # mloda logs every plugin error, full traceback included, to the root
    # logger before re-raising it, which lands on stderr through logging's
    # last-resort handler. The root cause is reported below instead, so give
    # the root logger a sink for the run. --debug keeps the original output.
    quiet = None if debug else logging.NullHandler()
    if quiet:
        logging.getLogger().addHandler(quiet)
    try:
        result = mloda.run_all(
            features=["protein_profile_infographic"],
            compute_frameworks=["PandasDataFrame"],
            api_data={"GeneData": columns},
            function_extender=[ComplianceAuditExtender()],
        )
    except Exception as exc:  # mloda wraps every plugin error in Exception
        if debug:
            raise
        raise PipelineError(_root_cause(exc)) from None
    finally:
        if quiet:
            logging.getLogger().removeHandler(quiet)
    return result[0]["protein_profile_infographic"].iloc[0]


def fail(message, hint=None, code=1):
    """Print a short error (and optional fix) to stderr and exit."""
    print(f"\nError: {message}", file=sys.stderr)
    if hint:
        print(hint, file=sys.stderr)
    sys.exit(code)
