import logging
import time
from typing import Any, Set

from mloda.core.abstract_plugins.function_extender import Extender, ExtenderHook

from ._output import output_path

LOG_FILE = "mloda_audit_trace.log"

logger = logging.getLogger("MLODA_Audit")


def _ensure_handler() -> None:
    # Attached on first use, not at import: importing bio_plugins must not
    # create files or reconfigure the root logger (the old module-level
    # basicConfig call did both).
    # Re-pointed when the output directory changes between runs in one
    # process, so each run's trace lands beside its figure.
    path = str(output_path(LOG_FILE).resolve())
    for handler in list(logger.handlers):
        if getattr(handler, "baseFilename", None) != path:
            handler.close()
            logger.removeHandler(handler)
    if not logger.handlers:
        handler = logging.FileHandler(path)
        handler.setFormatter(
            logging.Formatter("%(asctime)s - %(name)s - %(levelname)s - %(message)s")
        )
        logger.addHandler(handler)
        logger.setLevel(logging.INFO)
        logger.propagate = False


class ComplianceAuditExtender(Extender):
    """
    An mloda Extender that automatically intercepts every feature calculation
    across the entire DAG to log execution times, data access, and lineage.
    """

    def wraps(self) -> Set[ExtenderHook]:
        # We want to hook in around feature calculations
        return {ExtenderHook.FEATURE_GROUP_CALCULATE_FEATURE}

    def __call__(self, func: Any, *args: Any, **kwargs: Any) -> Any:
        _ensure_handler()

        # __qualname__ carries the class, so the two groups living in
        # interactions.py produce distinct trace lines; __name__ alone is
        # "calculate_feature" for every node in the DAG.
        name = getattr(func, "__qualname__", func.__name__)

        logger.info(f"[START RUN] Executing {name} in {func.__module__}")
        started = time.perf_counter()

        result = func(*args, **kwargs)

        elapsed = time.perf_counter() - started
        try:
            rows = len(result)
        except TypeError:
            rows = "?"
        logger.info(
            f"[SUCCESS] {name} completed in {elapsed:.3f}s "
            f"returning {type(result).__name__} ({rows} rows)."
        )

        return result
