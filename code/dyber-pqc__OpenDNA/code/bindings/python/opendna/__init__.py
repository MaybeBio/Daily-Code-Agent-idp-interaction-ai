"""OpenDNA from Python, for the notebook this work usually happens in.

    >>> import opendna
    >>> run = opendna.disorder({"ubiquitin": "MQIFVKTLTGK..."})
    >>> run.frame.head()
    >>> run.manifest["head"]["build"]

This drives the `opendna` command-line tool rather than binding to the Rust
library. That is a deliberate first step, not a shortcut around a harder one:
the command-line path is the one with the exit-code contract, the model
verification and the run manifest already tested around it, and shelling out
inherits all three. A compiled extension would mean a wheel per platform and a
second code path to keep honest, for the same four predictions.

What it adds over calling the binary yourself is that **the provenance comes
back with the numbers**. A `DataFrame` that has lost which build produced it is
how a prediction turns into a fact in a spreadsheet; every result here carries
its manifest and its limitations, `Run.cite()` prints what a methods section
needs, and `Run.frame` writes all of it into `frame.attrs["opendna"]` so that
the frame still knows where it came from after it has been passed to somebody
else's function.

Nothing here estimates anything. A missing head raises, exactly as the
command-line tool exits 3, because the alternative is a plausible number from
no model.

## The cost of driving a binary

Each call starts a process and loads the embedding model, which is most of a
second before any sequence is embedded. So this is shaped for batches: pass a
thousand sequences in one call rather than calling it a thousand times. That
is how the command-line tool is built to be used too, and `checkpoint=` exists
for runs long enough that losing one would matter.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

__all__ = [
    "Run",
    "Head",
    "Structure",
    "OpenDnaError",
    "ToolMissing",
    "HeadMissing",
    "InputRejected",
    "predict",
    "disorder",
    "burial",
    "solubility",
    "stability",
    "fold",
    "humanness",
    "Humanness",
    "installed",
    "models",
    "selftest",
    "binary",
    "version",
    "TASKS",
]

#: The four heads. `stability` additionally needs `mutations`.
TASKS = ("disorder", "burial", "solubility", "stability")

# The command-line tool's contract, which this mirrors rather than reinvents.
_EXIT_USAGE = 2
_EXIT_INSTALL = 3
_EXIT_INPUT = 4
_EXIT_CHECKS = 5


class OpenDnaError(RuntimeError):
    """Anything OpenDNA refused to do."""


class ToolMissing(OpenDnaError):
    """The `opendna` binary could not be found."""


class HeadMissing(OpenDnaError):
    """A trained head is not installed, or does not verify."""


class InputRejected(OpenDnaError):
    """The sequences or mutations were not acceptable."""


def binary() -> str:
    """Where the `opendna` executable is.

    `OPENDNA_BIN` wins, then whatever is on the path. Raises rather than
    guessing, because a wrong binary would produce numbers from the wrong
    build.
    """
    explicit = os.environ.get("OPENDNA_BIN")
    if explicit:
        if not Path(explicit).is_file():
            raise ToolMissing(f"OPENDNA_BIN points at {explicit}, which is not a file")
        return explicit
    found = shutil.which("opendna")
    if found:
        return found
    raise ToolMissing(
        "no `opendna` on PATH. Take a build from "
        "https://github.com/dyber-pqc/OpenDNA/releases, or set OPENDNA_BIN to one."
    )


def version() -> str:
    """The version of the binary being driven.

    Worth recording beside a result: this package's version says which wrapper
    ran, and that one says which predictions it got.
    """
    return _run(["--version"]).strip()


@dataclass
class Head:
    """One installed head, as the lockfile pins it."""

    #: Which property it predicts.
    task: str
    #: The head's own version, which is not the project's.
    version: str
    #: Identifies the exact weights, configuration and training data.
    build: str
    #: The digest `opendna models` checks the weights against.
    weights_sha256: str

    def __repr__(self) -> str:
        return f"<Head {self.task} v{self.version} build={self.build}>"


@dataclass
class Structure:
    """One folded structure, and the engine that produced it."""

    #: The name from the FASTA header.
    name: str
    #: The written PDB file.
    path: Path
    #: The sequence that was folded.
    sequence: str
    #: Which engine ran, at which version, with which digest and command line.
    manifest: dict[str, Any] = field(default_factory=dict)

    @property
    def engine(self) -> str | None:
        """Which engine produced this, as the manifest records it."""
        engine = self.manifest.get("engine") or {}
        return engine.get("name") or engine.get("engine")

    @property
    def text(self) -> str:
        """The PDB file's contents."""
        return self.path.read_text(encoding="utf-8")

    def __repr__(self) -> str:
        return f"<Structure {self.name} from {self.engine or 'an unrecorded engine'}>"


@dataclass
class Humanness:
    """How often each peptide of a sequence occurs in human repertoires.

    Not a prediction and not a `Run`: no model ran and nothing was estimated,
    so there is no head, no device and no interval. Every number is a count of
    donors in the table named here, and the table is the whole of what decides
    what the numbers mean.
    """

    #: One entry per sequence: identity, rare stretches, and windows if asked.
    results: list[dict[str, Any]]
    #: Which threshold the identity was computed at.
    stringency: str
    #: The table: donors, peptides, and the smallest prevalence it can express.
    table: dict[str, Any] = field(default_factory=dict)
    #: Whether per-window detail was requested and is present.
    windows_included: bool = False
    #: What a count of donors does and does not say. Carried, not optional.
    limitations: list[str] = field(default_factory=list)
    #: The run manifest, when the result was written to a file.
    manifest: dict[str, Any] = field(default_factory=dict)

    @property
    def donors(self) -> int:
        """How many donors the table counts.

        A table of n donors can express n+1 prevalences, so this is the bound
        on what any threshold here can mean.
        """
        return int(self.table.get("donors", 0))

    @property
    def smallest_expressible_prevalence(self) -> float:
        """The floor on what a prevalence can say, which is 1/donors.

        A threshold finer than this is refused by the tool rather than
        reported, because it would be a number nothing measured.
        """
        return float(self.table.get("smallest_expressible_prevalence", 0.0))

    def identity(self, name: str) -> float | None:
        """The fraction of windows at or above the threshold, for one sequence.

        `None` where it could not be evaluated, which is not zero: zero would
        say the sequence looks unlike a human antibody, and that is not what
        was measured.
        """
        for result in self.results:
            if result.get("name") == name:
                return result.get("identity")
        raise KeyError(name)

    def stretches(self, name: str) -> list[dict[str, Any]]:
        """The runs of consecutive windows below the threshold.

        These are the answer the measure can give: which stretches of the
        sequence are unlike anything in the table, and therefore where a
        humanising mutation goes. A single percentage is not.
        """
        for result in self.results:
            if result.get("name") == name:
                return result.get("rare_stretches", [])
        raise KeyError(name)

    @property
    def frame(self):
        """The rare stretches as a pandas `DataFrame`, one row per stretch.

        Not the windows: nine overlapping windows over one unusual CDR are one
        finding, and a frame of windows reports it nine times at the same
        floor. `window_frame()` is there when the per-window detail is what is
        wanted.
        """
        rows = []
        for result in self.results:
            for stretch in result.get("rare_stretches", []):
                rows.append({"name": result.get("name"), **stretch})
        return self._frame(rows)

    def window_frame(self):
        """Every scored window, one row each.

        Needs `all_windows=True` on the call, and raises rather than returning
        an empty frame if it was not asked for — an empty frame here would read
        as "no windows", which is a different claim.
        """
        if not self.windows_included:
            raise OpenDnaError(
                "per-window detail was not requested. Pass all_windows=True. "
                "An empty frame here would read as 'no windows found', which is "
                "not what happened."
            )
        rows = []
        for result in self.results:
            for window in result.get("windows") or []:
                rows.append({"name": result.get("name"), **window})
        return self._frame(rows)

    def _frame(self, rows: list[dict[str, Any]]):
        try:
            import pandas
        except ImportError as error:  # pragma: no cover - environment-dependent
            raise OpenDnaError(
                "pandas is not installed. `pip install pandas`, or use `.results`."
            ) from error
        frame = pandas.DataFrame(rows)
        frame.attrs["opendna"] = {
            "measure": "humanness",
            "stringency": self.stringency,
            "table": self.table,
            "limitations": list(self.limitations),
            "manifest": self.manifest,
            "citation": self.cite(),
        }
        return frame

    def cite(self) -> str:
        """What a methods section has to say about this measurement."""
        out = (
            f"9-mer human peptide prevalence (OASis, Prihoda et al. 2022) against a "
            f"table of {self.donors} donors, reported at the {self.stringency} threshold"
        )
        digest = (self.manifest.get("table") or {}).get("sha256")
        if digest:
            out += f", table sha256 {digest[:16]}"
        out += (
            ".\n\nNo model was run: every value is a count of donors whose repertoire "
            "contains that exact peptide."
        )
        if self.limitations:
            out += "\n\nStated limitations:\n"
            out += "\n".join(f"  - {limitation}" for limitation in self.limitations)
        return out

    def __len__(self) -> int:
        return len(self.results)

    def __repr__(self) -> str:
        return f"<Humanness: {len(self.results)} sequences against {self.donors} donors at the {self.stringency} threshold>"


@dataclass
class Run:
    """One prediction, with everything needed to say where it came from."""

    #: Which property was predicted.
    task: str
    #: The rows, as dictionaries. Keys are the command-line tool's columns.
    rows: list[dict[str, Any]]
    #: The run manifest: input and output digests, head build, device, licence.
    #: Empty only if the manifest was suppressed.
    manifest: dict[str, Any] = field(default_factory=dict)
    #: The model card's limitations, carried so they cannot be left behind.
    limitations: list[str] = field(default_factory=list)
    #: The head's own version string.
    head_version: str = ""
    #: The embedding model the head reads.
    embedding_model: str = ""
    #: What it ran on.
    device: str = ""

    @property
    def frame(self):
        """The rows as a pandas `DataFrame`, with the provenance attached.

        `frame.attrs["opendna"]` carries the manifest, the limitations and the
        citation. That is the whole reason this package exists: a frame handed
        to somebody else's function still knows which build produced it, and
        `attrs` is the one place pandas preserves across a copy.

        Raises if pandas is not installed, rather than being a hard dependency
        of a package whose job is to run a binary.
        """
        try:
            import pandas
        except ImportError as error:  # pragma: no cover - environment-dependent
            raise OpenDnaError(
                "pandas is not installed. `pip install pandas`, or use `.rows`."
            ) from error
        frame = pandas.DataFrame(self.rows)
        # Not a copy of the Run: the things a reader of the frame alone needs
        # in order to describe where its numbers came from.
        frame.attrs["opendna"] = {
            "task": self.task,
            "head_version": self.head_version,
            "build": self.build,
            "embedding_model": self.embedding_model,
            "device": self.device,
            "limitations": list(self.limitations),
            "licence": self.licence,
            "manifest": self.manifest,
            "citation": self.cite(),
        }
        return frame

    @property
    def build(self) -> str | None:
        """The head's build id, which identifies the exact weights."""
        head = self.manifest.get("head") or {}
        return head.get("build")

    @property
    def licence(self) -> dict[str, Any] | None:
        """The head's licence, which is not always the project's.

        The solubility head is share-alike. A caller redistributing a result
        needs to know that from the result, not from a document it has not
        read.
        """
        head = self.manifest.get("head") or {}
        return head.get("license")

    @property
    def share_alike(self) -> bool:
        """Whether the head's licence is share-alike specifically."""
        licence = self.licence or {}
        return bool(licence.get("share_alike"))

    @property
    def redistribution_restricted(self) -> bool:
        """Whether passing this result's head on carries conditions.

        The wider question, and the one to ask. A licence can reserve
        redistribution entirely without being share-alike — three of these
        heads do — so `share_alike` answers something narrower than it looks.
        Absent from an older manifest, in which case this falls back to
        `share_alike` rather than claiming there is nothing to check.
        """
        licence = self.licence or {}
        if "carries_obligations" in licence:
            return bool(licence["carries_obligations"])
        return bool(licence.get("share_alike"))

    def cite(self) -> str:
        """What a methods section has to say about this run."""
        parts = [f"{self.task} predicted with OpenDNA head version {self.head_version}"]
        if self.build:
            parts.append(f"build {self.build}")
        if self.embedding_model:
            parts.append(f"on frozen {self.embedding_model} embeddings")
        out = ", ".join(parts)
        if self.device:
            out += f" ({self.device})"
        if self.limitations:
            out += "\n\nLimitations stated by the model card:\n"
            out += "\n".join(f"  - {limitation}" for limitation in self.limitations)
        return out

    def __len__(self) -> int:
        return len(self.rows)

    def __repr__(self) -> str:
        """What a notebook shows when the run is the last thing in a cell.

        The build is in here because a run whose build a reader cannot see is
        the thing this package exists to prevent, and a repr is where they
        will look first.
        """
        build = self.build or "an unrecorded build"
        return f"<Run {self.task}: {len(self.rows)} rows from {build} on {self.device or 'an unrecorded device'}>"


def _fasta(sequences: Mapping[str, str] | Iterable[tuple[str, str]]) -> str:
    items = sequences.items() if isinstance(sequences, Mapping) else sequences
    out = []
    for name, sequence in items:
        if not sequence:
            raise InputRejected(f"{name}: empty sequence")
        if "\n" in name or ">" in name:
            raise InputRejected(f"a sequence name cannot contain a newline or '>': {name!r}")
        out.append(f">{name}\n{sequence}\n")
    if not out:
        raise InputRejected("no sequences given")
    return "".join(out)


def _refusal(output: str) -> str:
    """The part of the tool's output that says what went wrong.

    It writes progress to standard error before it fails, so the first line is
    usually "N sequences from ..." and the refusal is further down. A caller
    reading `str(exception)` gets the first line, so the first line has to be
    the reason.
    """
    lines = output.strip().splitlines()
    for index, line in enumerate(lines):
        if line.startswith("Error:"):
            return "\n".join(lines[index:]).strip()
    return "\n".join(lines).strip()


def _run(args: Sequence[str], *, models: str | os.PathLike[str] | None = None) -> str:
    command = [binary()]
    if models is not None:
        command += ["--models", str(models)]
    command += list(args)
    finished = subprocess.run(command, capture_output=True, text=True, check=False)
    if finished.returncode == 0:
        return finished.stdout
    message = _refusal(finished.stderr or finished.stdout)
    if finished.returncode == _EXIT_INSTALL:
        raise HeadMissing(message)
    if finished.returncode in (_EXIT_INPUT, _EXIT_USAGE):
        raise InputRejected(message)
    if finished.returncode == _EXIT_CHECKS:
        raise OpenDnaError(f"this installation does not reproduce its recorded results:\n{message}")
    raise OpenDnaError(f"opendna exited {finished.returncode}:\n{message}")


def _manifest_beside(output: Path) -> dict[str, Any]:
    """Read the manifest the tool writes beside `output`.

    `out.json` becomes `out.manifest.json`. Its absence is an error rather than
    an empty dict: a result with no manifest is the thing this package exists
    to make impossible, and returning one quietly would be worse than failing.
    """
    path = output.parent / (output.stem + ".manifest.json")
    if not path.is_file():
        raise OpenDnaError(
            f"{output.name} was written but {path.name} was not. A result whose "
            "provenance was not recorded cannot be traced to a model, so it is "
            "refused here rather than returned without it."
        )
    return json.loads(path.read_text(encoding="utf-8"))


def predict(
    task: str,
    sequences: Mapping[str, str] | Iterable[tuple[str, str]],
    *,
    mutations: Iterable[tuple[str, str]] | None = None,
    models: str | os.PathLike[str] | None = None,
    min_confidence: float | None = None,
    batch_tokens: int | None = None,
    device: str | None = None,
    offline: bool = False,
    checkpoint: str | os.PathLike[str] | None = None,
    chunk: int | None = None,
) -> Run:
    """Predict one property for some sequences.

    `sequences` maps a name to a sequence. For `stability`, `mutations` is an
    iterable of `(name, label)` pairs such as `("ubiquitin", "L8P")`, and the
    names must match.

    `checkpoint` records progress as the run goes and continues an interrupted
    run from the same path, which is what makes a run of tens of thousands of
    sequences survivable. `chunk` bounds what one interruption costs; a resumed
    run matches an uninterrupted one exactly only when it is unchanged, so
    passing a different value to a resume is refused by the tool.

    Raises `HeadMissing` if the head is not installed: nothing here falls back
    to an estimate.
    """
    if task not in TASKS:
        raise InputRejected(f"unknown task {task!r}; expected one of {', '.join(TASKS)}")
    if task == "stability" and not mutations:
        raise InputRejected(
            "stability scores named substitutions, so it needs `mutations`, "
            "for example [('ubiquitin', 'L8P')]"
        )
    if mutations and task != "stability":
        raise InputRejected(f"{task} takes no mutations; only stability does")
    if chunk is not None and checkpoint is None:
        raise InputRejected("`chunk` only means something with `checkpoint`")

    # A directory of its own, so the manifest the tool writes can be read back
    # and nothing is left behind in the notebook's working directory.
    with tempfile.TemporaryDirectory(prefix="opendna-") as work:
        work_dir = Path(work)
        fasta = work_dir / "input.fasta"
        fasta.write_text(_fasta(sequences), encoding="utf-8")
        output = work_dir / "out.json"

        args: list[str] = []
        if offline:
            args.append("--offline")
        if batch_tokens is not None:
            args += ["--batch-tokens", str(batch_tokens)]
        if device is not None:
            args += ["--device", device]
        args += ["predict", "--task", task, "--format", "json", "-i", str(fasta), "-o", str(output)]
        if min_confidence is not None:
            args += ["--min-confidence", str(min_confidence)]
        if checkpoint is not None:
            args += ["--checkpoint", str(checkpoint)]
        if chunk is not None:
            args += ["--chunk", str(chunk)]
        if mutations:
            rows = ["name,mutation"] + [f"{name},{label}" for name, label in mutations]
            mutation_file = work_dir / "mutations.csv"
            mutation_file.write_text("\n".join(rows) + "\n", encoding="utf-8")
            args += ["--mutations", str(mutation_file)]

        _run(args, models=models)

        document = json.loads(output.read_text(encoding="utf-8"))
        manifest = _manifest_beside(output)

    return Run(
        task=document.get("task", task),
        rows=document.get("results", []),
        manifest=manifest,
        limitations=document.get("limitations", []),
        head_version=document.get("head_version", ""),
        embedding_model=document.get("embedding_model", ""),
        device=document.get("device", ""),
    )


def disorder(sequences, **kwargs) -> Run:
    """Per-residue intrinsic disorder. One row per residue.

    `min_confidence` marks calls whose calibrated probability is close to the
    decision threshold, in a `low_confidence` column. Rows are marked, never
    dropped: a table quietly missing rows looks exactly like a complete one.
    """
    return predict("disorder", sequences, **kwargs)


def burial(sequences, **kwargs) -> Run:
    """Per-residue relative solvent accessibility. One row per residue."""
    return predict("burial", sequences, **kwargs)


def solubility(sequences, **kwargs) -> Run:
    """Whole-protein solubility. One row per *sequence*, not per residue."""
    return predict("solubility", sequences, **kwargs)


def stability(sequences, mutations, **kwargs) -> Run:
    """Change in folding free energy for named substitutions.

    One row per *mutation*. `mutations` is `(name, label)` pairs, 1-based and
    written as they are read: `("ubiquitin", "L8P")`.

    Every row carries an interval beside the point estimate. A caller reading
    only `ddg_kcal_per_mol` is the reason the interval is there.
    """
    return predict("stability", sequences, mutations=mutations, **kwargs)


def fold(
    sequences: Mapping[str, str] | Iterable[tuple[str, str]],
    out_dir: str | os.PathLike[str],
    *,
    engine: str | None = None,
    engine_args: Sequence[str] = (),
    check: str | os.PathLike[str] | None = None,
) -> list[Structure]:
    """Fold sequences by driving an installed ESMFold or ColabFold.

    OpenDNA does not fold proteins; this runs something that does, checks that
    the chain it returns is the sequence it was given, and records which engine
    produced each structure. With no engine installed it raises `HeadMissing`,
    naming what it looked for — there is no fallback, because coordinates from
    something that cannot fold proteins are worse than none.

    Structures are written into `out_dir` and stay there; this returns where
    they are rather than their contents, because a folding run's output is
    files and pretending otherwise would mean holding a batch in memory.

    `engine` is needed only when two are installed, because they do not produce
    the same structures.
    """
    destination = Path(out_dir)
    destination.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="opendna-fold-") as work:
        fasta = Path(work) / "input.fasta"
        text = _fasta(sequences)
        fasta.write_text(text, encoding="utf-8")

        args = ["fold", "-i", str(fasta), "-o", str(destination)]
        if engine is not None:
            args += ["--engine", engine]
        for extra in engine_args:
            args += ["--engine-arg", extra]
        if check is not None:
            args += ["--check", str(check)]
        _run(args)

    given = dict(sequences.items() if isinstance(sequences, Mapping) else sequences)
    structures = []
    for name, sequence in given.items():
        # The tool sanitises a name into a filename; find the structure whose
        # manifest claims this name rather than reimplementing that rule here,
        # because a second copy of it would drift from the first.
        for manifest_path in sorted(destination.glob("*.manifest.json")):
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            if manifest.get("name") != name:
                continue
            pdb = manifest_path.parent / (manifest_path.name[: -len(".manifest.json")] + ".pdb")
            structures.append(
                Structure(name=name, path=pdb, sequence=sequence, manifest=manifest)
            )
            break
    return structures


def humanness(
    sequences: Mapping[str, str] | Iterable[tuple[str, str]],
    table: str | os.PathLike[str],
    *,
    stringency: str = "medium",
    all_windows: bool = False,
) -> Humanness:
    """Score how often each 9-residue peptide occurs in human repertoires.

    No model runs. Given the prevalence table, the answer is an exact count:
    cut the sequence into overlapping 9-mers and look each one up. So there is
    no accuracy to quote and no uncertainty to report, and the result is a
    `Humanness` rather than a `Run` to keep that distinction visible.

    `table` is built by `opendna-data build humanness`. `stringency` is
    `loose`, `medium` or `strict`; a threshold finer than the table can express
    is refused rather than reported, because from n donors the smallest
    non-zero prevalence is 1/n.

    `all_windows` adds the per-window detail, which is the bulk of the output
    for a batch. Without it you get the rare stretches, which is the question
    the measure can actually answer: which parts of this are unlike anything
    human.
    """
    with tempfile.TemporaryDirectory(prefix="opendna-humanness-") as work:
        work_dir = Path(work)
        fasta = work_dir / "input.fasta"
        fasta.write_text(_fasta(sequences), encoding="utf-8")
        output = work_dir / "out.json"
        args = [
            "humanness",
            "-i",
            str(fasta),
            "-t",
            str(table),
            "--stringency",
            stringency,
            "--format",
            "json",
            "-o",
            str(output),
        ]
        if all_windows:
            args.append("--all-windows")
        _run(args)
        document = json.loads(output.read_text(encoding="utf-8"))
        manifest = _manifest_beside(output)

    return Humanness(
        results=document.get("results", []),
        stringency=document.get("stringency", stringency),
        table=document.get("table", {}),
        windows_included=bool(document.get("windows_included")),
        limitations=document.get("limitations", []),
        manifest=manifest,
    )


def installed(*, models_dir: str | os.PathLike[str] | None = None) -> list[Head]:
    """Which heads are installed, as data rather than as a report.

    Reads the lockfile `opendna models --lock` writes, which the tool
    documents as "deliberately plain text in a fixed order" because it is meant
    to be compared mechanically. That makes it a contract worth parsing, which
    the human-readable report is not — see `models()`.

    Only heads that are present appear. Pinning the absence of something is not
    a useful claim, so the tool does not record it and neither does this.
    """
    with tempfile.TemporaryDirectory(prefix="opendna-lock-") as work:
        lock = Path(work) / "models.lock"
        _run(["models", "--lock", str(lock)], models=models_dir)
        text = lock.read_text(encoding="utf-8")
    pattern = re.compile(
        r"^head (?P<task>\S+) version = (?P<version>\S+) "
        r"build = (?P<build>\S+) sha256 = (?P<sha>\S+)$"
    )
    heads = []
    for line in text.splitlines():
        found = pattern.match(line.strip())
        if found:
            heads.append(
                Head(
                    task=found["task"],
                    version=found["version"],
                    build=found["build"],
                    weights_sha256=found["sha"],
                )
            )
    return heads


def models(*, models_dir: str | os.PathLike[str] | None = None) -> str:
    """What is installed, as the command-line tool reports it.

    Returns its report verbatim rather than parsing it, because the report is
    prose meant for a person and parsing prose into a promise is how a check
    stops checking. For the same question answered as data, use `installed()`,
    which reads the lockfile instead.
    """
    return _run(["models"], models=models_dir)


def selftest(*, models_dir: str | os.PathLike[str] | None = None) -> str:
    """Check that this machine reproduces the heads' recorded values.

    Needs all four heads installed. Raises if any check fails.
    """
    return _run(["selftest"], models=models_dir)
