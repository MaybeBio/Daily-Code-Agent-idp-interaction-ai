"""End-to-end prediction for ordinary FASTA files."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import tempfile
import urllib.request
from urllib.parse import urlparse
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Sequence


SUPPORTED_TASKS = ("ss", "rsa", "disorder", "domain")
DEFAULT_CHECKPOINT_URL = os.environ.get("ESM_MPPNET_CHECKPOINT_URL")
DEFAULT_CACHE = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "esm-mppnet"
VALID_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO")


@dataclass(frozen=True)
class FastaRecord:
    identifier: str
    sequence: str


def read_fasta(path: Path) -> list[FastaRecord]:
    """Read a standard multi-record FASTA and reject ambiguous identifiers."""
    records: list[FastaRecord] = []
    identifier: str | None = None
    sequence_parts: list[str] = []

    def finish_record() -> None:
        if identifier is None:
            return
        sequence = "".join(sequence_parts).replace(" ", "").upper()
        if not sequence:
            raise ValueError(f"FASTA record {identifier!r} has an empty sequence")
        invalid = sorted(set(sequence) - VALID_RESIDUES)
        if invalid:
            raise ValueError(
                f"FASTA record {identifier!r} contains unsupported residues: {''.join(invalid)}"
            )
        records.append(FastaRecord(identifier, sequence))

    with path.open(encoding="utf-8") as stream:
        for line_number, raw_line in enumerate(stream, 1):
            line = raw_line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                finish_record()
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"empty FASTA header at line {line_number}")
                identifier = header.split()[0]
                sequence_parts = []
            elif identifier is None:
                raise ValueError(f"sequence appears before the first FASTA header at line {line_number}")
            else:
                sequence_parts.append(line)
    finish_record()
    if not records:
        raise ValueError(f"FASTA file contains no records: {path}")
    seen: set[str] = set()
    duplicates: set[str] = set()
    for record in records:
        if record.identifier in seen:
            duplicates.add(record.identifier)
        seen.add(record.identifier)
    if duplicates:
        raise ValueError(f"duplicate FASTA identifiers: {', '.join(sorted(duplicates))}")
    return records


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    if path.is_dir():
        for child in sorted(item for item in path.rglob("*") if item.is_file()):
            digest.update(str(child.relative_to(path)).encode("utf-8"))
            digest.update(_sha256(child).encode("ascii"))
        return digest.hexdigest()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def resolve_checkpoint(checkpoint: str | None, cache_dir: Path) -> Path:
    """Resolve a local checkpoint or download the configured released checkpoint."""
    if checkpoint:
        path = Path(checkpoint).expanduser()
        if path.is_file() or path.is_dir():
            return path
        if checkpoint.startswith(("https://", "http://")):
            url = checkpoint
        else:
            raise FileNotFoundError(f"checkpoint does not exist: {path}")
    elif DEFAULT_CHECKPOINT_URL:
        url = DEFAULT_CHECKPOINT_URL
    else:
        raise FileNotFoundError(
            "no released default checkpoint is configured; pass --checkpoint PATH (or URL), "
            "or set ESM_MPPNET_CHECKPOINT_URL"
        )
    cache_dir.mkdir(parents=True, exist_ok=True)
    name = Path(urlparse(url).path).name or "esm-mppnet.pt"
    destination = cache_dir / name
    if destination.is_file():
        return destination
    with tempfile.NamedTemporaryFile(dir=cache_dir, delete=False) as temporary:
        temporary_path = Path(temporary.name)
    try:
        with urllib.request.urlopen(url) as response, temporary_path.open("wb") as output:
            shutil.copyfileobj(response, output)
        temporary_path.replace(destination)
    finally:
        temporary_path.unlink(missing_ok=True)
    return destination


def select_device(requested: str) -> Any:
    import torch

    if requested == "auto":
        if torch.cuda.is_available():
            return torch.device("cuda")
        if hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
            return torch.device("mps")
        return torch.device("cpu")
    if requested == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA was requested, but PyTorch cannot access a CUDA device")
    if requested == "mps" and not (
        hasattr(torch.backends, "mps") and torch.backends.mps.is_available()
    ):
        raise RuntimeError("MPS was requested, but PyTorch cannot access an MPS device")
    return torch.device(requested)


def load_checkpoint(path: Path, device: Any) -> tuple[dict[str, Any], dict[str, Any]]:
    import torch

    if path.is_dir():
        config_path = path / "config.json"
        encoder_path = path / "model_multi_encoder_parameter.pkl"
        generator_path = path / "model_multi_generator_parameter.pkl"
        missing_files = [
            str(item.name)
            for item in (config_path, encoder_path, generator_path)
            if not item.is_file()
        ]
        if missing_files:
            raise ValueError("split checkpoint directory is missing: " + ", ".join(missing_files))
        payload = json.loads(config_path.read_text(encoding="utf-8"))
        try:
            encoder_state = torch.load(encoder_path, map_location="cpu", weights_only=True)
            generator_state = torch.load(generator_path, map_location="cpu", weights_only=True)
        except TypeError:  # PyTorch < 2.0
            encoder_state = torch.load(encoder_path, map_location="cpu")
            generator_state = torch.load(generator_path, map_location="cpu")
        overlap = set(encoder_state) & set(generator_state)
        if overlap:
            raise ValueError(f"split checkpoint has duplicate parameters: {sorted(overlap)[:5]}")
        payload["model_state_dict"] = {**encoder_state, **generator_state}
    else:
        try:
            payload = torch.load(path, map_location="cpu", weights_only=True)
        except TypeError:  # PyTorch < 2.0
            payload = torch.load(path, map_location="cpu")
    if not isinstance(payload, dict) or "model_state_dict" not in payload:
        raise ValueError("checkpoint must be a mapping containing model_state_dict")
    required = ("tasks", "architecture", "feature_extractor", "labels")
    missing = [key for key in required if key not in payload]
    if missing:
        raise ValueError(
            "checkpoint is not inference-ready; missing metadata: " + ", ".join(missing)
        )
    architecture = payload["architecture"]
    feature = payload["feature_extractor"]
    tasks = payload["tasks"]
    if not isinstance(tasks, list) or not tasks or len(tasks) != len(set(tasks)):
        raise ValueError("checkpoint tasks must be a non-empty list without duplicates")
    unsupported = [task for task in tasks if task not in SUPPORTED_TASKS]
    if unsupported:
        raise ValueError("checkpoint contains unsupported task(s): " + ", ".join(unsupported))
    if architecture.get("type") != "multi_task_mlp":
        raise ValueError(f"unsupported checkpoint architecture: {architecture.get('type')!r}")
    if int(architecture["d_model"]) != int(feature["embedding_dim"]):
        raise ValueError("checkpoint architecture and ESM embedding dimensions disagree")
    expected_classes = {"ss": 8, "disorder": 2, "domain": 2}
    for task in tasks:
        if task != "rsa":
            names = payload["labels"].get(task)
            if not isinstance(names, list) or len(names) != expected_classes[task]:
                raise ValueError(
                    f"checkpoint labels for {task} must contain {expected_classes[task]} names"
                )

    from encoder_v3_multi_task_mcc.CustomModel import make_model3

    model = make_model3(
        select_tasks=list(payload["tasks"]),
        d_model=int(architecture["d_model"]),
        hidden_layer=[int(value) for value in architecture["hidden_layers"]],
        dropout=float(architecture.get("dropout", 0.0)),
        # Checkpoints written before this field existed were trained without it.
        encoder_activation=architecture.get("encoder_activation", "none") == "relu",
    )
    model.load_state_dict(payload["model_state_dict"], strict=True)
    model.to(device).eval()
    return payload, model


def extract_embeddings(
    records: Sequence[FastaRecord], metadata: dict[str, Any], device: Any, batch_size: int
) -> list[Any]:
    """Extract ESM representations in memory, preserving FASTA order."""
    import torch
    from esm import pretrained

    feature = metadata["feature_extractor"]
    model_name = str(feature["model"])
    layer = int(feature["representation_layer"])
    max_length = int(feature.get("max_sequence_length", 1022))
    too_long = [record.identifier for record in records if len(record.sequence) > max_length]
    if too_long:
        raise ValueError(
            f"{len(too_long)} sequence(s) exceed the supported length {max_length}; "
            f"examples: {', '.join(too_long[:5])}. Sequences are never silently truncated."
        )
    esm_model, alphabet = pretrained.load_model_and_alphabet(model_name)
    esm_model.to(device).eval()
    converter = alphabet.get_batch_converter()
    embeddings: list[Any] = []
    with torch.inference_mode():
        for start in range(0, len(records), batch_size):
            chunk = records[start : start + batch_size]
            _, sequences, tokens = converter(
                [(record.identifier, record.sequence) for record in chunk]
            )
            output = esm_model(tokens.to(device), repr_layers=[layer], return_contacts=False)
            representation = output["representations"][layer]
            for row, sequence in enumerate(sequences):
                embeddings.append(representation[row, 1 : len(sequence) + 1].detach().cpu())
    del esm_model
    return embeddings


def run_mppnet(
    records: Sequence[FastaRecord],
    embeddings: Sequence[Any],
    model: Any,
    metadata: dict[str, Any],
    tasks: Sequence[str],
    device: Any,
    max_residues: int,
) -> list[dict[str, Any]]:
    import torch

    checkpoint_tasks = list(metadata["tasks"])
    task_indices = [checkpoint_tasks.index(task) for task in tasks]
    thresholds = metadata.get("thresholds", {})
    labels = metadata["labels"]
    results: list[dict[str, Any]] = []
    for record, embedding in zip(records, embeddings):
        accumulated: dict[str, list[Any]] = {task: [] for task in tasks}
        with torch.inference_mode():
            for start in range(0, len(record.sequence), max_residues):
                logits = model(embedding[start : start + max_residues].to(device))
                for task, index in zip(tasks, task_indices):
                    values = logits[index].detach().float().cpu()
                    if task == "rsa":
                        accumulated[task].extend(values[:, 0].tolist())
                    else:
                        probabilities = torch.softmax(values, dim=1)
                        if task == "ss":
                            class_indices = probabilities.argmax(dim=1)
                        else:
                            threshold = float(thresholds.get(task, 0.5))
                            class_indices = (probabilities[:, 1] >= threshold).long()
                        names = labels[task]
                        accumulated[task].extend(
                            {
                                "label": names[int(class_index)],
                                "class_index": int(class_index),
                                "probabilities": probability.tolist(),
                            }
                            for class_index, probability in zip(class_indices, probabilities)
                        )
        results.append(
            {"id": record.identifier, "sequence": record.sequence, "predictions": accumulated}
        )
    return results


def write_outputs(
    output_dir: Path,
    results: Sequence[dict[str, Any]],
    tasks: Sequence[str],
    metadata: dict[str, Any],
    checkpoint_path: Path,
    device: Any,
    formats: Sequence[str],
    overwrite: bool,
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    targets = {kind: output_dir / f"predictions.{kind}" for kind in formats}
    existing = [str(path) for path in targets.values() if path.exists()]
    if existing and not overwrite:
        raise FileExistsError("output already exists (use --overwrite): " + ", ".join(existing))
    if "json" in targets:
        json_proteins = []
        for protein in results:
            predictions: dict[str, list[Any]] = {}
            for task in tasks:
                values = protein["predictions"][task]
                if task == "rsa":
                    predictions["rsa"] = values
                elif task == "ss":
                    predictions["secondary_structure"] = [value["label"] for value in values]
                else:
                    predictions[f"{task}_probability"] = [
                        value["probabilities"][1] for value in values
                    ]
                    predictions[f"{task}_prediction"] = [
                        value["class_index"] for value in values
                    ]
            json_proteins.append(
                {
                    "protein_id": protein["id"],
                    "sequence": protein["sequence"],
                    "predictions": predictions,
                }
            )
        document = {
            "metadata": {
                "output_format_version": 1,
                "model": metadata.get("model_name", "ESM-MPPNet"),
                "model_version": metadata.get("model_version"),
                "checkpoint": str(checkpoint_path),
                "checkpoint_sha256": _sha256(checkpoint_path),
                "esm_model": metadata["feature_extractor"]["model"],
                "tasks": list(tasks),
                "residue_index_base": 1,
                "thresholds": {
                    task: float(metadata.get("thresholds", {}).get(task, 0.5))
                    for task in tasks
                    if task in ("disorder", "domain")
                },
                "class_names": {
                    task: metadata["labels"][task]
                    for task in tasks
                    if task != "rsa"
                },
                "device": str(device),
            },
            "proteins": json_proteins,
        }
        targets["json"].write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
    if "csv" in targets:
        fields = ["protein_id", "residue_index", "amino_acid"]
        for task in tasks:
            if task == "ss":
                fields.append("ss_prediction")
            elif task == "rsa":
                fields.append("rsa_prediction")
            else:
                fields.extend([f"{task}_probability", f"{task}_prediction"])
        with targets["csv"].open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            for protein in results:
                for index, residue in enumerate(protein["sequence"]):
                    row: dict[str, Any] = {
                        "protein_id": protein["id"],
                        "residue_index": index + 1,
                        "amino_acid": residue,
                    }
                    for task in tasks:
                        value = protein["predictions"][task][index]
                        if task == "rsa":
                            row["rsa_prediction"] = value
                        elif task == "ss":
                            row["ss_prediction"] = value["label"]
                        else:
                            row[f"{task}_probability"] = value["probabilities"][1]
                            row[f"{task}_prediction"] = value["class_index"]
                    writer.writerow(row)


def create_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Predict residue properties from a standard FASTA")
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--checkpoint", help="local inference checkpoint or HTTP(S) URL")
    parser.add_argument("--tasks", nargs="+", choices=SUPPORTED_TASKS, default=list(SUPPORTED_TASKS))
    parser.add_argument("--device", choices=("auto", "cpu", "cuda", "mps"), default="auto")
    parser.add_argument("--batch-size", type=int, default=1, help="proteins per ESM batch")
    parser.add_argument("--max-residues", type=int, default=8192, help="MPPNet residues per batch")
    parser.add_argument("--format", choices=("csv", "json", "both"), default="both")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--overwrite", action="store_true")
    return parser


def run(args: argparse.Namespace) -> None:
    if args.batch_size < 1 or args.max_residues < 1:
        raise ValueError("--batch-size and --max-residues must be positive")
    if len(set(args.tasks)) != len(args.tasks):
        raise ValueError("--tasks must not contain duplicates")
    records = read_fasta(args.fasta)
    device = select_device(args.device)
    checkpoint_path = resolve_checkpoint(args.checkpoint, args.cache_dir)
    metadata, model = load_checkpoint(checkpoint_path, device)
    unavailable = [task for task in args.tasks if task not in metadata["tasks"]]
    if unavailable:
        raise ValueError("checkpoint does not provide task(s): " + ", ".join(unavailable))
    embeddings = extract_embeddings(records, metadata, device, args.batch_size)
    results = run_mppnet(
        records, embeddings, model, metadata, args.tasks, device, args.max_residues
    )
    formats = ("csv", "json") if args.format == "both" else (args.format,)
    write_outputs(
        args.output, results, args.tasks, metadata, checkpoint_path, device, formats, args.overwrite
    )
    print(json.dumps({"output": str(args.output), "proteins": len(records), "tasks": args.tasks}))


def main(argv: Iterable[str] | None = None) -> None:
    parser = create_parser()
    try:
        run(parser.parse_args(list(argv) if argv is not None else None))
    except (FileNotFoundError, FileExistsError, ValueError, RuntimeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
