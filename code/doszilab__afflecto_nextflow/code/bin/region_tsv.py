"""Read AFflecto annotations in their on-disk, one-based coordinate system."""


class InputError(ValueError):
    """An individual structure or annotation cannot be used."""


def parse_regions_tsv(path, accession, protein_length=None):
    base = []
    overlays = []
    try:
        with open(path) as stream:
            for number, line in enumerate(stream, 1):
                if not line.strip() or line.startswith("#"):
                    continue
                where = f"{path}:{number}"
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 4:
                    raise InputError(f"{where}: expected 4 tab-separated fields, found {len(fields)}")
                acc, left, right, kind = fields
                if acc != accession:
                    raise InputError(f"{where}: expected accession {accession!r}, found {acc!r}")
                try:
                    start, end = int(left), int(right)
                except ValueError as exc:
                    raise InputError(f"{where}: expected integer coordinates, found {left!r}, {right!r}") from exc
                if start < 1 or end < start or (protein_length is not None and end > protein_length):
                    raise InputError(f"{where}: invalid inclusive interval {start}–{end} (length {protein_length})")
                if kind.upper() == "TRS":
                    overlays.append((start, end, number))
                elif kind in {"rigid", "tail", "loop", "linker", "flexible_prot"}:
                    base.append((start, end, number, kind))
                else:
                    raise InputError(f"{where}: unknown region type {kind!r}")
    except (OSError, UnicodeError) as exc:
        raise InputError(f"Cannot read annotation {path}: {exc}") from exc

    if not base:
        raise InputError(f"{path}: no base regions")
    next_residue = 1
    base.sort()
    for start, end, number, kind in base:
        if start != next_residue:
            issue = "overlap" if start < next_residue else "gap"
            raise InputError(f"{path}:{number}: {issue}; expected base region to start at {next_residue}, found {start}")
        next_residue = end + 1
    if protein_length is not None and next_residue != protein_length + 1:
        raise InputError(f"{path}: missing base coverage from {next_residue} to {protein_length}")
    for start, end, number in overlays:
        if not any(s <= start and end <= e and kind != "rigid" for s, e, _, kind in base):
            raise InputError(f"{path}:{number}: TRS interval {start}–{end} must lie within one non-rigid region")
    return ([[accession, s, e, kind] for s, e, _, kind in base], [[s, e] for s, e, _ in overlays])
