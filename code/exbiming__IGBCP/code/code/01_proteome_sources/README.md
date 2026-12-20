# 01. Reference proteomes and quality control

[Software](https://github.com/exbiming/IGBCP/blob/HEAD/code/00_environment) | [Analysis guide](https://github.com/exbiming/IGBCP/blob/HEAD/code/README.md) | [IDR identification](https://github.com/exbiming/IGBCP/blob/HEAD/code/02_idr_prediction)

The input consists of complete Ensembl Plants release 62 peptide FASTAs
(`pep.all.fa.gz`), including annotated isoforms. Stage 01 records and checks
the downloaded files. It does not select a representative transcript or
modify the sequences.

| Use | FASTA files | Selection |
| --- | --- | --- |
| Reference construction | [17 proteomes](https://github.com/exbiming/IGBCP/blob/HEAD/data/proteomes/reference) | [Reference manifest](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/training_manifest.tsv) |
| Evaluation queries | [Three proteomes](https://github.com/exbiming/IGBCP/blob/HEAD/data/proteomes/validation) | [Native label inputs](https://github.com/exbiming/IGBCP/blob/HEAD/data/validation/native_sources.tsv) |

The [workbook](https://github.com/exbiming/IGBCP/blob/HEAD/data/species/pep_reference_sources.xlsx) contains the
source and QC sheets. The [tab-separated index](https://github.com/exbiming/IGBCP/blob/HEAD/data/species/proteomes.tsv)
provides the same sample identifiers, the file locations in this repository
and SHA256 checksums. Use the `role` column to separate the two sets.
The [processing manifests](https://github.com/exbiming/IGBCP/blob/HEAD/data/species/manifests) contain the
reference-only download records, QC summaries and input batches.

## Verify the FASTA files

From the repository root, check the compressed files and count protein
records without unpacking the proteomes to disk:

```bash
python3 - <<'PY'
import csv, gzip, hashlib
from pathlib import Path

with open("data/species/proteomes.tsv") as table:
    for r in csv.DictReader(table, delimiter="\t"):
        path = Path(r["repository_file"])
        if hashlib.sha256(path.read_bytes()).hexdigest() != r["sha256"]:
            raise ValueError(path)
        with gzip.open(path, "rb") as fasta:
            n = sum(line.startswith(b">") for line in fasta)
        if n != int(r["seq_count"]):
            raise ValueError(path)
        print(r["panel_id"], r["role"], n)
PY
```

For a fresh download, use the release-specific `source_url` in the index
and compare the compressed checksum before substituting the file. A blank
download date indicates that an independent record of the initial download
was not available. The cacao [release comparison](https://github.com/exbiming/IGBCP/blob/HEAD/data/annotations/tcacao/release_comparison.json)
documents a separate verification download.

The input QC counts distinct identifiers using the first token of each
header and records protein lengths and stop symbols. An unknown residue
(`X`) can occur in these FASTAs. The [residue audit](https://github.com/exbiming/IGBCP/blob/HEAD/code/02_idr_prediction/audit_bad_residue_main_idrs.py)
filters predicted regions in Stage 02, not whole proteins in Stage 01.
