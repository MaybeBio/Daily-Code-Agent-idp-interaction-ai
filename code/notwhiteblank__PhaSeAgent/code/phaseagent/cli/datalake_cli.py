"""PhaSeAgent Biomni-style local reference data lake manager (`phaseagent datalake`)."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Sequence

from phaseagent.cli.env_manager import PROXY_ENV_KEYS, get_app_dir, resolve_paths

CATEGORIES: tuple[str, ...] = (
    "assets",
    "id_mapping",
    "pathways",
    "variants_genetics",
    "interactions_expression",
    "pharmacology",
)

EXPECTED_FILES: dict[str, tuple[str, ...]] = {
    "assets": (),
    "id_mapping": (
        "id_mapping/hgnc_complete_set.parquet",
        "id_mapping/uniprot_human_swissprot.parquet",
        "id_mapping/gencode_grch38_genes.parquet",
    ),
    "pathways": (
        "pathways/msigdb_human_genesets.parquet",
    ),
    "variants_genetics": (
        "variants_genetics/clinvar_grch38_summary.parquet",
        "variants_genetics/gnomad_gene_constraint.parquet",
        "variants_genetics/gwas_catalog_associations.parquet",
    ),
    "interactions_expression": (
        "interactions_expression/hpa_subcellular_location.parquet",
        "interactions_expression/hpa_rna_tissue_consensus.parquet",
        "interactions_expression/string_human_physical_ppi.parquet",
        "interactions_expression/gtex_v8_median_tpm.parquet",
    ),
    "pharmacology": (
        "pharmacology/drug_target_mechanisms.parquet",
    ),
}


def direct_env(base: dict[str, str] | None = None) -> dict[str, str]:
    """Return environment stripped of all proxy variables with NO_PROXY=*."""
    env = dict(base if base is not None else os.environ)
    for key in PROXY_ENV_KEYS:
        env.pop(key, None)
    env["NO_PROXY"] = "*"
    env["no_proxy"] = "*"
    env["PHASEAGENT_ENV_NO_PROXY"] = "1"
    return env


def get_datalake_root(home_override: str | Path | None = None) -> Path:
    return resolve_paths(home_override).resources / "datalake"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def _download_direct(urls: Sequence[str], dest: Path) -> str:
    """Download first reachable URL directly (zero proxy) to dest."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    env = direct_env()
    curl = shutil.which("curl")
    errors: list[str] = []
    for url in urls:
        if part.exists():
            part.unlink()
        try:
            if curl:
                subprocess.run(
                    [curl, "-fsSL", "--retry", "3", "--connect-timeout", "20", "--noproxy", "*", url, "-o", str(part)],
                    env=env,
                    check=True,
                )
            else:
                opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
                req = urllib.request.Request(url, headers={"User-Agent": "PhaSeAgent-Datalake/1.0"})
                with opener.open(req, timeout=120) as resp, part.open("wb") as out:
                    shutil.copyfileobj(resp, out, length=1024 * 1024)
            part.replace(dest)
            return url
        except Exception as exc:  # noqa: BLE001
            errors.append(f"{url}: {exc}")
            if part.exists():
                part.unlink()
    raise RuntimeError("All direct download URLs failed:\n" + "\n".join(errors))


def _resolve_bio_core_python(home_override: str | Path | None = None) -> Path:
    paths = resolve_paths(home_override)
    py = paths.global_envs / "bio-core" / "bin" / "python"
    if py.is_file():
        return py
    return Path(sys.executable)


def _run_py(py: Path, script: str, args: Sequence[str] = ()) -> str:
    proc = subprocess.run(
        [str(py), "-c", script, *args],
        env=direct_env(),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"Parquet conversion failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
    return proc.stdout.strip()


def _record_entry(datalake_root: Path, rel_path: str, source_url: str, py: Path) -> dict[str, Any]:
    target = datalake_root / rel_path
    meta = json.loads(
        _run_py(
            py,
            (
                "import json, sys, pyarrow.parquet as pq; "
                "pf = pq.ParquetFile(sys.argv[1]); "
                "print(json.dumps({'rows': pf.metadata.num_rows, 'columns': pf.schema_arrow.names}))"
            ),
            [str(target)],
        )
    )
    return {
        "path": rel_path,
        "bytes": target.stat().st_size,
        "sha256": sha256_file(target),
        "rows": meta["rows"],
        "columns": meta["columns"],
        "source_url": source_url,
        "updated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }


def _fetch_assets(datalake_root: Path) -> list[dict[str, Any]]:
    app_dir = get_app_dir()
    entries: list[dict[str, Any]] = []
    links = [
        ("depmap", app_dir / "resources" / "public-data" / "depmap"),
        ("llps", app_dir / "resources" / "phase-separation"),
    ]
    for name, target in links:
        dst = datalake_root / name
        if target.exists():
            if dst.is_symlink() or dst.exists():
                if dst.is_symlink() and dst.resolve() == target.resolve():
                    pass
                elif dst.is_symlink():
                    dst.unlink()
                    dst.symlink_to(target)
            else:
                dst.symlink_to(target)
            entries.append({"path": name, "type": "symlink", "target": str(target), "exists": True})
        else:
            entries.append({"path": name, "type": "symlink", "target": str(target), "exists": False})
    return entries


def _fetch_id_mapping(datalake_root: Path, py: Path, tmp: Path, force: bool) -> list[dict[str, Any]]:
    out_dir = datalake_root / "id_mapping"
    out_dir.mkdir(parents=True, exist_ok=True)
    records: list[dict[str, Any]] = []

    hgnc_pq = out_dir / "hgnc_complete_set.parquet"
    if force or not hgnc_pq.is_file():
        raw = tmp / "hgnc_complete_set.txt"
        src = _download_direct(
            [
                "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
                "https://ftp.ebi.ac.uk/pub/databases/genenames/hgnc/tsv/hgnc_complete_set.txt",
            ],
            raw,
        )
        _run_py(
            py,
            (
                "import sys, pandas as pd; "
                "df = pd.read_csv(sys.argv[1], sep='\\t', dtype=str, low_memory=False); "
                "cols = [c for c in ['hgnc_id','symbol','name','locus_group','locus_type','status','alias_symbol','prev_symbol','entrez_id','ensembl_gene_id','uniprot_ids','mane_select'] if c in df.columns]; "
                "df[cols].to_parquet(sys.argv[2], index=False, compression='zstd')"
            ),
            [str(raw), str(hgnc_pq)],
        )
        records.append(_record_entry(datalake_root, "id_mapping/hgnc_complete_set.parquet", src, py))

    uni_pq = out_dir / "uniprot_human_swissprot.parquet"
    if force or not uni_pq.is_file():
        raw = tmp / "uniprot_human_swissprot.tsv.gz"
        src = _download_direct(
            [
                "https://rest.uniprot.org/uniprotkb/stream?compressed=true&fields=accession,id,gene_names,protein_name,length,mass,cc_subcellular_location,ft_domain,xref_ensembl,xref_hgnc&format=tsv&query=(organism_id:9606)+AND+(reviewed:true)",
            ],
            raw,
        )
        _run_py(
            py,
            (
                "import sys, pandas as pd; "
                "df = pd.read_csv(sys.argv[1], sep='\\t', compression='gzip', dtype=str, low_memory=False); "
                "df.columns = [c.strip().lower().replace(' ', '_').replace('[', '').replace(']', '') for c in df.columns]; "
                "df.to_parquet(sys.argv[2], index=False, compression='zstd')"
            ),
            [str(raw), str(uni_pq)],
        )
        records.append(_record_entry(datalake_root, "id_mapping/uniprot_human_swissprot.parquet", src, py))

    gen_pq = out_dir / "gencode_grch38_genes.parquet"
    if force or not gen_pq.is_file():
        raw = tmp / "gencode.v46.basic.annotation.gtf.gz"
        src = _download_direct(
            [
                "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.basic.annotation.gtf.gz",
            ],
            raw,
        )
        _run_py(
            py,
            (
                "import gzip, re, sys, pandas as pd\n"
                "rows = []\n"
                "pat = re.compile(r'([A-Za-z0-9_]+)\\s+\"([^\"]*)\"')\n"
                "with gzip.open(sys.argv[1], 'rt', encoding='utf-8') as fh:\n"
                "    for line in fh:\n"
                "        if line.startswith('#'): continue\n"
                "        parts = line.rstrip('\\n').split('\\t')\n"
                "        if len(parts) < 9 or parts[2] != 'gene': continue\n"
                "        attrs = dict(pat.findall(parts[8]))\n"
                "        start, end, strand = int(parts[3]), int(parts[4]), parts[6]\n"
                "        tss = start if strand == '+' else end\n"
                "        rows.append({'chrom': parts[0], 'start': start, 'end': end, 'strand': strand, 'tss': tss, 'gene_id': attrs.get('gene_id', ''), 'gene_name': attrs.get('gene_name', ''), 'gene_type': attrs.get('gene_type', '')})\n"
                "pd.DataFrame(rows).to_parquet(sys.argv[2], index=False, compression='zstd')\n"
            ),
            [str(raw), str(gen_pq)],
        )
        records.append(_record_entry(datalake_root, "id_mapping/gencode_grch38_genes.parquet", src, py))

    return records


def _fetch_pathways(datalake_root: Path, py: Path, tmp: Path, force: bool) -> list[dict[str, Any]]:
    out_dir = datalake_root / "pathways"
    out_dir.mkdir(parents=True, exist_ok=True)
    msig_pq = out_dir / "msigdb_human_genesets.parquet"
    if not force and msig_pq.is_file():
        return []

    collections = [
        ("H_hallmark", "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt"),
        ("C2_reactome", "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/c2.cp.reactome.v2024.1.Hs.symbols.gmt"),
        ("C2_wikipathways", "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/c2.cp.wikipathways.v2024.1.Hs.symbols.gmt"),
        ("C5_gobp", "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/c5.go.bp.v2024.1.Hs.symbols.gmt"),
        ("C8_celltype", "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/c8.all.v2024.1.Hs.symbols.gmt"),
    ]
    sources: list[str] = []
    gmt_args: list[str] = []
    for label, url in collections:
        gmt_dest = out_dir / f"{label}.symbols.gmt"
        try:
            src = _download_direct([url], gmt_dest)
            sources.append(src)
            gmt_args.append(f"{label}={gmt_dest}")
        except RuntimeError:
            if label == "C2_reactome":
                zpath = tmp / "ReactomePathways.gmt.zip"
                src = _download_direct(["https://reactome.org/download/current/ReactomePathways.gmt.zip"], zpath)
                with zipfile.ZipFile(zpath) as zf:
                    member = zf.namelist()[0]
                    gmt_dest.write_bytes(zf.read(member))
                sources.append(src)
                gmt_args.append(f"{label}={gmt_dest}")

    if not gmt_args:
        raise RuntimeError("Failed to download any MSigDB / Reactome GMT file")

    _run_py(
        py,
        (
            "import sys, pandas as pd\n"
            "out_pq = sys.argv[1]\n"
            "rows = []\n"
            "for spec in sys.argv[2:]:\n"
            "    col, path = spec.split('=', 1)\n"
            "    with open(path, 'r', encoding='utf-8') as fh:\n"
            "        for line in fh:\n"
            "            parts = line.rstrip('\\n').split('\\t')\n"
            "            if len(parts) < 3: continue\n"
            "            pathway = parts[0]\n"
            "            for gene in parts[2:]:\n"
            "                if gene:\n"
            "                    rows.append((col, pathway, gene))\n"
            "pd.DataFrame(rows, columns=['collection', 'pathway', 'gene_symbol']).to_parquet(out_pq, index=False, compression='zstd')\n"
        ),
        [str(msig_pq), *gmt_args],
    )
    return [_record_entry(datalake_root, "pathways/msigdb_human_genesets.parquet", "; ".join(sources), py)]


def _fetch_variants_genetics(datalake_root: Path, py: Path, tmp: Path, force: bool) -> list[dict[str, Any]]:
    out_dir = datalake_root / "variants_genetics"
    out_dir.mkdir(parents=True, exist_ok=True)
    records: list[dict[str, Any]] = []

    cv_pq = out_dir / "clinvar_grch38_summary.parquet"
    if force or not cv_pq.is_file():
        raw = tmp / "variant_summary.txt.gz"
        src = _download_direct(["https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"], raw)
        _run_py(
            py,
            (
                "import sys, pandas as pd, pyarrow as pa, pyarrow.parquet as pq\n"
                "cols = ['AlleleID','Type','Name','GeneSymbol','ClinicalSignificance','ClinSigSimple','RS# (dbSNP)','PhenotypeList','Assembly','Chromosome','Start','Stop','ReviewStatus','VariationID']\n"
                "writer = None\n"
                "for chunk in pd.read_csv(sys.argv[1], sep='\\t', compression='gzip', usecols=lambda c: c in cols, dtype=str, chunksize=250000, low_memory=False):\n"
                "    sub = chunk[chunk['Assembly'] == 'GRCh38'].copy()\n"
                "    if sub.empty: continue\n"
                "    sub = sub.rename(columns={'RS# (dbSNP)': 'rsid'})\n"
                "    table = pa.Table.from_pandas(sub, preserve_index=False)\n"
                "    if writer is None:\n"
                "        writer = pq.ParquetWriter(sys.argv[2], table.schema, compression='zstd')\n"
                "    writer.write_table(table)\n"
                "if writer is not None: writer.close()\n"
            ),
            [str(raw), str(cv_pq)],
        )
        records.append(_record_entry(datalake_root, "variants_genetics/clinvar_grch38_summary.parquet", src, py))

    gn_pq = out_dir / "gnomad_gene_constraint.parquet"
    if force or not gn_pq.is_file():
        raw = tmp / "gnomad_constraint.tsv"
        src = _download_direct(
            [
                "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv",
                "https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/constraint/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz",
            ],
            raw,
        )
        _run_py(
            py,
            (
                "import sys, pandas as pd\n"
                "comp = 'gzip' if sys.argv[3].endswith(('.gz', '.bgz')) else None\n"
                "df = pd.read_csv(sys.argv[1], sep='\\t', compression=comp, low_memory=False)\n"
                "if 'canonical' in df.columns:\n"
                "    canon = df[df['canonical'].astype(str).str.lower() == 'true']\n"
                "    if not canon.empty: df = canon\n"
                "keep = [c for c in ['gene','gene_id','transcript','mane_select','lof.pLI','lof.oe','lof.oe_ci.upper','lof.z_score','mis.z_score','syn.z_score','pLI','oe_lof','oe_lof_upper','lof_z','mis_z','syn_z'] if c in df.columns]\n"
                "df[keep].to_parquet(sys.argv[2], index=False, compression='zstd')\n"
            ),
            [str(raw), str(gn_pq), src],
        )
        records.append(_record_entry(datalake_root, "variants_genetics/gnomad_gene_constraint.parquet", src, py))

    gw_pq = out_dir / "gwas_catalog_associations.parquet"
    if force or not gw_pq.is_file():
        idx_html = tmp / "gwas_latest.html"
        _download_direct(["https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"], idx_html)
        html_text = idx_html.read_text(encoding="utf-8", errors="ignore")
        hrefs = re.findall(r'href="([^"]+)"', html_text)
        candidates = [
            "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/" + h.lstrip("./")
            for h in hrefs
            if "association" in h.lower() and h.lower().endswith((".zip", ".tsv", ".txt", ".gz"))
        ]
        # Prefer alternative or ontology-annotated zip/tsv
        candidates.sort(
            key=lambda u: (
                0 if ("alt" in u.lower() or "ontology" in u.lower()) else 1,
                0 if u.lower().endswith(".zip") else 1,
                len(u),
            )
        )
        if not candidates:
            raise RuntimeError("No GWAS associations file found at https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/")
        raw_gw = tmp / ("gwas_assoc.zip" if candidates[0].lower().endswith(".zip") else "gwas_assoc.tsv")
        src = _download_direct(candidates[:3], raw_gw)
        _run_py(
            py,
            (
                "import sys, zipfile, pandas as pd\n"
                "cols = ['PUBMEDID','DISEASE/TRAIT','REGION','CHR_ID','CHR_POS','REPORTED GENE(S)','MAPPED_GENE','SNPS','STRONGEST SNP-RISK ALLELE','P-VALUE','OR or BETA','STUDY ACCESSION']\n"
                "p = sys.argv[1]\n"
                "if p.endswith('.zip'):\n"
                "    with zipfile.ZipFile(p) as zf:\n"
                "        names = [n for n in zf.namelist() if not n.endswith('/')]\n"
                "        with zf.open(names[0]) as fh:\n"
                "            df = pd.read_csv(fh, sep='\\t', usecols=lambda c: c in cols, dtype=str, low_memory=False)\n"
                "else:\n"
                "    df = pd.read_csv(p, sep='\\t', usecols=lambda c: c in cols, dtype=str, low_memory=False)\n"
                "df.columns = [c.lower().replace(' ', '_').replace('/', '_').replace('(', '').replace(')', '').replace('-', '_') for c in df.columns]\n"
                "df.to_parquet(sys.argv[2], index=False, compression='zstd')\n"
            ),
            [str(raw_gw), str(gw_pq)],
        )
        records.append(_record_entry(datalake_root, "variants_genetics/gwas_catalog_associations.parquet", src, py))

    return records


def _fetch_interactions_expression(datalake_root: Path, py: Path, tmp: Path, force: bool) -> list[dict[str, Any]]:
    out_dir = datalake_root / "interactions_expression"
    out_dir.mkdir(parents=True, exist_ok=True)
    records: list[dict[str, Any]] = []

    hpa_sub_pq = out_dir / "hpa_subcellular_location.parquet"
    if force or not hpa_sub_pq.is_file():
        raw = tmp / "subcellular_location.tsv.zip"
        src = _download_direct(["https://www.proteinatlas.org/download/tsv/subcellular_location.tsv.zip"], raw)
        _run_py(
            py,
            (
                "import sys, zipfile, pandas as pd\n"
                "with zipfile.ZipFile(sys.argv[1]) as zf:\n"
                "    with zf.open(zf.namelist()[0]) as fh:\n"
                "        df = pd.read_csv(fh, sep='\\t', dtype=str, low_memory=False)\n"
                "df.columns = [c.strip().lower().replace(' ', '_') for c in df.columns]\n"
                "df.to_parquet(sys.argv[2], index=False, compression='zstd')\n"
            ),
            [str(raw), str(hpa_sub_pq)],
        )
        records.append(_record_entry(datalake_root, "interactions_expression/hpa_subcellular_location.parquet", src, py))

    hpa_rna_pq = out_dir / "hpa_rna_tissue_consensus.parquet"
    if force or not hpa_rna_pq.is_file():
        raw = tmp / "rna_tissue_consensus.tsv.zip"
        src = _download_direct(["https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip"], raw)
        _run_py(
            py,
            (
                "import sys, zipfile, pandas as pd\n"
                "with zipfile.ZipFile(sys.argv[1]) as zf:\n"
                "    with zf.open(zf.namelist()[0]) as fh:\n"
                "        df = pd.read_csv(fh, sep='\\t', low_memory=False)\n"
                "df.columns = [c.strip().lower().replace(' ', '_') for c in df.columns]\n"
                "df.to_parquet(sys.argv[2], index=False, compression='zstd')\n"
            ),
            [str(raw), str(hpa_rna_pq)],
        )
        records.append(_record_entry(datalake_root, "interactions_expression/hpa_rna_tissue_consensus.parquet", src, py))

    str_pq = out_dir / "string_human_physical_ppi.parquet"
    if force or not str_pq.is_file():
        links_raw = tmp / "9606.protein.physical.links.detailed.v12.0.txt.gz"
        info_raw = tmp / "9606.protein.info.v12.0.txt.gz"
        src_links = _download_direct(
            ["https://stringdb-downloads.org/download/protein.physical.links.detailed.v12.0/9606.protein.physical.links.detailed.v12.0.txt.gz"],
            links_raw,
        )
        src_info = _download_direct(
            ["https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz"],
            info_raw,
        )
        _run_py(
            py,
            (
                "import sys, pandas as pd\n"
                "info = pd.read_csv(sys.argv[2], sep='\\t', compression='gzip', usecols=['#string_protein_id','preferred_name'], dtype=str)\n"
                "id_to_gene = dict(zip(info['#string_protein_id'], info['preferred_name']))\n"
                "df = pd.read_csv(sys.argv[1], sep=' ', compression='gzip')\n"
                "df['gene_a'] = df['protein1'].map(id_to_gene)\n"
                "df['gene_b'] = df['protein2'].map(id_to_gene)\n"
                "df = df[df['combined_score'] >= 400].copy()\n"
                "cols = ['gene_a','gene_b','protein1','protein2','experimental','database','textmining','combined_score']\n"
                "df[cols].to_parquet(sys.argv[3], index=False, compression='zstd')\n"
            ),
            [str(links_raw), str(info_raw), str(str_pq)],
        )
        records.append(_record_entry(datalake_root, "interactions_expression/string_human_physical_ppi.parquet", f"{src_links}; {src_info}", py))

    gtex_pq = out_dir / "gtex_v8_median_tpm.parquet"
    if force or not gtex_pq.is_file():
        raw = tmp / "GTEx_v8_median_tpm.gct.gz"
        src = _download_direct(
            ["https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"],
            raw,
        )
        _run_py(
            py,
            (
                "import sys, pandas as pd\n"
                "df = pd.read_csv(sys.argv[1], sep='\\t', compression='gzip', skiprows=2, low_memory=False)\n"
                "df = df.rename(columns={'Name': 'gene_id', 'Description': 'gene_symbol'})\n"
                "df.to_parquet(sys.argv[2], index=False, compression='zstd')\n"
            ),
            [str(raw), str(gtex_pq)],
        )
        records.append(_record_entry(datalake_root, "interactions_expression/gtex_v8_median_tpm.parquet", src, py))

    return records


def _fetch_pharmacology(datalake_root: Path, py: Path, tmp: Path, force: bool) -> list[dict[str, Any]]:
    out_dir = datalake_root / "pharmacology"
    out_dir.mkdir(parents=True, exist_ok=True)
    mech_pq = out_dir / "drug_target_mechanisms.parquet"
    if not force and mech_pq.is_file():
        return []

    raw = tmp / "chembl_mechanisms.json"
    _run_py(
        py,
        (
            "import json, sys, urllib.request, pandas as pd\n"
            "opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))\n"
            "rows = []\n"
            "url = 'https://www.ebi.ac.uk/chembl/api/data/mechanism.json?limit=1000&offset=0'\n"
            "while url:\n"
            "    req = urllib.request.Request(url, headers={'Accept': 'application/json', 'User-Agent': 'PhaSeAgent-Datalake/1.0'})\n"
            "    with opener.open(req, timeout=60) as resp:\n"
            "        data = json.loads(resp.read().decode('utf-8'))\n"
            "    for m in data.get('mechanisms', []):\n"
            "        rows.append({\n"
            "            'molecule_chembl_id': m.get('molecule_chembl_id'),\n"
            "            'target_chembl_id': m.get('target_chembl_id'),\n"
            "            'action_type': m.get('action_type'),\n"
            "            'mechanism_of_action': m.get('mechanism_of_action'),\n"
            "            'direct_interaction': m.get('direct_interaction'),\n"
            "            'disease_efficacy': m.get('disease_efficacy'),\n"
            "            'max_phase': m.get('max_phase'),\n"
            "            'selectivity_comment': m.get('selectivity_comment'),\n"
            "        })\n"
            "    nxt = (data.get('page_meta') or {}).get('next')\n"
            "    url = ('https://www.ebi.ac.uk' + nxt) if nxt else None\n"
            "pd.DataFrame(rows).to_parquet(sys.argv[1], index=False, compression='zstd')\n"
        ),
        [str(mech_pq)],
    )
    return [
        _record_entry(
            datalake_root,
            "pharmacology/drug_target_mechanisms.parquet",
            "https://www.ebi.ac.uk/chembl/api/data/mechanism.json",
            py,
        )
    ]


def collect_status(home_override: str | Path | None = None) -> dict[str, Any]:
    root = get_datalake_root(home_override)
    categories: dict[str, Any] = {}
    for cat, files in EXPECTED_FILES.items():
        if cat == "assets":
            depmap_ok = (root / "depmap").exists()
            llps_ok = (root / "llps").exists()
            categories[cat] = {"ready": depmap_ok and llps_ok, "depmap": depmap_ok, "llps": llps_ok}
        else:
            file_states = {rel: (root / rel).is_file() for rel in files}
            categories[cat] = {"ready": all(file_states.values()), "files": file_states}
    manifest_path = root / "manifest.json"
    return {
        "datalake_root": str(root),
        "manifest_exists": manifest_path.is_file(),
        "categories": categories,
    }


def _write_manifest_and_readme(root: Path, new_records: Sequence[dict[str, Any]], asset_records: Sequence[dict[str, Any]]) -> None:
    manifest_path = root / "manifest.json"
    existing: dict[str, Any] = {"files": {}, "assets": []}
    if manifest_path.is_file():
        try:
            existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            pass
    files_map: dict[str, Any] = dict(existing.get("files", {}))
    for rec in new_records:
        files_map[rec["path"]] = rec
    manifest = {
        "schema_version": 1,
        "datalake_root": str(root),
        "updated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "assets": list(asset_records) if asset_records else existing.get("assets", []),
        "files": files_map,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    readme = [
        "# PhaSeAgent Local Reference Data Lake",
        "",
        "Mounted read-only inside agent sandboxes via `$PHASEAGENT_DATALAKE_ROOT`.",
        "Query `.parquet` tables directly with `duckdb` or `pandas` in `bio-core` (or `arrow`/`nanoparquet` in R) before calling remote APIs.",
        "",
        "## Available Parquet Tables",
        "",
    ]
    for path_key, meta in sorted(files_map.items()):
        readme.append(f"- `{path_key}`: {meta.get('rows', '?')} rows, cols={', '.join(meta.get('columns', []))}")
    (root / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="phaseagent datalake", description="Manage PhaSeAgent Biomni-style local data lake")
    parser.add_argument("--home", default=None, help="Override PHASEAGENT_HOME")
    sub = parser.add_subparsers(dest="subcommand", required=True)

    p_status = sub.add_parser("status", help="Show local data lake status")
    p_status.add_argument("--json", action="store_true")

    p_fetch = sub.add_parser("fetch", help="Fetch and index local reference tables (direct, zero-proxy)")
    p_fetch.add_argument("targets", nargs="*", default=["all"], help=f"Categories ({', '.join(CATEGORIES)}, all)")
    p_fetch.add_argument("--force", action="store_true", help="Re-download and rebuild existing Parquet files")

    sub.add_parser("verify", help="Verify manifest checksums and Parquet readability")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    root = get_datalake_root(args.home)

    if args.subcommand == "status":
        data = collect_status(args.home)
        if args.json:
            print(json.dumps(data, indent=2, ensure_ascii=False))
            return 0
        print(f"PHASEAGENT_DATALAKE_ROOT: {data['datalake_root']}")
        for cat, info in data["categories"].items():
            state = "ready" if info["ready"] else "incomplete"
            print(f"  - {cat:24s} [{state}]")
        return 0

    if args.subcommand == "fetch":
        targets = list(CATEGORIES) if "all" in args.targets else args.targets
        for t in targets:
            if t not in CATEGORIES:
                print(f"Unknown datalake category: {t}", file=sys.stderr)
                return 2
        root.mkdir(parents=True, exist_ok=True)
        py = _resolve_bio_core_python(args.home)
        new_records: list[dict[str, Any]] = []
        asset_records: list[dict[str, Any]] = []
        with tempfile.TemporaryDirectory(prefix="pa-datalake-", dir="/tmp") as tmpdir:
            tmp = Path(tmpdir)
            for cat in targets:
                print(f"[datalake] Fetching {cat} (direct, no proxy)...", flush=True)
                if cat == "assets":
                    asset_records = _fetch_assets(root)
                elif cat == "id_mapping":
                    new_records.extend(_fetch_id_mapping(root, py, tmp, args.force))
                elif cat == "pathways":
                    new_records.extend(_fetch_pathways(root, py, tmp, args.force))
                elif cat == "variants_genetics":
                    new_records.extend(_fetch_variants_genetics(root, py, tmp, args.force))
                elif cat == "interactions_expression":
                    new_records.extend(_fetch_interactions_expression(root, py, tmp, args.force))
                elif cat == "pharmacology":
                    new_records.extend(_fetch_pharmacology(root, py, tmp, args.force))
        _write_manifest_and_readme(root, new_records, asset_records)
        print(f"[datalake] Done. Manifest at {root / 'manifest.json'}")
        return 0

    if args.subcommand == "verify":
        manifest_path = root / "manifest.json"
        if not manifest_path.is_file():
            print(f"Missing manifest: {manifest_path}", file=sys.stderr)
            return 1
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        files_map = manifest.get("files", {})
        expected_all = [rel for cat_files in EXPECTED_FILES.values() for rel in cat_files]
        missing = [rel for rel in expected_all if not (root / rel).is_file()]
        if missing:
            print(f"Missing datalake files: {missing}", file=sys.stderr)
            return 1
        for rel, meta in files_map.items():
            fpath = root / rel
            if not fpath.is_file():
                print(f"Missing file in manifest: {fpath}", file=sys.stderr)
                return 1
            actual_sha = sha256_file(fpath)
            if actual_sha != meta.get("sha256"):
                print(f"Checksum mismatch for {rel}: {actual_sha} != {meta.get('sha256')}", file=sys.stderr)
                return 1
        print(f"Verified {len(files_map)} Parquet files in {root}")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
