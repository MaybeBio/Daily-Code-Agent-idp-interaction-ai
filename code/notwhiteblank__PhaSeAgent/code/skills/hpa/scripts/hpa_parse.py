import argparse
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

_FIELD_SPECS = [
    ("gene_info", "基因基本信息:符号/同义词/Ensembl/UniProt/描述/染色体位置", "both"),
    ("protein_class", "HPA 蛋白分类列表", "both"),
    ("evidence", "蛋白证据等级(总览 + HPA/UniProt/NeXtProt 分项)", "both"),
    ("function_keywords", "UniProt 关键词:生物过程与分子功能", "json"),
    ("disease", "疾病关联(UniProt 疾病关键词 + 癌症相关等)", "json"),
    ("subcellular", "亚细胞定位:主/次定位、全部定位、IF 可靠性、分泌组、CCD", "json"),
    ("rna_categories", "RNA 表达分类:各数据集的组织/细胞类型特异性与分布", "json"),
    ("protein_categories", "蛋白表达分类:组织与细胞类型特异性/分布", "json"),
    ("cancer_prognostics", "癌症预后关联(仅返回有数据的癌种)", "json"),
    ("blood_concentration", "血液蛋白浓度(免疫法/质谱)", "json"),
    ("expression_clusters", "表达聚类(组织/脑/血/细胞系/单细胞)", "json"),
    ("interactions", "蛋白互作数量", "json"),
    ("antibodies", "可用抗体、RRID 与 IHC 可靠性", "json"),
    ("predicted_location", "预测定位(信号肽/跨膜预测)", "xml"),
    ("tissue_protein", "组织蛋白表达明细:逐组织 IHC 水平 + 细胞类型细分", "xml"),
    ("tissue_rna", "组织 RNA 表达明细:共识数据集逐组织 nTPM", "xml"),
    ("subcellular_detail", "亚细胞定位明细:ICC/IF 描述、验证等级、定位与状态", "xml"),
    ("cell_type_rna", "细胞类型 RNA 表达明细:单细胞类型数据", "xml"),
]

_RNA_CATEGORY_MAP = {
    "tissue": ("RNA tissue specificity", "RNA tissue distribution", "RNA tissue specificity score", "RNA tissue specific nTPM"),
    "single_cell_type": ("RNA single cell type specificity", "RNA single cell type distribution", "RNA single cell type specificity score", "RNA single cell type specific nCPM"),
    "single_cell_type_group": ("RNA single cell type group specificity", "RNA single cell type group distribution", "RNA single cell type group specificity score", "RNA single cell type group specific nCPM"),
    "single_nuclei_brain": ("RNA single nuclei brain specificity", "RNA single nuclei brain distribution", "RNA single nuclei brain specificity score", "RNA single nuclei brain specific nTPM"),
    "cancer": ("RNA cancer specificity", "RNA cancer distribution", "RNA cancer specificity score", "RNA cancer specific pTPM"),
    "brain_regional": ("RNA brain regional specificity", "RNA brain regional distribution", "RNA brain regional specificity score", "RNA brain regional specific nTPM"),
    "blood_cell": ("RNA blood cell specificity", "RNA blood cell distribution", "RNA blood cell specificity score", "RNA blood cell specific nTPM"),
    "blood_lineage": ("RNA blood lineage specificity", "RNA blood lineage distribution", "RNA blood lineage specificity score", "RNA blood lineage specific nTPM"),
    "cell_line": ("RNA cell line specificity", "RNA cell line distribution", "RNA cell line specificity score", "RNA cell line specific nTPM"),
    "mouse_brain_regional": ("RNA mouse brain regional specificity", "RNA mouse brain regional distribution", "RNA mouse brain regional specificity score", "RNA mouse brain regional specific nTPM"),
    "pig_brain_regional": ("RNA pig brain regional specificity", "RNA pig brain regional distribution", "RNA pig brain regional specificity score", "RNA pig brain regional specific nTPM"),
}


def _j_gene_info(d):
    return {
        "gene": d.get("Gene"),
        "synonyms": d.get("Gene synonym") or [],
        "ensembl": d.get("Ensembl"),
        "uniprot": d.get("Uniprot") or [],
        "description": d.get("Gene description"),
        "chromosome": d.get("Chromosome"),
        "position": d.get("Position"),
    }


def _j_protein_class(d):
    return d.get("Protein class") or []


def _j_evidence(d):
    return {
        "summary": d.get("Evidence"),
        "hpa": d.get("HPA evidence"),
        "uniprot": d.get("UniProt evidence"),
        "nextprot": d.get("NeXtProt evidence"),
    }


def _j_function_keywords(d):
    return {
        "biological_process": d.get("Biological process") or [],
        "molecular_function": d.get("Molecular function") or [],
    }


def _j_disease(d):
    return d.get("Disease involvement") or []


def _j_subcellular(d):
    return {
        "main_location": d.get("Subcellular main location") or [],
        "additional_location": d.get("Subcellular additional location") or [],
        "locations": d.get("Subcellular location") or [],
        "reliability_if": d.get("Reliability (IF)"),
        "secretome_location": d.get("Secretome location"),
        "secretome_function": d.get("Secretome function"),
        "ccd_protein": d.get("CCD Protein"),
        "ccd_transcript": d.get("CCD Transcript"),
    }


def _j_rna_categories(d):
    out = {}
    for key, (spec, dist, score, value) in _RNA_CATEGORY_MAP.items():
        out[key] = {
            "specificity": d.get(spec),
            "distribution": d.get(dist),
            "score": d.get(score),
            "value": d.get(value),
        }
    out["tissue_cell_type_enrichment"] = d.get("RNA tissue cell type enrichment") or []
    return out


def _j_protein_categories(d):
    return {
        "tissue": {
            "specificity": d.get("Protein tissue specificity"),
            "distribution": d.get("Protein tissue distribution"),
        },
        "cell_type": {
            "specificity": d.get("Protein cell type specificity"),
            "distribution": d.get("Protein cell type distribution"),
        },
    }


def _j_cancer_prognostics(d):
    out = []
    for key, value in d.items():
        if not key.startswith("Cancer prognostics - ") or not isinstance(value, dict):
            continue
        out.append(
            {
                "cancer": key[len("Cancer prognostics - "):],
                "prognostic_type": value.get("prognostic type"),
                "prognostic": value.get("prognostic"),
                "is_prognostic": value.get("is_prognostic"),
                "p_val": value.get("p_val"),
            }
        )
    return out


def _j_blood_concentration(d):
    return {
        "immunoassay_pg_per_l": d.get("Blood concentration - Conc. blood IM [pg/L]"),
        "mass_spec_pg_per_l": d.get("Blood concentration - Conc. blood MS [pg/L]"),
    }


def _j_expression_clusters(d):
    return {
        "blood": d.get("Blood expression cluster"),
        "tissue": d.get("Tissue expression cluster"),
        "brain": d.get("Brain expression cluster"),
        "cell_line": d.get("Cell line expression cluster"),
        "single_cell": d.get("Single cell expression cluster"),
    }


def _j_interactions(d):
    return {"count": d.get("Interactions")}


def _j_antibodies(d):
    return {
        "ids": d.get("Antibody") or [],
        "rrid": d.get("Antibody RRID") or {},
        "reliability_ih": d.get("Reliability (IH)"),
        "reliability_mouse_brain": d.get("Reliability (Mouse Brain)"),
    }


def _x_entry_from_path(path):
    tree = ET.parse(path)
    root = tree.getroot()
    if root.tag != "proteinAtlas":
        raise ValueError("invalid_entry")
    entry = root.find("entry")
    if entry is None:
        raise ValueError("invalid_entry")
    return entry


def _x_ensembl(entry):
    url = entry.get("url") or ""
    match = re.search(r"(ENSG\d+)", url)
    return match.group(1) if match else None


def _x_gene_info(entry):
    uniprot, ncbi = [], []
    ident = entry.find("identifier")
    if ident is not None:
        for xr in ident.findall("xref"):
            db = (xr.get("db") or "").lower()
            if "uniprot" in db:
                uniprot.append(xr.get("id"))
            elif "ncbi" in db:
                ncbi.append(xr.get("id"))
    return {
        "gene": entry.findtext("name"),
        "synonyms": [s.text for s in entry.findall("synonym") if s.text],
        "ensembl": _x_ensembl(entry),
        "uniprot": uniprot,
        "ncbi_gene_id": ncbi,
        "description": None,
        "chromosome": None,
        "position": None,
    }


def _x_protein_class(entry):
    node = entry.find("proteinClasses")
    if node is None:
        return []
    return [c.get("name") for c in node.findall("proteinClass") if c.get("name")]


def _x_evidence(entry):
    node = entry.find("proteinEvidence")
    if node is None:
        return {"summary": None}
    out = {"summary": node.get("evidence")}
    for ev in node.findall("evidence"):
        source = (ev.get("source") or "").lower()
        if source:
            out[source] = ev.get("evidence")
    return out


def _x_predicted_location(entry):
    return {"predicted_location": entry.findtext("predictedLocation")}


def _x_tissue_protein(entry):
    node = entry.find("tissueExpression")
    if node is None:
        return {"summary": None, "verification": None, "tissues": []}
    tissues = []
    for data in node.findall("data"):
        cells = [
            {"cell_type": tc.findtext("cellType"), "level": tc.findtext("level")}
            for tc in data.findall("tissueCell")
        ]
        tissues.append(
            {"tissue": data.findtext("tissue"), "level": data.findtext("level"), "cell_types": cells}
        )
    return {
        "summary": node.findtext("summary"),
        "verification": node.findtext("verification"),
        "tissues": tissues,
    }


def _x_consensus_rna(entry):
    for node in entry.findall("rnaExpression"):
        if node.get("assayType") == "consensusTissue":
            return node
    nodes = entry.findall("rnaExpression")
    return nodes[0] if nodes else None


def _x_tissue_rna(entry):
    node = _x_consensus_rna(entry)
    if node is None:
        return {"specificity": None, "distribution": None, "cluster": None, "tissues": []}
    tissues = []
    for data in node.findall("data"):
        ntpm = None
        for level in data.findall("level"):
            if level.get("type") == "normalizedRNAExpression":
                ntpm = level.get("expRNA")
                break
        tissues.append({"tissue": data.findtext("tissue"), "ntpm": ntpm})
    return {
        "specificity": node.findtext("rnaSpecificity"),
        "distribution": node.findtext("rnaDistribution"),
        "cluster": node.findtext("rnaExpressionCluster"),
        "tissues": tissues,
    }


def _x_subcellular_detail(entry):
    node = entry.find("cellExpression")
    if node is None:
        return {"summary": None, "verification": None, "image_url": None, "locations": []}
    image_url = None
    image = node.find("image")
    if image is not None:
        image_url = image.findtext("imageUrl")
    locations = []
    data = node.find("data")
    if data is not None:
        for loc in data.findall("location"):
            locations.append({"location": (loc.text or "").strip(), "status": loc.get("status")})
    return {
        "summary": node.findtext("summary"),
        "verification": node.findtext("verification"),
        "image_url": image_url,
        "locations": locations,
    }


def _x_cell_type_rna(entry):
    node = entry.find("cellTypeExpression")
    if node is None:
        return {"specificity": None, "distribution": None, "cluster": None, "cell_types": []}
    cell_types = []
    for sc in node.findall("singleCellTypeExpression"):
        item = {}
        for child in sc:
            item[child.tag] = (child.text or "").strip() or dict(child.attrib)
        if item:
            cell_types.append(item)
    return {
        "specificity": node.findtext("cellTypeSpecificity"),
        "distribution": node.findtext("cellTypeDistribution"),
        "cluster": node.findtext("cellTypeExpressionCluster"),
        "cell_types": cell_types,
    }


_EXTRACTORS_JSON = {
    "gene_info": _j_gene_info,
    "protein_class": _j_protein_class,
    "evidence": _j_evidence,
    "function_keywords": _j_function_keywords,
    "disease": _j_disease,
    "subcellular": _j_subcellular,
    "rna_categories": _j_rna_categories,
    "protein_categories": _j_protein_categories,
    "cancer_prognostics": _j_cancer_prognostics,
    "blood_concentration": _j_blood_concentration,
    "expression_clusters": _j_expression_clusters,
    "interactions": _j_interactions,
    "antibodies": _j_antibodies,
}

_EXTRACTORS_XML = {
    "gene_info": _x_gene_info,
    "protein_class": _x_protein_class,
    "evidence": _x_evidence,
    "predicted_location": _x_predicted_location,
    "tissue_protein": _x_tissue_protein,
    "tissue_rna": _x_tissue_rna,
    "subcellular_detail": _x_subcellular_detail,
    "cell_type_rna": _x_cell_type_rna,
}


def _md_table(headers, rows):
    out = ["| " + " | ".join(headers) + " |", "| " + " | ".join("---" for _ in headers) + " |"]
    for row in rows:
        out.append("| " + " | ".join("" if cell is None else str(cell) for cell in row) + " |")
    return "\n".join(out)


def _md_kv(pairs):
    lines = []
    for key, value in pairs:
        if value in (None, "", [], {}):
            continue
        if isinstance(value, list):
            value = ", ".join(str(v) for v in value)
        lines.append(f"- **{key}**: {value}")
    return "\n".join(lines)


def _md_gene_info(v):
    block = _md_kv(
        [
            ("Gene", v.get("gene")),
            ("Synonyms", v.get("synonyms")),
            ("Ensembl", v.get("ensembl")),
            ("UniProt", v.get("uniprot")),
            ("NCBI GeneID", v.get("ncbi_gene_id")),
            ("Description", v.get("description")),
            ("Chromosome", v.get("chromosome")),
            ("Position", v.get("position")),
        ]
    )
    return "" if not block else "## Gene Information\n\n" + block


def _md_protein_class(v):
    return "" if not v else "## Protein Class\n\n" + "\n".join(f"- {c}" for c in v)


def _md_evidence(v):
    block = _md_kv(
        [
            ("Summary", v.get("summary")),
            ("HPA", v.get("hpa")),
            ("UniProt", v.get("uniprot")),
            ("NeXtProt", v.get("nextprot")),
        ]
    )
    return "" if not block else "## Evidence\n\n" + block


def _md_function_keywords(v):
    parts = []
    if v.get("biological_process"):
        parts.append("**Biological process**: " + ", ".join(v["biological_process"]))
    if v.get("molecular_function"):
        parts.append("**Molecular function**: " + ", ".join(v["molecular_function"]))
    return "" if not parts else "## Function Keywords\n\n" + "\n\n".join(parts)


def _md_disease(v):
    return "" if not v else "## Disease Involvement\n\n" + "\n".join(f"- {d}" for d in v)


def _md_subcellular(v):
    block = _md_kv(
        [
            ("Main location", v.get("main_location")),
            ("Additional location", v.get("additional_location")),
            ("All locations", v.get("locations")),
            ("Reliability (IF)", v.get("reliability_if")),
            ("Secretome location", v.get("secretome_location")),
            ("Secretome function", v.get("secretome_function")),
            ("CCD protein", v.get("ccd_protein")),
            ("CCD transcript", v.get("ccd_transcript")),
        ]
    )
    return "" if not block else "## Subcellular Location\n\n" + block


def _md_rna_categories(v):
    rows = []
    for key, item in v.items():
        if key == "tissue_cell_type_enrichment":
            continue
        if not (item.get("specificity") or item.get("distribution")):
            continue
        rows.append((key, item.get("specificity"), item.get("distribution")))
    if not rows:
        return ""
    table = _md_table(["Dataset", "Specificity", "Distribution"], rows)
    parts = [table]
    enrich = v.get("tissue_cell_type_enrichment") or []
    if enrich:
        parts.append("**Tissue cell type enrichment**: " + ", ".join(enrich))
    return "## RNA Expression Categories\n\n" + "\n\n".join(parts)


def _md_protein_categories(v):
    rows = []
    for key, item in v.items():
        if not (item.get("specificity") or item.get("distribution")):
            continue
        rows.append((key, item.get("specificity"), item.get("distribution")))
    if not rows:
        return ""
    return "## Protein Expression Categories\n\n" + _md_table(
        ["Dataset", "Specificity", "Distribution"], rows
    )


def _md_cancer_prognostics(v):
    rows = [
        (p["cancer"], p["prognostic_type"], p["prognostic"], p["is_prognostic"], p["p_val"])
        for p in v
    ]
    if not rows:
        return ""
    return "## Cancer Prognostics\n\n" + _md_table(
        ["Cancer", "Type", "Prognosis", "Significant", "p-value"], rows
    )


def _md_blood_concentration(v):
    block = _md_kv(
        [
            ("Immunoassay [pg/L]", v.get("immunoassay_pg_per_l")),
            ("Mass spectrometry [pg/L]", v.get("mass_spec_pg_per_l")),
        ]
    )
    return "" if not block else "## Blood Concentration\n\n" + block


def _md_expression_clusters(v):
    block = _md_kv(
        [
            ("Tissue", v.get("tissue")),
            ("Brain", v.get("brain")),
            ("Blood", v.get("blood")),
            ("Cell line", v.get("cell_line")),
            ("Single cell", v.get("single_cell")),
        ]
    )
    return "" if not block else "## Expression Clusters\n\n" + block


def _md_interactions(v):
    if v.get("count") is None:
        return ""
    return f"## Interactions\n\nInteracting with {v['count']} proteins"


def _md_antibodies(v):
    parts = []
    if v.get("ids"):
        parts.append("**Antibodies**: " + ", ".join(v["ids"]))
    if v.get("reliability_ih"):
        parts.append(f"**Reliability (IHC)**: {v['reliability_ih']}")
    if v.get("reliability_mouse_brain"):
        parts.append(f"**Reliability (Mouse Brain)**: {v['reliability_mouse_brain']}")
    return "" if not parts else "## Antibodies\n\n" + "\n\n".join(parts)


def _md_predicted_location(v):
    if not v.get("predicted_location"):
        return ""
    return f"## Predicted Location\n\n{v['predicted_location']}"


def _md_tissue_protein(v):
    if not v.get("tissues"):
        return ""
    parts = []
    if v.get("summary"):
        parts.append(v["summary"])
    if v.get("verification"):
        parts.append(f"**Verification**: {v['verification']}")
    rows = [(t["tissue"], t["level"]) for t in v["tissues"]]
    parts.append(_md_table(["Tissue", "Level"], rows))
    return "## Tissue Protein Expression (IHC)\n\n" + "\n\n".join(parts)


def _md_tissue_rna(v):
    if not v.get("tissues"):
        return ""
    parts = []
    head = _md_kv(
        [
            ("Specificity", v.get("specificity")),
            ("Distribution", v.get("distribution")),
            ("Cluster", v.get("cluster")),
        ]
    )
    if head:
        parts.append(head)
    rows = [(t["tissue"], t["ntpm"]) for t in v["tissues"]]
    parts.append(_md_table(["Tissue", "nTPM"], rows))
    return "## Tissue RNA Expression\n\n" + "\n\n".join(parts)


def _md_subcellular_detail(v):
    if not (v.get("summary") or v.get("locations")):
        return ""
    parts = []
    if v.get("summary"):
        parts.append(v["summary"])
    if v.get("verification"):
        parts.append(f"**Verification**: {v['verification']}")
    if v.get("locations"):
        rows = [(loc["location"], loc["status"]) for loc in v["locations"]]
        parts.append(_md_table(["Location", "Status"], rows))
    if v.get("image_url"):
        parts.append(f"![ICC image]({v['image_url']})")
    return "## Subcellular Location (ICC/IF)\n\n" + "\n\n".join(parts)


def _md_cell_type_rna(v):
    if not (v.get("specificity") or v.get("distribution") or v.get("cell_types")):
        return ""
    parts = []
    head = _md_kv(
        [
            ("Specificity", v.get("specificity")),
            ("Distribution", v.get("distribution")),
            ("Cluster", v.get("cluster")),
        ]
    )
    if head:
        parts.append(head)
    if v.get("cell_types"):
        keys = []
        for item in v["cell_types"]:
            for key in item:
                if key not in keys:
                    keys.append(key)
        rows = [[item.get(key) for key in keys] for item in v["cell_types"]]
        parts.append(_md_table(keys, rows))
    return "## Cell Type RNA Expression\n\n" + "\n\n".join(parts)


_MD_RENDERERS = {
    "gene_info": _md_gene_info,
    "protein_class": _md_protein_class,
    "evidence": _md_evidence,
    "function_keywords": _md_function_keywords,
    "disease": _md_disease,
    "subcellular": _md_subcellular,
    "rna_categories": _md_rna_categories,
    "protein_categories": _md_protein_categories,
    "cancer_prognostics": _md_cancer_prognostics,
    "blood_concentration": _md_blood_concentration,
    "expression_clusters": _md_expression_clusters,
    "interactions": _md_interactions,
    "antibodies": _md_antibodies,
    "predicted_location": _md_predicted_location,
    "tissue_protein": _md_tissue_protein,
    "tissue_rna": _md_tissue_rna,
    "subcellular_detail": _md_subcellular_detail,
    "cell_type_rna": _md_cell_type_rna,
}


def _emit_error(code, message):
    print(json.dumps({"ok": False, "error": {"code": code, "message": message}}, ensure_ascii=False))


def _field_source(name):
    return next(source for field, _, source in _FIELD_SPECS if field == name)


def _fields_for_kind(kind):
    if kind == "json":
        return [name for name, _, source in _FIELD_SPECS if source in ("json", "both")]
    return [name for name, _, source in _FIELD_SPECS if source in ("xml", "both")]


def _load(path):
    text = path.read_text(encoding="utf-8")
    stripped = text.lstrip()
    if stripped.startswith("{"):
        data = json.loads(text)
        if not isinstance(data, dict) or not data.get("Ensembl"):
            raise ValueError("invalid_entry")
        return "json", data
    if stripped.startswith("<"):
        try:
            entry = _x_entry_from_path(path)
        except ET.ParseError as exc:
            raise ValueError(f"invalid_xml: {exc}")
        return "xml", entry
    raise ValueError("invalid_format")


def build_summary(kind, data):
    if kind == "json":
        gene = _j_gene_info(data)
        sub = _j_subcellular(data)
        rna = _j_rna_categories(data)
        prot = _j_protein_categories(data)
        return {
            "gene": gene["gene"],
            "ensembl": gene["ensembl"],
            "uniprot": gene["uniprot"],
            "description": gene["description"],
            "evidence": data.get("Evidence"),
            "protein_class": (data.get("Protein class") or [])[:6],
            "disease": (data.get("Disease involvement") or [])[:6],
            "subcellular_main": sub["main_location"],
            "subcellular_additional": sub["additional_location"],
            "reliability_if": sub["reliability_if"],
            "rna_tissue": {
                "specificity": rna["tissue"]["specificity"],
                "distribution": rna["tissue"]["distribution"],
            },
            "protein_tissue": prot["tissue"],
            "interactions": data.get("Interactions"),
        }
    gene = _x_gene_info(data)
    sub = _x_subcellular_detail(data)
    rna = _x_tissue_rna(data)
    prot = _x_tissue_protein(data)
    return {
        "gene": gene["gene"],
        "ensembl": gene["ensembl"],
        "uniprot": gene["uniprot"],
        "evidence": _x_evidence(data).get("summary"),
        "protein_class": _x_protein_class(data)[:6],
        "predicted_location": data.findtext("predictedLocation"),
        "subcellular_summary": sub["summary"],
        "subcellular_locations": [loc["location"] for loc in sub["locations"]],
        "subcellular_verification": sub["verification"],
        "tissue_protein_summary": prot["summary"],
        "tissue_protein_verification": prot["verification"],
        "rna_tissue": {
            "specificity": rna["specificity"],
            "distribution": rna["distribution"],
            "cluster": rna["cluster"],
        },
    }


def main(argv=None):
    parser = argparse.ArgumentParser(prog="hpa_parse")
    parser.add_argument("raw_file", nargs="?")
    parser.add_argument("--out", default="./hpa")
    parser.add_argument("--fields")
    parser.add_argument("--list-fields", action="store_true")
    parser.add_argument("--format", default="json")
    args = parser.parse_args(argv)
    if args.list_fields and args.fields:
        _emit_error("conflicting_args", "--list-fields 与 --fields 不能同时使用")
        return 2
    if args.list_fields:
        print(
            json.dumps(
                {
                    "ok": True,
                    "fields": [
                        {"name": name, "description": description, "source": source}
                        for name, description, source in _FIELD_SPECS
                    ],
                },
                ensure_ascii=False,
            )
        )
        return 0
    if args.fields:
        if args.format not in ("json", "md"):
            _emit_error("unsupported_format", f"暂不支持输出格式: {args.format}")
            return 2
        names = [x.strip() for x in args.fields.split(",") if x.strip()]
        available = [name for name, _, _ in _FIELD_SPECS]
        unknown = [n for n in names if n not in available]
        if unknown:
            _emit_error(
                "unknown_field",
                "未知字段: " + ", ".join(unknown) + "。可用字段: " + ", ".join(available),
            )
            return 2
        raw = Path(args.raw_file) if args.raw_file else None
        if raw is None:
            _emit_error("file_not_found", "未指定输入文件")
            return 2
        try:
            kind, data = _load(raw)
        except FileNotFoundError:
            _emit_error("file_not_found", f"File not found: {raw}")
            return 2
        except (json.JSONDecodeError, UnicodeDecodeError, OSError) as exc:
            _emit_error("invalid_json", str(exc))
            return 2
        except ValueError as exc:
            message = str(exc)
            code = message.split(":")[0] if message.startswith(("invalid_entry", "invalid_xml", "invalid_format")) else "invalid_entry"
            _emit_error(code, message)
            return 2
        extractors = _EXTRACTORS_JSON if kind == "json" else _EXTRACTORS_XML
        warnings = [
            f"字段 {n} 需要 {'XML' if _field_source(n) == 'xml' else 'JSON'} 输入,当前输入为 {kind.upper()}"
            for n in names
            if n not in extractors
        ]
        if args.format == "md":
            fragments = [_MD_RENDERERS[n](extractors[n](data)) for n in names if n in extractors]
            sys.stdout.write("\n\n".join(f for f in fragments if f))
            return 0
        fields = {n: extractors[n](data) for n in names if n in extractors}
        gene = extractors["gene_info"](data)
        print(
            json.dumps(
                {
                    "ok": True,
                    "gene": gene.get("gene"),
                    "ensembl": gene.get("ensembl"),
                    "input_format": kind,
                    "mode": "fields",
                    "fields": fields,
                    "warnings": warnings,
                },
                ensure_ascii=False,
            )
        )
        return 0
    raw = Path(args.raw_file) if args.raw_file else None
    if raw is None:
        _emit_error("file_not_found", "未指定输入文件")
        return 2
    try:
        kind, data = _load(raw)
    except FileNotFoundError:
        _emit_error("file_not_found", f"File not found: {raw}")
        return 2
    except (json.JSONDecodeError, UnicodeDecodeError, OSError) as exc:
        _emit_error("invalid_json", str(exc))
        return 2
    except ValueError as exc:
        message = str(exc)
        code = message.split(":")[0] if message.startswith(("invalid_entry", "invalid_xml", "invalid_format")) else "invalid_entry"
        _emit_error(code, message)
        return 2
    extractors = _EXTRACTORS_JSON if kind == "json" else _EXTRACTORS_XML
    fragments = [_MD_RENDERERS[name](extractors[name](data)) for name in extractors]
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    gene = extractors["gene_info"](data)
    stem = gene.get("gene") or gene.get("ensembl") or raw.stem
    md_path = out_dir / f"{stem}.md"
    md_path.write_text("\n\n".join(f for f in fragments if f) + "\n", encoding="utf-8")
    result = {
        "ok": True,
        "gene": gene.get("gene"),
        "ensembl": gene.get("ensembl"),
        "input_format": kind,
        "md_path": str(md_path.resolve()),
        "summary": build_summary(kind, data),
    }
    print(json.dumps(result, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
