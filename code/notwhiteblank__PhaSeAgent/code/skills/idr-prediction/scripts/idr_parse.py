import argparse
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path


class ParseError(Exception):
    def __init__(self, code, message):
        self.code = code
        self.message = message
        super().__init__(f"{code}: {message}")


# ---------------- 输入分类 ----------------

def _classify_dict(data):
    if any(k.startswith(("curated-", "derived-", "homology-")) for k in data):
        return "mobidb_api"
    return "mobidb_local"


def classify_input(text):
    if text is None or text.strip() == "":
        raise ParseError("empty_input",
                         "输入为空(MobiDB 对不存在条目返回 200+空 body 的常见信号;建议回退本地预测 idr_local.py)")
    try:
        data = json.loads(text)
    except json.JSONDecodeError as exc:
        lines = [ln for ln in text.splitlines() if ln.strip()]
        if not lines:
            raise ParseError("empty_input",
                             "输入为空(MobiDB 对不存在条目返回 200+空 body 的常见信号;建议回退本地预测 idr_local.py)")
        records = []
        for ln in lines:
            try:
                rec = json.loads(ln)
            except json.JSONDecodeError as e:
                raise ParseError("invalid_json", f"NDJSON 行解析失败: {e}")
            if not isinstance(rec, dict) or "acc" not in rec:
                raise ParseError("invalid_input", "NDJSON 行必须为含 acc 的 JSON 对象")
            records.append(rec)
        return ("mobidb_local_ndjson", records)
    if isinstance(data, list):
        if data and all(isinstance(e, dict) and "uniprotAccession" in e for e in data):
            return ("afdb_metadata", data)
        raise ParseError("invalid_input", "无法识别输入:JSON 列表但非 AlphaFoldDB 元数据")
    if isinstance(data, dict):
        if "residueNumber" in data and "confidenceScore" in data:
            return ("afdb_confidence", data)
        if "acc" in data:
            return (_classify_dict(data), data)
        raise ParseError("invalid_input", "无法识别输入:JSON 对象既非 MobiDB 条目亦非 AFDB confidence")
    raise ParseError("invalid_input", "无法识别输入类型")


# ---------------- 字段注册 ----------------

_FIELD_SPECS = [
    ("meta_acc", "存取号(UniProt acc;本地输入为 FASTA 头)"),
    ("meta_gene", "基因名(仅 MobiDB API)"),
    ("meta_name", "蛋白名(仅 MobiDB API)"),
    ("meta_organism", "物种(仅 MobiDB API)"),
    ("meta_length", "序列长度"),
    ("meta_reviewed", "是否 Swiss-Prot reviewed(仅 MobiDB API)"),
    ("sequence", "氨基酸序列(仅 MobiDB API)"),
    ("consensus_mobidb_lite", "MobiDB-lite 共识:≥5/8 预测器同意+形态学平滑;含逐残基同意度 scores"),
    ("consensus_majority", "简单多数票共识(无平滑)"),
    ("predictor_disembl_hl", "DisEMBL Hot Loop:X-ray 热环区"),
    ("predictor_disembl_rem465", "DisEMBL REM465:X-ray 缺失残基"),
    ("predictor_espritz_d", "ESpritz-DisProt:序列驱动,DisProt 训练集"),
    ("predictor_espritz_n", "ESpritz-NMR:序列驱动,NMR 训练集"),
    ("predictor_espritz_x", "ESpritz-X-ray:序列驱动,X-ray 训练集"),
    ("predictor_globplot", "GlobPlot:球状域倾向"),
    ("predictor_iupred_long", "IUPred long:长无序(能量估计)"),
    ("predictor_iupred_short", "IUPred short:短无序/MoRF 倾向"),
    ("low_complexity_seg", "SEG 低复杂度区(附属,非共识成员)"),
    ("curated_disorder_disprot", "DisProt 实验注释(含 source_id;仅 API)"),
    ("curated_disorder_ideal", "IDEAL 实验注释(仅 API)"),
    ("curated_disorder_merge", "curated 无序合并集(仅 API)"),
    ("curated_disorder_priority", "curated 无序优先集(仅 API)"),
    ("curated_lip", "无序结合肽/线性相互作用区域:merge+priority(仅 API)"),
    ("curated_phase_separation", "PhasePDB 相分离注释(仅 API;相分离方向重点)"),
    ("plddt_scores", "逐残基 pLDDT(统一 0-1 标度;MobiDB 内嵌或 AFDB confidence)"),
    ("plddt_disorder", "AlphaFold 平滑无序倾向(0-1;仅 MobiDB 内嵌)"),
    ("plddt_regions", "pLDDT 二值化无序区(--plddt-cutoff 默认 50,--min-region-len 默认 1)"),
    ("subregion_features", "共识子区组成特征(聚两性离子/聚电解质/富脯氨酸等)"),
    ("afdb_meta", "AlphaFoldDB 模型元数据(canonical 条目;仅 afdb_metadata 输入)"),
]

_SCALAR_KEYS = {
    "meta_acc": "acc",
    "meta_gene": "gene",
    "meta_name": "name",
    "meta_organism": "organism",
    "meta_length": "length",
    "meta_reviewed": "reviewed",
    "sequence": "sequence",
}

_REGION_KEYS = {
    "consensus_mobidb_lite": "prediction-disorder-mobidb_lite",
    "consensus_majority": "prediction-disorder-th_50",
    "predictor_disembl_hl": "prediction-disorder-disHL",
    "predictor_disembl_rem465": "prediction-disorder-dis465",
    "predictor_espritz_d": "prediction-disorder-espD",
    "predictor_espritz_n": "prediction-disorder-espN",
    "predictor_espritz_x": "prediction-disorder-espX",
    "predictor_globplot": "prediction-disorder-glo",
    "predictor_iupred_long": "prediction-disorder-iupl",
    "predictor_iupred_short": "prediction-disorder-iups",
    "low_complexity_seg": "prediction-low_complexity-seg",
    "curated_disorder_disprot": "curated-disorder-disprot",
    "curated_disorder_ideal": "curated-disorder-ideal",
    "curated_disorder_merge": "curated-disorder-merge",
    "curated_disorder_priority": "curated-disorder-priority",
    "curated_phase_separation": "curated-phase_separation-phasepdb",
}

_SUBREGION_RE = re.compile(r"^prediction-(.+)-mobidb_lite_sub$")


# ---------------- 抽取 ----------------

def _norm_region(src, name, key, warnings):
    if src is None or not isinstance(src, dict):
        warnings.append(f"字段 {name}: 来源键 {key} 在输入中缺失")
        return {"regions": [], "content_count": 0, "content_fraction": None}
    out = {"regions": src.get("regions", []),
           "content_count": src.get("content_count"),
           "content_fraction": src.get("content_fraction")}
    for extra in ("scores", "source_id", "regions_params"):
        if extra in src:
            out[extra] = src[extra]
    return out


def _binarize(scores, cutoff, min_len):
    regions = []
    start = None
    n = len(scores)
    for i, s in enumerate(scores, 1):
        disordered = s * 100 < cutoff
        if disordered and start is None:
            start = i
        elif not disordered and start is not None:
            if (i - start) >= min_len:
                regions.append([start, i - 1])
            start = None
    if start is not None and (n - start + 1) >= min_len:
        regions.append([start, n])
    return regions


def _plddt_scores_raw(data, kind):
    if kind == "mobidb_api" and isinstance(data, dict):
        src = data.get("prediction-plddt-alphafold")
        if isinstance(src, dict) and "scores" in src:
            return src["scores"], "mobidb"
        return None, None
    if kind == "afdb_confidence" and isinstance(data, dict):
        return [round(s / 100, 4) for s in data.get("confidenceScore", [])], "afdb"
    return None, None


def _plddt_scores(data, kind, warnings):
    scores, source = _plddt_scores_raw(data, kind)
    if scores:
        out = {"scores": scores, "scale": "0-1", "source": source}
        if kind == "afdb_confidence":
            out["residue_numbers"] = data.get("residueNumber", [])
            out["confidence_category"] = data.get("confidenceCategory", [])
        return out
    warnings.append("字段 plddt_scores: 该输入无 pLDDT 数据(仅 MobiDB API 或 AFDB confidence 可用)")
    return {"scores": [], "source": None}


def _plddt_disorder(data, kind, warnings):
    src = data.get("prediction-disorder-alphafold") if kind == "mobidb_api" and isinstance(data, dict) else None
    if isinstance(src, dict) and "scores" in src:
        return {"scores": src["scores"], "source": "mobidb"}
    warnings.append("字段 plddt_disorder: 来源键 prediction-disorder-alphafold 在输入中缺失(本地输入/AFDB 直连无此字段)")
    return {"scores": [], "source": None}


def _plddt_regions(data, kind, warnings, cutoff, min_len):
    scores, source = _plddt_scores_raw(data, kind)
    if not scores:
        warnings.append("字段 plddt_regions: 无可用 pLDDT 数据(未知序列/本地输入无 pLDDT)")
        return {"regions": [], "cutoff": cutoff, "min_region_len": min_len, "source": None}
    regions = _binarize(scores, cutoff, min_len)
    count = sum(e - s + 1 for s, e in regions)
    return {"regions": regions, "cutoff": cutoff, "min_region_len": min_len,
            "count": count, "fraction": round(count / len(scores), 3), "source": source}


def _subregion_features(data, warnings):
    feats = {}
    if isinstance(data, dict):
        for k, v in data.items():
            m = _SUBREGION_RE.match(k)
            if m and isinstance(v, dict):
                feats[m.group(1)] = _norm_region(v, "subregion_features", k, warnings)
    if not feats:
        warnings.append("字段 subregion_features: 无 *-mobidb_lite_sub 子区特征键")
        return {"features": {}}
    return {"features": feats}


def _afdb_meta(data, kind, warnings, acc):
    if kind != "afdb_metadata":
        warnings.append("字段 afdb_meta: 仅 AlphaFoldDB 元数据输入可用")
        return {}
    entry = None
    if acc:
        for e in data:
            if e.get("uniprotAccession") == acc:
                entry = e
                break
        if entry is None:
            warnings.append(f"字段 afdb_meta: 未找到 accession {acc} 的条目")
            return {}
    else:
        entry = data[0] if data else None
        if entry is None:
            warnings.append("字段 afdb_meta: 元数据列表为空")
            return {}
    return {
        "uniprot_accession": entry.get("uniprotAccession"),
        "entry_id": entry.get("entryId"),
        "model_entity_id": entry.get("modelEntityId"),
        "latest_version": entry.get("latestVersion"),
        "model_created_date": entry.get("modelCreatedDate"),
        "global_plddt": entry.get("globalMetricValue"),
        "fraction_plddt": {
            "very_low": entry.get("fractionPlddtVeryLow"),
            "low": entry.get("fractionPlddtLow"),
            "confident": entry.get("fractionPlddtConfident"),
            "very_high": entry.get("fractionPlddtVeryHigh"),
        },
        "gene": entry.get("gene"),
        "organism": entry.get("organismScientificName"),
        "plddt_doc_url": entry.get("plddtDocUrl"),
        "pdb_url": entry.get("pdbUrl"),
        "sequence_length": len(entry.get("sequence", "")),
    }


def extract_fields(data, kind, names, plddt_cutoff=50, min_region_len=1, acc=None):
    fields = {}
    warnings = []
    for name in names:
        if name in _SCALAR_KEYS:
            key = _SCALAR_KEYS[name]
            if isinstance(data, dict) and key in data:
                fields[name] = data[key]
            else:
                fields[name] = None
                if name not in ("meta_acc", "meta_length"):
                    warnings.append(f"字段 {name}: 来源键 {key} 在输入中缺失(本地输入无 gene/name/organism/reviewed/sequence)")
        elif name in _REGION_KEYS:
            src = data.get(_REGION_KEYS[name]) if isinstance(data, dict) else None
            fields[name] = _norm_region(src, name, _REGION_KEYS[name], warnings)
        elif name == "curated_lip":
            merge = _norm_region(data.get("curated-lip-merge") if isinstance(data, dict) else None,
                                 name, "curated-lip-merge", warnings)
            prio = _norm_region(data.get("curated-lip-priority") if isinstance(data, dict) else None,
                                name, "curated-lip-priority", warnings)
            fields[name] = {"merge": merge, "priority": prio}
        elif name == "plddt_scores":
            fields[name] = _plddt_scores(data, kind, warnings)
        elif name == "plddt_disorder":
            fields[name] = _plddt_disorder(data, kind, warnings)
        elif name == "plddt_regions":
            fields[name] = _plddt_regions(data, kind, warnings, plddt_cutoff, min_region_len)
        elif name == "subregion_features":
            fields[name] = _subregion_features(data, warnings)
        elif name == "afdb_meta":
            fields[name] = _afdb_meta(data, kind, warnings, acc)
        else:
            warnings.append(f"未知字段: {name}")
            fields[name] = None
    return {"fields": fields, "warnings": warnings}


# ---------------- markdown 渲染 ----------------

def _region_table(title, val):
    lines = [f"## {title}"]
    regions = val.get("regions", [])
    if not regions:
        lines.append("(无数据)")
        if val.get("source_id"):
            lines.append(f"source_id: {val['source_id']}")
        return "\n".join(lines)
    lines.append("| # | start | end | length |")
    lines.append("|---|-------|-----|--------|")
    for i, (s, e) in enumerate(regions, 1):
        lines.append(f"| {i} | {s} | {e} | {e - s + 1} |")
    if val.get("source_id"):
        lines.append(f"source_id: {val['source_id']}")
    total = val.get("content_count")
    frac = val.get("content_fraction")
    if total is not None:
        extra = f"合计 {total} 残基"
        if frac is not None:
            extra += f",占比 {frac}"
        lines.append("")
        lines.append(extra)
    return "\n".join(lines)


def _summary_line(scores_val):
    scores = scores_val.get("scores") or []
    if not scores:
        return "(无数据)"
    mn, mx = min(scores), max(scores)
    mean = round(sum(scores) / len(scores), 4)
    return f"min {mn} / max {mx} / mean {mean}(共 {len(scores)} 残基)"


_PREDICTOR_LABELS = [
    ("predictor_espritz_d", "ESpritz-DisProt"),
    ("predictor_espritz_n", "ESpritz-NMR"),
    ("predictor_espritz_x", "ESpritz-X-ray"),
    ("predictor_iupred_long", "IUPred long"),
    ("predictor_iupred_short", "IUPred short"),
    ("predictor_disembl_hl", "DisEMBL Hot Loop"),
    ("predictor_disembl_rem465", "DisEMBL REM465"),
    ("predictor_globplot", "GlobPlot"),
]


def render_markdown(data, kind, acc=None, plddt_cutoff=50, min_region_len=1):
    acc = acc or (data.get("acc") if isinstance(data, dict) else None) or "unknown"
    all_names = (["meta_gene", "meta_name", "meta_organism", "meta_length", "meta_reviewed",
                  "consensus_mobidb_lite"]
                 + [n for n, _ in _PREDICTOR_LABELS]
                 + ["curated_disorder_disprot", "curated_disorder_ideal", "curated_disorder_merge",
                    "curated_lip", "curated_phase_separation",
                    "plddt_scores", "plddt_disorder", "plddt_regions", "subregion_features"])
    f = extract_fields(data, kind, all_names, plddt_cutoff, min_region_len, acc=acc)["fields"]
    L = [f"# IDR 预测:{acc}"]
    meta_lines = []
    for key, label in [("meta_gene", "基因"), ("meta_name", "蛋白名"), ("meta_organism", "物种"),
                       ("meta_length", "长度"), ("meta_reviewed", "reviewed")]:
        v = f[key]
        if v is not None:
            meta_lines.append(f"- {label}: {v}")
    L.append("## 元数据")
    L.append("\n".join(meta_lines) if meta_lines else "(无数据)")
    L.append(_region_table("共识预测(MobiDB-lite)", f["consensus_mobidb_lite"]))
    L.append("## 单预测器")
    for key, label in _PREDICTOR_LABELS:
        L.append(_region_table(label, f[key]))
    L.append("## curated 实验注释")
    L.append(_region_table("DisProt", f["curated_disorder_disprot"]))
    L.append(_region_table("IDEAL", f["curated_disorder_ideal"]))
    L.append(_region_table("合并集", f["curated_disorder_merge"]))
    L.append(_region_table("无序结合肽/线性相互作用(merge)", f["curated_lip"]["merge"]))
    L.append(_region_table("无序结合肽/线性相互作用(priority)", f["curated_lip"]["priority"]))
    L.append(_region_table("相分离(PhasePDB)", f["curated_phase_separation"]))
    L.append("## AlphaFold pLDDT")
    L.append(_summary_line(f["plddt_scores"]))
    L.append(_region_table(f"pLDDT 二值化无序区(cutoff {plddt_cutoff})", f["plddt_regions"]))
    L.append("## 子区组成特征")
    sub = f["subregion_features"]["features"]
    if not sub:
        L.append("(无数据)")
    else:
        for gname, gval in sub.items():
            L.append(_region_table(gname, gval))
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    L.append(f"数据来源:{kind}|生成时间:{ts}|许可:MobiDB/AlphaFoldDB 数据 CC BY 4.0;mobidb-lite 工具 GPLv3")
    return "\n\n".join(L)


def render_field_markdown(data, kind, name, plddt_cutoff=50, min_region_len=1, acc=None):
    desc = dict(_FIELD_SPECS).get(name, name)
    val = extract_fields(data, kind, [name], plddt_cutoff, min_region_len, acc)["fields"][name]
    if name in _REGION_KEYS:
        return _region_table(desc, val)
    if name == "curated_lip":
        return (_region_table(desc + "(merge)", val["merge"])
                + "\n\n" + _region_table(desc + "(priority)", val["priority"]))
    if name in ("plddt_scores", "plddt_disorder"):
        return f"## {desc}\n\n" + _summary_line(val)
    if name == "plddt_regions":
        return _region_table(desc, val)
    if name == "subregion_features":
        parts = [f"## {desc}"]
        feats = val["features"]
        if not feats:
            parts.append("(无数据)")
        else:
            for gname, gval in feats.items():
                parts.append(_region_table(gname, gval))
        return "\n\n".join(parts)
    if name == "afdb_meta":
        if not val:
            return f"## {desc}\n\n(无数据)"
        lines = [f"## {desc}"]
        for k, v in val.items():
            if isinstance(v, dict):
                continue
            lines.append(f"- {k}: {v}")
        lines.append(f"- fraction_plddt: {json.dumps(val['fraction_plddt'], ensure_ascii=False)}")
        return "\n".join(lines)
    return f"## {desc}\n\n- {name}: {val}"


# ---------------- CLI ----------------

def build_summary(data, kind):
    f = extract_fields(data, kind, ["meta_gene", "meta_name", "meta_length",
                                    "consensus_mobidb_lite", "curated_disorder_merge", "plddt_scores"], 50, 1)["fields"]
    cons = f["consensus_mobidb_lite"]
    acc = data.get("acc") if isinstance(data, dict) else None
    if acc is None and kind == "afdb_metadata" and data:
        acc = data[0].get("uniprotAccession")
    return {
        "acc": acc,
        "gene": f["meta_gene"],
        "name": f["meta_name"],
        "length": f["meta_length"],
        "source_kind": kind,
        "consensus": {"fraction": cons.get("content_fraction"),
                      "count": cons.get("content_count"),
                      "regions_count": len(cons.get("regions", []))},
        "curated_available": bool(f["curated_disorder_merge"].get("regions")),
        "plddt_available": bool(f["plddt_scores"].get("scores")),
    }


def _emit_error(code, message):
    print(json.dumps({"ok": False, "error": {"code": code, "message": message}}, ensure_ascii=False))


def _read_input(raw_json):
    raw = Path(raw_json)
    try:
        return raw.read_text(encoding="utf-8")
    except FileNotFoundError:
        _emit_error("file_not_found", f"File not found: {raw}")
        return None
    except (UnicodeDecodeError, OSError) as exc:
        _emit_error("invalid_json", str(exc))
        return None


def main(argv=None):
    parser = argparse.ArgumentParser(prog="idr_parse")
    parser.add_argument("raw_json", nargs="?")
    parser.add_argument("--out", default="./idr-prediction")
    parser.add_argument("--fields")
    parser.add_argument("--list-fields", action="store_true")
    parser.add_argument("--format", default="json")
    parser.add_argument("--acc")
    parser.add_argument("--plddt-cutoff", type=float, default=50)
    parser.add_argument("--min-region-len", type=int, default=1)
    args = parser.parse_args(argv)

    if args.list_fields and args.fields:
        _emit_error("conflicting_args", "--list-fields 与 --fields 不能同时使用")
        return 2
    if args.list_fields:
        print(json.dumps({"ok": True, "fields": [{"name": n, "description": d} for n, d in _FIELD_SPECS]},
                         ensure_ascii=False))
        return 0

    if args.fields:
        if args.format not in ("json", "md"):
            _emit_error("unsupported_format", f"暂不支持输出格式: {args.format}")
            return 2
        names = [x.strip() for x in args.fields.split(",") if x.strip()]
        available = [n for n, _ in _FIELD_SPECS]
        unknown = [n for n in names if n not in available]
        if unknown:
            _emit_error("unknown_field", "未知字段: " + ", ".join(unknown) + "。可用字段: " + ", ".join(available))
            return 2
        if not args.raw_json:
            _emit_error("file_not_found", "未指定输入文件")
            return 2
        text = _read_input(args.raw_json)
        if text is None:
            return 2
        try:
            kind, data = classify_input(text)
        except ParseError as exc:
            _emit_error(exc.code, exc.message)
            return 2
        if kind == "mobidb_local_ndjson":
            if args.acc:
                rec = None
                for r in data:
                    if r.get("acc") == args.acc:
                        rec = r
                        break
                if rec is None:
                    _emit_error("acc_not_found", f"NDJSON 中未找到 accession {args.acc}")
                    return 2
                rkind = _classify_dict(rec)
                if args.format == "md":
                    frags = [render_field_markdown(rec, rkind, n, args.plddt_cutoff, args.min_region_len, args.acc)
                             for n in names]
                    sys.stdout.write("\n\n".join(f for f in frags if f))
                    return 0
                ef = extract_fields(rec, rkind, names, args.plddt_cutoff, args.min_region_len, args.acc)
                print(json.dumps({"ok": True, "input_kind": rkind, "acc": rec["acc"], "mode": "fields",
                                  "fields": ef["fields"], "warnings": ef["warnings"]}, ensure_ascii=False))
                return 0
            if args.format == "md":
                _emit_error("file_not_supported", "md 输出需指定 --acc(NDJSON 多记录)")
                return 2
            records = []
            for r in data:
                rkind = _classify_dict(r)
                ef = extract_fields(r, rkind, names, args.plddt_cutoff, args.min_region_len)
                records.append({"acc": r.get("acc"), "input_kind": rkind,
                                "fields": ef["fields"], "warnings": ef["warnings"]})
            print(json.dumps({"ok": True, "input_kind": "mobidb_local_ndjson", "record_count": len(records),
                              "records": records}, ensure_ascii=False))
            return 0
        if args.format == "md":
            frags = [render_field_markdown(data, kind, n, args.plddt_cutoff, args.min_region_len, args.acc)
                     for n in names]
            sys.stdout.write("\n\n".join(f for f in frags if f))
            return 0
        ef = extract_fields(data, kind, names, args.plddt_cutoff, args.min_region_len, args.acc)
        acc_out = data.get("acc") if isinstance(data, dict) else None
        print(json.dumps({"ok": True, "input_kind": kind, "acc": acc_out, "mode": "fields",
                          "fields": ef["fields"], "warnings": ef["warnings"]}, ensure_ascii=False))
        return 0

    # 整文件模式
    if not args.raw_json:
        _emit_error("file_not_found", "未指定输入文件")
        return 2
    text = _read_input(args.raw_json)
    if text is None:
        return 2
    try:
        kind, data = classify_input(text)
    except ParseError as exc:
        _emit_error(exc.code, exc.message)
        return 2
    if kind == "mobidb_local_ndjson":
        _emit_error("file_not_supported", "整文件 md 输出不支持多记录 NDJSON,请加 --acc")
        return 2
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    acc = (data.get("acc") if isinstance(data, dict) else None) or Path(args.raw_json).stem
    md_path = out_dir / f"{acc}.md"
    md_path.write_text(render_markdown(data, kind, acc=acc, plddt_cutoff=args.plddt_cutoff,
                                       min_region_len=args.min_region_len), encoding="utf-8")
    summary = build_summary(data, kind)
    print(json.dumps({"ok": True, "acc": acc, "input_kind": kind,
                      "md_path": str(md_path.resolve()), "summary": summary}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
