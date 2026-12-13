---
name: literature-data-curation
description: 从已下载的学术论文（PDF、XML、TXT/MD）及补充材料（Excel 多表、CSV/TSV、Word、ZIP）中按自定义字段 Schema 批量策展结构化数据集与湿实验条件表，并对每条提取结果执行原文逐字回验，输出可直接统计作图的标准表格与逐格溯源审计表。适用于整理相分离实验条件（浓度、盐度、pH、拥挤剂、FRAP、突变体表型）或跨文献汇总定量/定性干实验数据集。不用于开放文献检索（请用 deep-research）、单篇泛读或纯参考文献真伪审计（请用 citation-verification）。
metadata:
  skill_level: workflow
---

# 科学文献结构化数据策展（带原文回验）

将多篇论文正文及补充材料整理为**零幻觉、可复算、每格可回溯至原文页码/表号**的标准结构化数据表（`TSV`/`XLSX`）。核心原则是把“模型提取”与“脚本确定性回验”解耦，先拆包建立全覆盖文件索引，再按双轨字段提取，最后用脚本逐条回查原文。

## 核心铁律

1. **禁止无文件提取（No Extraction Without Local Files）**：每一条输出记录都必须锚定到磁盘上的真实本地文件（PDF、XML、Excel/CSV/DOCX 补充材料）；严禁凭模型记忆补写实验条件、临界浓度、突变表型或统计数字。原始资料中确实缺失的字段填 `NA` 或留空，不得猜测补零。
2. **全量覆盖，禁止只扫首页或首表**：补充 Excel 的每一个 Sheet、PDF 里的所有附表与图注、ZIP 解压后的全部相关文件都必须先经 `unpack_paper_bundle.py` 建索引盘点，再逐一决定纳入或排除（排除须留理由），不静默丢行。
3. **双轨字段（归一化主值 + 原文逐字溯源）**：
   - **主表字段**：按目标 Schema 统一命名、标准单位（如 `uM`、`mM`、`C`）与规范受控词，便于直接导入 Python/R/Excel 统计作图；
   - **溯源字段**：保留 `source_file`、`locator`（PDF 页码 `p.7` 或表名 `Sheet2!row14`）、`row_anchor`（定位该行的蛋白名/构建体名/样本名）以及**原文逐字摘录 `verbatim_quote`**（保留原单位与原写法，不改写）。
4. **必须通过确定性回验门禁**：所有记录写成 JSONL/TSV 后，必须运行 `verify_provenance.py` 回原文件核验每条 `verbatim_quote` 是否真实存在；任何 `UNVERIFIED` 或 `SOURCE_MISSING` 项必须人工复核原文修正或降级标明，严禁跳过校验直接宣称核验通过。

## 标准执行流程

### 第一步：确定目标 Schema（先定表头再提取）

- 若用户已给出明确字段列表，严格沿用其字段名与单位约定，并固定追加溯源列（`source_file`, `locator`, `row_anchor`, `verbatim_quote`）。
- 若用户要做**相分离湿实验条件整理**（如体外液滴重构条件、临界浓度、盐度/pH/拥挤剂、FRAP 与突变对照），读取 [相分离实验条件标准模板](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/literature-data-curation/references/llps-condition-schema.md) 复用字段规范。
- 若用户未指定字段（如开放式干实验数据收集），先根据首批 1–2 篇样本文献拟出精炼字段表与单位约定，确认后再批量展开。

### 第二步：确定性拆包建索引（`unpack_paper_bundle.py`）

运行脚本把输入目录中的 PDF（按页保留排版）、多 Sheet Excel、CSV/TSV、Word（段落与表格）、XML 与 ZIP 全部拆成统一可检索的纯文本索引：

```bash
python3 <skill>/scripts/unpack_paper_bundle.py \
  --input <papers_or_supplements_dir> \
  --out-dir work/curation_bundle
```

产出：
- `work/curation_bundle/bundle_index.json`：全部源文件、SHA-256、PDF 页数、Excel 各 Sheet 名与行列数、DOCX 表格数；
- `work/curation_bundle/pages/<doc_id>/page_001.txt`：逐页文本（PDF 由 `pdftotext -layout` 提取，保留列对齐）；
- `work/curation_bundle/tables_manifest.tsv`：所有补充表格/Sheet 的列名与行数清单。

先检查 `tables_manifest.tsv` 确认哪些文件与 Sheet 包含目标数据，不遗漏隐藏附表。

### 第三步：逐文献提取与双轨记录（`curated_records.jsonl`）

逐篇阅读已拆出的相关页面与补充表格，将每条符合范围的记录追加写入 `work/curated_records.jsonl`（每行一条 JSON 对象）。记录格式示例：

```json
{
  "record_id": "rec_001",
  "protein": "FUS",
  "construct": "1-214 (LC domain)",
  "assay_type": "in_vitro_droplet",
  "salt_mM": 150,
  "pH": 7.4,
  "crowder": "none",
  "protein_conc_uM": 10.0,
  "readout": "spherical droplets; FRAP t1/2 = 12 s",
  "provenance": {
    "paper_id": "PMID:26406374",
    "source_file": "patel_2015.pdf",
    "locator": "p.5",
    "row_anchor": "FUS LC",
    "verbatim_quote": "10 uM FUS LC in 150 mM KCl, pH 7.4 formed spherical liquid droplets",
    "fields": {
      "salt_mM": {"verbatim_quote": "150 mM KCl", "normalized": 150},
      "protein_conc_uM": {"verbatim_quote": "10 uM FUS LC", "normalized": 10.0}
    }
  }
}
```

规模分层规则：
- **中小规模（≤ 15 篇或重点核心条件表）**：填写记录级 `verbatim_quote` 及关键定量字段的 `provenance.fields`；
- **大规模（> 15 篇）**：首轮保证每条记录具备 `paper_id`、`source_file`、`locator`、`row_anchor` 和记录级 `verbatim_quote`，先过全量回验再按需补逐格锚点。

### 第四步：确定性原文回验与交付导出（`verify_provenance.py`）

运行回验脚本，核对每条记录与字段的 `verbatim_quote` 是否真实落在声明的源文件与页码/Sheet 中，并导出最终表格：

```bash
python3 <skill>/scripts/verify_provenance.py \
  --records work/curated_records.jsonl \
  --bundle-dir work/curation_bundle \
  --out-dir deliverables/curation
```

产出（纯表格交付，可直接用 Excel / pandas / R 打开）：
- `deliverables/curation/curated_dataset.tsv`（加 `--xlsx` 可同步导出 `.xlsx`）：主数据表，含全部标准化 Schema 列 + `provenance_status` + `source_file` + `locator` + `verbatim_quote`；
- `deliverables/curation/provenance_audit.tsv`：逐记录/逐格核验明细（`EXACT_MATCH` / `NORMALIZED_MATCH` / `PAGE_MISMATCH_FOUND_ON_<loc>` / `UNVERIFIED` / `SOURCE_MISSING`）；
- `deliverables/curation/curation_summary.json`：总记录数、覆盖文献数、通过率与未验证列表。

### 第五步：未验证项闭环处理

查看 `curation_summary.json` 与 `provenance_audit.tsv`：
- 若出现 `PAGE_MISMATCH_FOUND_ON_<loc>`：核对页码（常见原因是论文印刷页码与 PDF 物理页码差 1），修正后重跑 `verify_provenance.py`；
- 若出现 `UNVERIFIED`：回到对应拆包文本核实是否 OCR 断词、单位改写进了 `verbatim_quote`，或是模型误读；仅当确认原文确实支撑时修正逐字引用，否则删除或标 `NA`；
- 若 PDF 为纯扫描图片导致 `pdftotext` 提取为空，明确标为 `SCANNED_PDF_TEXT_UNAVAILABLE` 并汇报，不编造文本。

## 环境与依赖

默认在 `bio-core` 环境运行（已含 `pandas`、`openpyxl`），配合系统 `pdftotext` 与 Python 标准库即可完整执行；无需安装额外依赖或外部私有服务。
