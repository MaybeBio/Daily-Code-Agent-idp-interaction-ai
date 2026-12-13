---
name: citation-verification
description: 对学术论文草稿、参考文献清单或研究报告（如 report.md 与 literature_evidence.tsv）执行两步式引文与论断审计：先用脚本批量通过 CrossRef、OpenAlex 与 PubMed 核验引文存在性与元数据一致性（识别编造文献与张冠李戴），再仅对带可验证科学论断的引文读取全文核实原文是否支持该论断，输出标准审计表格。不用于开放文献检索（请用 deep-research）或跨论文定量数据集提取（请用 literature-data-curation）。
metadata:
  skill_level: workflow
---

# 参考文献存在性核查与论断审计

将“参考文献真伪/元数据核验”与“正文论断支持度核验”拆为两个解耦阶段，输出可直接审校的 `citation_metadata_audit.tsv` 与 `citation_claim_audit.tsv`，避免靠模型记忆凭印象批改引文。

## 核心规则

1. **禁止凭记忆判真伪**：参考文献是否存在、DOI/PMID 是否指向同一篇文章、作者与年份是否匹配，一律由 `verify_citations.py` 走 CrossRef / OpenAlex / PubMed 实际查证，绝不凭印象宣称“存在”或“伪造”。
2. **如实区分“未找到”与“接口不可达”**：远端 API 超时、限流或断网时记录为 `API_UNAVAILABLE` 并触发单源熔断（连续 3 次网络/5xx/429 错误即切换备用源），严禁把接口故障伪装成 `NOT_FOUND` 或编造文献。
3. **论断核验门禁（Claim-Grounding Gate）**：纯参考文献清单或未归因到具体可验证科学论断的条目，**只跑第一步元数据核验，跳过全文下载与第二步论断审计**（记为 `SKIPPED_NO_CLAIM`），节省大量无效全文抓取耗时。
4. **任何事实判定必附原文摘录**：第二步判定为 `SUPPORTED`、`PARTIALLY_SUPPORTED` 或 `CONTRADICTED` 的条目，必须填写原文逐字摘录 `source_quote` 与定位 `source_locator`（页码/章节/图注），由 `build_claim_audit_table.py` 强制校验通过后交付。

## 标准两步工作流

### 第一步：参考文献存在性与元数据批量核验（`verify_citations.py`）

支持直接输入 Markdown 报告（如 `deliverables/report.md`）、PDF 文稿、纯文本引文列表、JSON/JSONL 或表格（如 `literature_evidence.tsv`）：

```bash
python3 <skill>/scripts/verify_citations.py \
  --input <manuscript_or_refs.md|pdf|tsv|jsonl> \
  --out-dir deliverables/citation_audit
```

脚本行为：
- 自动解析 PMID、DOI、PMCID 与参考文献文本行（也可通过 `--refs-jsonl` 直接传入结构化引文与归因论断）；
- 依次核验 **PubMed E-utilities**（对含 PMID 条目优先）、**CrossRef REST API**（对含 DOI 或题录字符串）与 **OpenAlex Works API**（补充检索与开放获取全文链接），若环境变量存在 `NCBI_API_KEY` 或 `OPENALEX_API_KEY` 自动读取（不通过命令行传递密钥）；
- 产出 `deliverables/citation_audit/citation_metadata_audit.tsv` 与 `citation_audit_summary.json`，每条状态归类如下：
  - `VERIFIED`：ID 或标题+第一作者+年份强一致；
  - `MINOR_DISCREPANCY`：文献真实存在，但存在年份差 ±1（如预印本转正式发表）或期刊缩写等轻微差异；
  - `MAJOR_INCONSISTENCY`：DOI/PMID 实际指向另一篇无关论文，或作者/标题严重错配（高风险张冠李戴）；
  - `NOT_FOUND`：三源均未检出（对少量此类条目再补一次网页检索复核，仍无结果则标记疑似编造/非学术来源）；
  - `API_UNAVAILABLE`：当前网络或接口受限，无法定性。

### 第二步：带论断引文的全文支持度审计（按门禁按需执行）

仅针对存在明确归因科学论断（`claim_text` 非空）且元数据真实存在的引文：
1. **全文获取优先级**：先查本地 `scholar-rag`（`PhaSeArticle` 全文段落库）→ 再用 `citation_metadata_audit.tsv` 给出的 PMCID / 开放获取 URL 通过 NCBI PMC 或 Europe PMC 读取正文（遵循短超时与单源熔断原则；付费墙无法获取全文的诚实记 `FULLTEXT_UNAVAILABLE`，不拿摘要冒充全文已证伪）。
2. **逐条写出判断记录**（`work/claim_verdicts.jsonl`），每条包含 `ref_id`、`claim_id`、`claim_text`、`verdict`、`source_locator`、`source_quote`、`rationale`：
   - `SUPPORTED`：原文实测数据/结果明确支持文稿归因的论断；
   - `PARTIALLY_SUPPORTED`：方向部分一致，但存在物种/体系/统计口径夸大或遗漏前提条件；
   - `CONTRADICTED`：原文结论或数值与文稿表述直接相反；
   - `NOT_IN_SOURCE`：已读完整正文，原文并未讨论或给出该论断；
   - `FULLTEXT_UNAVAILABLE`：受付费墙或接口限制无法核验正文；
   - `SKIPPED_NO_CLAIM`：纯引文条目，无归因论断。
3. **合并校验并导出最终审计表（`build_claim_audit_table.py`）**：

```bash
python3 <skill>/scripts/build_claim_audit_table.py \
  --metadata-audit deliverables/citation_audit/citation_metadata_audit.tsv \
  --verdicts work/claim_verdicts.jsonl \
  --out-dir deliverables/citation_audit
```

产出：
- `deliverables/citation_audit/citation_claim_audit.tsv`：合并元数据真伪状态与论断支持度判定、原文逐字证据及修订建议的完整审校表；
- `deliverables/citation_audit/claim_audit_summary.json`：各状态计数及需优先修订的高风险条目列表（`MAJOR_INCONSISTENCY`、`NOT_FOUND`、`CONTRADICTED`）。

## 典型触发场景

- 用户提交自己的论文草稿或参考文献列表，要求查“有没有编造/写错的文献，正文引用是否准确”；
- PhaSeAgent 交付 `report.md` 与 `literature_evidence.tsv` 前的**红队引文自检**，提前拦截 PMID/DOI 错配与过度外推表述。
