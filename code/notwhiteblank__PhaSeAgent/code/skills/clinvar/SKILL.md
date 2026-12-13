---
name: clinvar
description: 查询 ClinVar 人类变异分类、评审状态和疾病关联，支持给定基因核查及按疾病提名候选。小规模查询使用 E-utilities；病种特异分类或批量覆盖按需读取 RCV/SCV 原始记录。
metadata:
  skill_level: operation
---

# ClinVar 查询能力

数据源是 NCBI ClinVar（经 E-utilities，db=clinvar）。本 Skill 只有一个脚本
`scripts/clinvar_query.py`（依赖 python3 + requests；设置 `NCBI_API_KEY`
环境变量可提高限速），输出单行 JSON（`ok` 为 false 时读 `error`），
退出码 0 成功、1 来源失败、2 输入错误。

先区分给定基因/变异核查与从疾病独立发现。当前脚本提供 search、summary、
query；需要疾病特异的分类、完整覆盖或 RCV/SCV 证据时，读取
[按疾病提名与记录选择](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/clinvar/references/disease-first-discovery.md)。脚本的 summary
不能代替 RCV 解析；不要虚构它具有批量 XML、分页或疾病评分子命令。

```bash
# 一步查询：基因 → 分类过滤 → 解析记录
"$PYTHON" "$SKILL_DIR/scripts/clinvar_query.py" query --gene TP53 --significance pathogenic --limit 20
# 已知 uid（VCV 号去掉 VCV 前缀）直接取记录
"$PYTHON" "$SKILL_DIR/scripts/clinvar_query.py" summary --ids 12374,4898208
# 自由 Entrez 检索，只回 uid 列表
"$PYTHON" "$SKILL_DIR/scripts/clinvar_query.py" search --term "BRAF[gene] AND V600E" --max-fetch 50
```

使用规则：

- 记录含三类分类：`germline_classification`（胚系）、
  `clinical_impact_classification` 与 `oncogenicity_classification`（体细胞/肿瘤）。
  报告时写明用的是哪一类，不要把胚系致病性当作肿瘤驱动证据。
- `--significance` 是对分类描述的子串过滤（pathogenic 会同时命中
  Likely pathogenic），在脚本端取回后过滤；`total_matches_for_gene` 是
  esearch 全量计数，`truncated=true` 表示还有未取回记录，必要时加大
  `--max-fetch`，不能把截断当作无更多结果。
- 每条记录保留 review_status（评审等级）与 last_evaluated（评估日期），
  单提交者的分类与专家组评审的分量不同，转述时带上评审状态。
- `protein_change` 可能含多个转录本产物，逗号分隔；引用蛋白变异时说明
  所用转录本（title 中 NM_ 号）。locations 提供 GRCh38/GRCh37 坐标，
  可能缺 ref/alt。
- HTTP 错误或 esummary error 是来源失败，不是"无临床意义记录"。
  引用注明 ClinVar 来源、VCV accession 与查询日期。

疾病发现以疾病/表型检索或适用的公开发布数据为入口，基因查询用于随后核查。
取回数量上限是一次调用的范围，不能作为发现池的科学名额。按疾病核对分类，
同一变异的其他疾病分类、普通致病性字符串命中和多库转载不作为新增独立支持。

## 展示变异结果

- 核查单条变异或少数冲突记录时，用表展示变异、疾病、分类类别、评审状态和证据链接。Entrez 只返回 UID 时直接给检索范围和记录数。
- 需要比较一批记录的分类或评审状态时，用计数条形图，按分类类别分别绘制。按变异 accession 去重，注明计数范围、检索条件及缺失。核对 `total_matches_for_gene`、`fetched`、`matched` 与实际 `records` 长度，区分抓取上限和输出上限。比例只对应明确且已覆盖的分母。记录条数与人群频率属于不同量。
- 问题涉及变异在蛋白上的聚集或与结构域的关系时，先核对转录本、序列和残基映射，再在对应蛋白坐标上画点或棒棒糖图。多个变体落在同一残基时，图例明确点代表变体还是残基。映射未决、非编码和不适用的记录留在表中；分类颜色沿用相应疾病和评审条件。
