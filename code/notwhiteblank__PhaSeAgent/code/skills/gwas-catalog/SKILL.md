---
name: gwas-catalog
description: 查询 GWAS Catalog 文献 curated 的 SNP-性状关联：按 rsID/基因/EFO 性状/研究检索关联及 p 值、效应等位、研究元数据；直接调用 scripts/gwas_query.py 经 EBI REST API v2 查询，无需预先下载数据。
metadata:
  skill_level: operation
---

# GWAS Catalog 查询能力

数据源是 EBI GWAS Catalog REST API **v2**（https://www.ebi.ac.uk/gwas/rest/api/v2，
v1 已于 2026-08 下线）。本 Skill 只有一个脚本 `scripts/gwas_query.py`
（依赖 python3 + requests），输出单行 JSON（`ok` 为 false 时读 `error`），
退出码 0 成功、1 来源失败、2 输入错误。限速 15 req/s、100 req/min。

```bash
"$PYTHON" "$SKILL_DIR/scripts/gwas_query.py" snp --rs-id rs7903146 --limit 20
"$PYTHON" "$SKILL_DIR/scripts/gwas_query.py" gene --symbol TCF7L2 [--extended] --limit 20
"$PYTHON" "$SKILL_DIR/scripts/gwas_query.py" traits --search asthma        # 找 efo_id 消歧
"$PYTHON" "$SKILL_DIR/scripts/gwas_query.py" trait --efo-id MONDO_0004979 [--child-traits] --limit 20
"$PYTHON" "$SKILL_DIR/scripts/gwas_query.py" study --accession GCST006413
"$PYTHON" "$SKILL_DIR/scripts/gwas_query.py" study --pubmed 29971594
```

使用规则：

- 覆盖范围是**文献 curated 的 top associations**（p≤5e-8 级别），不是全量
  summary statistics；"该变异无关联"只说明 Catalog 未收录，不等于阴性结论。
- 性状查询先用 `traits` 搜出候选 efo_id，多个候选呈现给用户确认后再用
  `trait --efo-id` 精确查询；`--child-traits` 会纳入子性状，报告中说明。
- `gene` 默认 `extended_geneset=false`（与网站注释一致：映射基因+最近上下游）；
  需要 v1 式扩展基因集时加 `--extended`，两种口径结果不能混用。
- 关联记录含 rs_id、effect_allele、p_value、beta/risk_frequency、
  reported_trait 与 efo_traits、研究 accession、pubmed_id；转述效应时带上
  effect allele 与方向。旧 rs 号可能已被 dbSNP 合并（snp 子命令会报
  not_found 并提示），查当前号后重试，不要当作无关联。
- `association_total`/`study_total` 是全量计数，`--limit` 截断时如实说明
  还有更多结果。HTTP 错误是来源失败，不是无关联。引用注明 GWAS Catalog、
  GCST accession/PubMed 与查询日期，数据许可 CC BY 4.0。

## 展示关联结果

- 核查单个变异、基因或研究时，用短表呈现关键关联、效应等位基因、效应及来源。仅返回性状检索结果时，用表帮助消歧。
- 需要比较多个已收录位点的统计支持时，可按研究或性状分组画点图，以 `−log10(p_value)` 表示检验支持，标明关联记录数、计数单位和截断范围。关联显著性与效应大小分别展示。同位点多条记录须有去重或分组规则。
- 需要看同一关联在多研究中的效应时，先确认性状、效应等位基因和尺度相容。取得效应及适用的置信区间或标准误后，用森林图展示；只有 p 值或缺少区间时用现有字段的表或点图。全基因组 Manhattan 和 QQ 图需要完整且适用的汇总统计，Catalog 命中列表只能展示其收录范围内的关联。
