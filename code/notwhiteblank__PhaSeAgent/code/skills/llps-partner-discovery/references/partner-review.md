# 伙伴关系核查、研究进展与研究机会

## 逐对回答关系问题

分别调查 A–B 直接相互作用、B 与 A-containing 凝聚体的分配/共同凝聚，以及 B 对 A 的调控。它们可以在同一论文中共存，也可以只支持其中一项。

共同凝聚／partitioning 组进一步记录观察属于共定位、共同凝聚、参与形成还是 client 招募，保留作者原术语与证据。B 富集、A 驱动及招募依赖 A 分别判断；client 的 B→A 体系与 regulator 的 B→A 作用方向不能在排序时丢失。

1. 建立 A/B 的标准名、旧名、别名、accession、物种和重要构建体名称。区分家族与同源蛋白，保留身份歧义。
2. 检索 A 与 B 的组合及关系术语；按问题补充 interaction/binding、partition/recruitment、condensate/co-condensation、调控终点和研究条件。检索语法服从实际服务，不强制同一式子适用所有数据库。
3. 直接组合未命中时，补查 A 的凝聚体组成、B 的相关研究、原论文附件与引文链。蛋白组表中的候选可能不出现在标题或摘要；没有全文检索不能声称查过补充数据。
4. 由成员/PPI 条目追到原始实验，核对全长/片段、异构体、WT/Mut、体外/细胞体系、条件、观测量、对照、扰动/救援及功能后果。记录实际读到的章节、表图/数据行和覆盖限制。
5. 初步形成关系判断后补查相反结果、其他条件和后续研究。相反结果可能反映构建体、浓度、RNA 或测量差异，按条件解释，不按论文数量投票。

文献能力可复用 `deep-research` 与 `llps-literature`；未安装时仍按上述问题保存来源与证据。使用现有研究记录时保留其引用机制和研究目录，不为新表丢弃原来源编号。

方法和数据库的训练/收录来源也需记录。CoDropleT 与候选成员证据可能共享 CD-CODE 等来源；这类模型支持与已知成员记录不能作为两次独立实验验证。评价新候选发现能力时检查其是否已进入模型训练或标签来源，无法核对时保留未知。

## 逐候选保存什么

`literature_evidence.tsv` 每条证据至少含 pair_id、candidate_id、relation、question_scope、source_id、study_id/experiment_id、PMID/DOI/数据库条目、URL、查询式/日期、物种/构建体/背景、observation、effect/measure、controls、evidence_locator、analysis_origin、coverage、limitations。

报道状态和证据强度分列：作者确有关系报道但对照不足时仍保留 reported，写清未解决环节；模型支持但未找到实验时仍为计算线索。只有摘要可读时保存明确报道及摘要范围，不推断构建体/终点细节，也不能改称未报道。

## 报道情况分类

以下状态按每个 pair/context/关系分别判断，不要求候选只有一个主类。

| 状态 | 条件 | 应交付的研究认识 |
| --- | --- | --- |
| relation_reported | 有原始研究报道该类 A–B 关系 | 研究进展、机制/条件、功能、证据质量及尚存问题 |
| known_relation_new_context_or_mechanism | 有一般关系依据，已覆盖检索未发现本背景或本机制研究 | 已有关系与当前假设的差异、外推依据和验证问题 |
| relation_report_not_found | 身份和约定查询已核对，所查范围未检出该类关系报道 | 潜在新伙伴关系、提名与计算依据、检索范围和验证路径 |
| unresolved | 未查、来源失败、身份未决、阅读不足或间接线索难以判定 | 已知线索、具体缺口和补查动作 |

完整检索后仍缺少原文细节时可记录“发现报道，但细节未决”，不要把检索覆盖和机制确定程度压成同一状态。未检出不等于全球零报道，不能写“首次发现”。

## 最终候选与验收

`candidates.tsv` 按 candidate、context、关系组织，包含：

- 对象：pair_id、target/candidate 身份、物种、异构体/构建体、序列/映射状态及 context。
- 提名与背景：candidate_origin、inclusion_reason、原始证据、context_status、selection_reason、counterevidence。
- 机制：hypotheses、method_result_refs、region_refs、analysis_status、模型适用范围。
- 报道：relation_report_status、evidence_assessment、review_coverage、literature_source_ids、research_progress、research_gap。
- 决策：priority_group/rank、priority_reason、validation_question、limitations、next_action。

多模式分数、多个 IDR/界面和实验明细引用上游表，保留原格式；没有进行的环节用状态与原因表示，不填伪数值。

最终报告同时回答“哪些伙伴已有依据”“哪些是新背景/机制假设”“哪些可能是新关系”“哪些还不能判断”。每项优先建议能够追到提名、背景、实际分析和报道核查；低分有实验支持者作为模型分歧保留。记录各阶段覆盖与截断，未复核者不能进入无报道类。
