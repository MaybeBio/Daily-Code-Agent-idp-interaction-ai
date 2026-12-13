---
name: pathway-query
description: 查询蛋白的 KEGG 与 Reactome 通路成员关系并核对身份映射；适用于功能背景解释，不把成员关系表述为富集显著性。
metadata:
  skill_level: operation
---

# 通路能力

当前适配器支持人类 hsa / HGNC。其他物种不能直接套用人类结果；需要其他工具
时明确实际来源与范围。通路成员关系不是基因集富集，也不是 LLPS 证据。

独立 HTTP 与解析脚本见 [tools.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/pathway-query/references/tools.md)。
Agent 根据问题选择库，决定是否需要名称表或映射补查；无需启动总流程。

KEGG find/genes 是模糊搜索，检查 exact 标志、物种和目标身份。多个 exact 候选
保留待消歧，不取第一条。截断的搜索不能作为无结果证据；必要时利用已核实
NCBI GeneID 补查。确认 gene_id 后可查询 link/pathway；list/pathway/hsa 名称表可共享。

Reactome 查询 HGNC 映射，保留 is_in_disease 和 is_inferred，直系同源
推断不能写成人源直接证据。请求需带 Accept: application/json；来源错误
不写为无通路。记录实际来源、日期、版本（未知则说明）；KEGG 学术使用注明
来源，Reactome 数据开放获取。

单个蛋白的通路查询交带来源的成员表。需要比较一组蛋白的功能背景时，
用规范蛋白 × 通路的成员矩阵，KEGG 按 `pathway_id`、Reactome 按 `st_id` 对齐，
按数据库分栏，保留 Reactome 的推断标记。需要概览覆盖时，可按通路画去重成员数条形图，
注明可映射且查询成功的蛋白分母、数据库版本和查询范围。身份未决或查询失败单列。
条形图的轴写成员数。父子通路可共享成员，跨库或跨通路的计数不可直接相加解释为独立支持。
