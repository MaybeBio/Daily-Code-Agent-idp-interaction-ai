# 蛋白调研状态(Protein Research State)设计目标

> 记录日期:2026-09-02

> 2026-10-13 职责调整：下文保留早期一站式设计供参考。现行 protein-research
> 负责蛋白身份、功能、定位、通路与一般序列背景；IDR、PhaSePred、LLPS 机制
> 专题由独立 condensate-research 承接。运行配置以 [Faculty 定义](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/faculties/protein-research.md)
> 为准，完整领域划分见 [新版草案](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/docs/project/faculty-partition/README.md)。

## 功能目标

给定一个蛋白(基因名/蛋白名/UniProt accession),自动完成调研并返回:

1. **UniProt 基本信息** — 蛋白名、物种、功能、序列、亚细胞定位、疾病关联、变异、PTM、互作、IDR
2. **HPA 定位信息** — Human Protein Atlas 的组织/细胞表达、亚细胞定位(免疫荧光证据)
3. **GO / KEGG / Reactome 注释** — 该蛋白的 GO terms 及其参与的通路
4. **序列性质和预测信息** — 基础理化性质 + 无序区/跨膜/信号肽/聚集倾向等预测;相分离专属性质优先
5. **文献调研信息** — 自动检索并总结该蛋白的功能、疾病、互作、相分离证据等文献综述

## 组件实现状态

### 已实现 ✅

| 需求 | 组件 | 位置 |
| --- | --- | --- |
| UniProt 基本信息 | `uniprot` skill(REST 获取 + 本地解析,含序列/功能/疾病/变异/IDR/互作/PTM/亚细胞定位字段) | `skills/uniprot/SKILL.md` |
| HPA 定位与表达信息 | `hpa` skill(REST 获取 + 本地解析:亚细胞定位 ICC/IF 及可靠性、预测定位、逐组织蛋白 IHC 与 RNA nTPM、蛋白分类、疾病、癌症预后、分泌组、血液浓度;18 个字段,15 项单测) | `skills/hpa/SKILL.md` |
| GO / KEGG / Reactome 注释 | GO 经 `uniprot` skill 字段覆盖;KEGG/Reactome 经 `pathway-query` skill(KEGG REST 解析+通路列表,Reactome ContentService 通路/反应映射;12 项单测) | `skills/pathway-query/SKILL.md` |
| 无序区预测 | `idr-prediction` skill(MobiDB 在线注释 + 本地 mobidb-lite 共识与 8 单预测器 + AlphaFold pLDDT) | `skills/idr-prediction/SKILL.md` |
| 序列性质全景 | `seq-properties` skill(localCIDER:FCR/NCPR/κ/SCD/ω/Das-Pappu 分区等;6 项单测) | `skills/seq-properties/SKILL.md` |
| 相分离预测 | `phase-separation-predict` skill(PhaSePred web 存档 API 优先 + 本地 pixi 管线兜底;4 分数+rnk+12 方法 rank+工具特征;6 项单测) | `skills/phase-separation-predict/SKILL.md` |
| GO 注释 | 经 `uniprot` skill 的 GO 字段覆盖 | `skills/uniprot` |
| 基础序列性质 | `bio-sequence-properties`(Biopython:MW、pI、不稳定指数、疏水性) | `bioSkills/sequence-manipulation/sequence-properties/` |
| 结构预测 | `bio-structural-biology-alphafold-predictions` 等 structural-biology skills | `bioSkills/structural-biology/` |
| PubMed 检索 | `bio-entrez-search` / `bio-entrez-fetch` | `bioSkills/database-access/entrez-search/` |
| 本地文献 RAG | `scholar-rag-mcp`(PDF 摄入 → Qdrant 语义检索,11 个 MCP 工具) | `../scholar-rag-mcp/` |

### 未实现 ❌

| 缺口 | 说明 | 建议实现 | 优先级 |
| --- | --- | --- | --- |
| ~~HPA 专用 skill~~ ✅ 已实现 | `hpa` skill 已完成(2026-09-02):双脚本模式,18 字段,15 项单测通过,见 `skills/hpa/SKILL.md` | — | — |
| ~~单蛋白通路查询~~ ✅ 已实现 | `pathway-query` skill 已完成(2026-09-02):KEGG REST(`find`/`link`/`list`)+ Reactome ContentService(`/data/mapping/{resource}/{id}/pathways`、`/reactions`),12 项单测通过,见 `skills/pathway-query/SKILL.md` | — | — |
| ~~无序区预测~~ ✅ 已实现 | `idr-prediction` skill 已完成(2026-09-07):MobiDB API + 本地 mobidb-lite 共识 + 8 单预测器 + AFDB pLDDT,见 `skills/idr-prediction/SKILL.md` | — | — |
| ~~序列性质全景(κ/SCD/Das-Pappu 等 localCIDER 描述量)~~ ✅ 已实现 | `seq-properties` skill 已完成(2026-09-07):localCIDER 全景(FCR/NCPR/κ/SCD/ω/芳香占比/促无序/促扩展/Das-Pappu 分区),6 项单测,见 `skills/seq-properties/SKILL.md` | — | — |
| ~~相分离专属预测~~ ✅ 已实现 | `phase-separation-predict` skill 已完成(2026-09-07):PhaSePred web 存档 API 优先 + 本地 pixi 管线兜底,4 分数+rnk+12 方法 rank+工具特征(PLAAC/PScore/catGRANULE/ESpritz/DeepCoil 等),6 项单测,见 `skills/phase-separation-predict/SKILL.md` | — | — |
| 聚集倾向预测 | AGGRESCAN/TANGO 类聚集预测暂无 | 新建 `aggregation` skill,或纳入 seq-properties 扩展 | 低 |
| 文献调研编排 | 有检索能力,无"给蛋白自动做综述"的编排;scholar-rag-mcp 未接线 | 新建 `protein-literature-review` skill:entrez 检索 → 摘要/全文获取 → 结构化综述 | 中 |
| 顶层编排 | 无 workflow 串联五条线(`bioSkills/workflows/` 均为测序流水线) | 新建 `protein-research` workflow skill;或依赖 `faculties/protein-research.md`(faculty 声明,已建)分发给各 skill | 中 |

### 补丁记录(已知缺口,待修)

| 缺口 | 详情 | 修复计划 |
| --- | --- | --- |
| ~~uniprot 解析特征字段不完整~~ ✅ 已修复 | 已扩 `uniprot_parse.py` 字段注册表:`transmembrane`(Transmembrane)、`signal_peptide`(Signal)、`topological_domains`(Topological domain)、`coiled_coil`(Coiled coil)、`compositional_bias`(Compositional bias),字段总数 21→26,121 项单测通过(2026-09-07) | 已销账 |

## 路线图建议

1. ~~`hpa` skill~~ ✅ 已完成(2026-09-02)
2. ~~单蛋白 KEGG/Reactome 查询组件~~ ✅ 已完成(2026-09-02)
3. 序列性质与相分离预测 skill
4. 文献综述编排 + scholar-rag-mcp 接线
5. 顶层 `protein-research` workflow 汇总
