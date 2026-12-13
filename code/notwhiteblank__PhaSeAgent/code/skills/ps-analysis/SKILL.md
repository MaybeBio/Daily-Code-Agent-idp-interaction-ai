---
name: ps-analysis
description: 相分离分析 workflow：按研究问题编排单个或一批蛋白的身份/序列核验、IDR 与序列性质分析、相分离倾向预测、关键区域定位、突变效应分析、LLPS 文献核查及证据综合。用于相分离专题或已提名疾病候选的领域分析，由 condensate-research 等适用 Faculty 引用。
metadata:
  skill_level: workflow
---

# ps-analysis

这是第二层 workflow Skill，在相分离领域内编排分析。第三层组件 Skill 提供
方法、工具操作与解读边界，不要求把任务翻译成
一次 `ps-analysis run`。取数/解析辅助脚本属于各组件 Skill，本地预测使用 env 中的科学工具。
不依赖 src 目录、ps_analysis 包或统一 CLI；旧执行器已归档。

## 输入、流程与交付

接收研究问题或领域任务卡、单个/批量候选、物种与异构体、序列/已有产物、
研究条件和预算。任务卡已确定的候选提名依据与验收要求沿用上游记录。

按依赖组织以下环节，已有结果可核验后跳过，单项问题只选需要的子流程：

1. 核验身份、实际序列与可复用背景，解决会影响下游的映射/坐标问题。
2. 按问题取得 IDR 注释/预测和序列性质；分别记录来源、坐标、范围与缺失原因。
3. 需要相分离倾向时，通过 phase-separation-predict 选择适用模型和模式，核查输入资格、全长/片段范围与结果映射。
   候选综合评估时，按该 Skill 的驱动线索说明，复用已有序列、结构、互作和文献记录评估潜在驱动因素。
4. 寻找候选关键区段时使用 phase-separation-region；比较指定变体、缺失或位点扫描时使用 phase-separation-mutation。按所选方法取得必要的 IDR、WT 序列、坐标或条件，不把区域分析设为所有突变任务的前置要求。
5. 查询和阅读 LLPS 文献，结合预测与条件/机制证据综合，交付结果、限制和验证建议。

IDR 与序列描述、文献取证可按依赖并行推进。疾病发现任务按模型适用性评分，
IDR 用于候选解释。研究问题明确限定 IDR 时，按该范围筛选。
workflow 决定步骤与依赖，具体 API、命令、参数和输出解读按对应操作 Skill 执行。

## 决策依据

围绕用户实际问题决定需要哪些信息。相分离专题通常需要身份与序列、数据库背景、
序列性质与预测、文献证据；单项问题只选择相关能力和必要依赖。
先查已有文件和有效缓存，再决定补什么。计划可以因身份歧义、数据缺失、预测
失败或新文献改变，不必运行所有模块或遵循统一阶段顺序。

接收其他领域任务时核验候选身份、FASTA、研究背景/条件、已有证据与产物路径，
复用匹配对象和版本的蛋白背景及计算结果。疾病关键蛋白的提名与多领域证据
汇合由研究层 disease-llps-discovery 组织；这里负责候选的 IDR、相分离预测、
LLPS 机制与报道核查，不重新包办疾病发现路线。
交接结果按实际工作给出所选模型与输入范围、评分状态、潜在驱动因素及依据、
实验报道与适用条件、证据缺口和验证建议，并链接原始数据与来源。

| 当前需要 | 可用 Skill |
| --- | --- |
| accession、物种、异构体、FASTA、功能与 GO | uniprot |
| 人类亚细胞定位及可靠性 | hpa |
| KEGG / Reactome 通路成员关系 | pathway-query |
| 序列组成、电荷模式与理化描述 | seq-properties |
| 无序区共识及实验注释 | idr-prediction |
| 相分离预测及模型特征 | phase-separation-predict |
| 候选关键区域、基序、局部曲线与模型归因 | phase-separation-region |
| 指定突变、缺失、组合突变与位点扫描 | phase-separation-mutation |
| 文献检索、阅读、补查、证据评价与综合 | deep-research + llps-literature |

文献调查由当前 Agent 使用 deep-research 的工具组件完成，llps-literature
约束研究内容和证据解释。不要另造相关性模型调用、固定提取流水线或模板综述。

批量规划参考 [batch.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/ps-analysis/references/batch.md) 的共享原则；环境与正常加载约定见 [environments.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/ps-analysis/references/environments.md)。需要保存或恢复时参考
[workflow.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/ps-analysis/references/workflow.md)，交付字段参考
[output-contract.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/ps-analysis/references/output-contract.md)。按需阅读，不必全部加载。

## 用图解释分析结果

在能帮助用户理解分布、优先顺序、区段位置或多来源差异时，交付相应的分析图和作图数据。按实际执行的操作 Skill 选择图形，并复用已核验的图。批量相分离打分通常附分布图，查单个整体分数可直接交表。多个操作共同回答区段问题时，使用核验过的共同坐标整合结果，各轨保留自身量纲和证据类型。论文组图按独立的绘图任务及其输入处理。

## 不可丢失的边界

- 规范身份包含物种、accession、异构体和实际序列；保留原始输入行到对象的映射。
  FASTA 标题不是已核实的数据库身份。歧义先保留候选，只问影响后续的缺失信息。
- 不同物种、异构体和构建体的证据不能无说明地归到同一对象。
- 报告 IDR 来自 MobiDB/MobiDB-lite；PhaSePred 内部 ESpritz 特征独立保留。
- 全长/异构体与片段的输入及预测结果分别记录，评分不直接解释为已校准概率。
- 局部倾向、模型重要性、缺失敏感性与实验必需性分别报告；同一模型的整体、局部与突变输出不计作独立证据。WT 与 Mut 按实际序列、原蛋白坐标及相同模型/模式/条件比较；组合突变不相加单突变效应。
- IDR、预测得分和凝聚体定位分别作为支持线索；核查 LLPS 实验、条件、伙伴与反证。
- 区分无注释、不适用、未运行、失败、身份待定和预算中止。
- 未检索到报道不等于不存在报道；低预测分数不构成省略文献调查的理由。
- 最终结论由你综合并注明依据。结构校验和计算成功都不能代替研究判断。
