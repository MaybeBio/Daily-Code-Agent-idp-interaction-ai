---
name: idr-prediction
description: 获取或预测蛋白质内在无序区，根据实际序列选择 MobiDB 注释、本地 MobiDB-lite 或单预测器结果，返回区段、无序比例及判读。适用于 IDR 分析；AlphaFold 置信度可作辅助，无序结果不直接作为相分离结论。
metadata:
  skill_level: operation
---

# IDR 预测

内在无序区（intrinsically disordered region，IDR）是蛋白质中没有稳定折叠结构、可在多种构象之间变化的区段。无序描述的是结构状态，不等于没有功能；某些区段还会在结合伙伴后形成结构。

本 skill 获取或预测哪些残基可能无序、无序区段在哪里，以及它们占序列的比例。无序预测、实验注释和结构模型的低置信度分别解释；IDR 或低复杂度区的存在，不能单独证明相分离。

## 确定分析目标

根据用户的问题，确定需要分析整蛋白、指定区段，还是实际实验构建体。整蛋白分析返回 IDR 区间和无序比例；关注某一区段时，返回该区段的无序情况及其在原蛋白中的位置；比较异构体或构建体时，分别使用对应的实际序列。

区分“寻找较可靠的长 IDR”与“检查短无序片段或边界”。MobiDB-lite 共识主要用于长 IDR；短片段没有进入共识时，继续查看单预测器结果，不直接判为有序。

## 准备输入

核对物种、accession、异构体、序列来源和长度。数据库注释使用前比较记录中的 `sequence` 与目标序列；不把 canonical 注释直接套给不同的异构体、突变体或人工构建体。

分析天然蛋白的某个区段时，优先在全长序列上预测，再提取对应位置，保留上下文。分析实验构建体则使用实际构建体序列，注明标签、linker 和切割等改动；切片结果与全长结果分开记录。

膜蛋白可先分析全长，再结合拓扑分别查看胞内侧、胞外／腔内和跨膜区段。需要比较两侧时分别汇总，不把多个环拼接成天然序列，也不把序列预测直接解释为该区段在膜环境中的实际结构。

使用从 1 开始、包含两端的区间坐标。为切片和构建体保存局部坐标与原蛋白坐标的对应关系。批量 FASTA 的记录 ID 保持唯一。

## 选择来源与方法

根据序列、已有数据和用户指定的来源选择方法。用户要求仅查数据库时，保留未覆盖或序列不匹配的状态；允许本地预测时，可对实际序列运行 MobiDB-lite。已有可靠结果就按版本和序列复用，无需固定执行“先查库、再本地”的流程。

| 来源／方法 | 输入 | 用途与侧重 | 使用说明 |
| --- | --- | --- | --- |
| MobiDB | UniProt accession，并核对数据库序列 | 获取已有预测、共识和实验注释；按来源分别呈现 | [MobiDB](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/mobidb.md) |
| 本地 MobiDB-lite | 一条或多条实际序列 | 多预测器共识，侧重长 IDR；适用于自定义序列和批量分析 | [MobiDB-lite](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/mobidb-lite.md) |
| IUPred、ESpritz、DisEMBL、GlobPlot 单预测器结果 | MobiDB 记录或本地预测输出 | 检查短片段、共识边界和方法分歧；各模型的定义与阈值不同 | [单预测器](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/component-predictors.md) |
| AlphaFold pLDDT | 与目标序列对应的模型或置信度记录 | 辅助查看低置信度区段；不是独立的实验无序注释 | [AlphaFold](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/alphafold.md) |

需要检查方法分歧时，提取相关单预测器结果；它们已经参与 MobiDB-lite 共识，不能再当成独立证据计数。DisProt／IDEAL 的实验无序注释单独列出。PhasePDB 是相分离注释，不作为无序预测。

## 获取或执行预测

按所选 reference 获取原始记录、调用工具，再用 `scripts/idr_parse.py` 提取所需字段。批量查询和预测完成后，按记录 ID 核对输入与输出；保留成功结果及未覆盖、缺失和失败的记录。宿主环境与脚本入口见 [tools.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/tools.md)。

本地预测复用已准备的环境和锁定源码，按输入规模选择线程和分块。使用 `--force` 生成不完整共识时，注明哪些预测器可用；无法核实覆盖时保留这一限制。环境缺失与算法失败分开记录。

保存实际序列、来源、版本／查询日期、运行参数、原始输出及诊断信息。在线 MobiDB 与本地 MobiDB-lite 可能使用不同版本，不要求结果相同。

## 解释结果

先确认原始键和运行状态，再解释区间或比例：

- 有无序区间，报告区间、长度及占比，并注明是共识、单预测器还是实验注释。
- 来源明确返回零无序，写“该方法未检出符合条件的无序区段”，保留阈值和最短区段规则。
- 来源键缺失、数据库没有覆盖或预测失败，写缺失／未覆盖／失败；解析器返回的空列表不能自动改写成零无序。

逐残基分数、共识同意度和无序比例是不同的量。按对应方法的定义解读，不统一套用 0.5；也不把无序比例当成“蛋白无序的概率”。MobiDB-lite 的区段还经过平滑和长度过滤，不能只对其 `scores` 作一次阈值切分就声称复现了共识。

以区段为重点解释结果：高无序比例不保证存在很长的连续 IDR，低比例也可能包含一个相关的局部 IDR。比较蛋白或构建体时使用相同方法和参数，注明比例的分母；切片比例不作为整蛋白比例。

AlphaFold 低 pLDDT 作为辅助提示，结合序列预测和实验注释判断。低复杂度、有序／无序、相分离分别保留结论；报告中的 IDR 结果与 PhaSePred 内部使用的 ESpritz 特征也分开呈现。字段含义、缺失状态和阈值见 [结果解读](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/interpretation.md)。

## 返回结果

返回蛋白／区段身份、分析长度、IDR 区间、区间长度和无序比例，注明方法、来源、版本、阈值及坐标范围。实验注释另列；出现分歧时说明分歧在哪里、哪些结果可用，以及是否影响用户关注的区段。

定位无序区、比较边界或核查多个来源是否重叠时，提供共享序列坐标的区段轨道。批量比较无序比例时，用同方法的点图或分布图。只查询单个对象的比例或一个区间时，结果表通常足够。作图取数和区分缺失的方法见 [图形与数据](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/interpretation.md#图形与数据)。

附原始输出路径和失败／缺失记录。数据库结果注明 MobiDB 来源；使用 AlphaFold 数据时注明模型与数据来源。
