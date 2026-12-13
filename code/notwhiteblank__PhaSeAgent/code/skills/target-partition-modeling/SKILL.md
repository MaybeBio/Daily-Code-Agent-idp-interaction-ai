---
name: target-partition-modeling
description: 利用指定 scaffold、凝聚体组成和实验条件下的定量分配数据，建立或评估序列到 partitioning 的体系内模型，处理测量定义、分组验证和适用范围。适用于定量 client 模型；没有匹配数据或可验证模型时交付数据审计，不伪造 PC。
metadata:
  skill_level: workflow
---

# 特定体系的 partitioning 建模

这是第二层 workflow。围绕指定 scaffold/凝聚体体系的定量数据，组织测量审计、序列特征、模型拟合与独立验证，判断能否用于本次 client 排序。

**定量数据与终点核验 → 独立单位与验证设计 → 特征/物理模型 → 拟合与基线比较 → 适用范围内预测。**

接收 scaffold/client 构建体、条件、测量与来源，或一个有训练/验证范围的既有模型。没有自己的数据时可寻找匹配公开数据；找不到定量数据和适用模型时交付数据审计与机制线索，不为补齐候选表制造 PC。

condensate-research 审核构建体、体系与物理假设；data-analysis 接收合格测量和特征，负责统计拟合、独立验证与不确定性。任务卡指定本次范围，已有领域产物只读复用；跨领域新增需求返回协调者，不因共享 workflow 自动取得其他工具或数据处理能力。

## 1. 核对测量与数据资格

读取 [测量定义与数据资格](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/target-partition-modeling/references/measurement.md)，逐来源确认测量是 PC、荧光比、沉淀/质谱富集还是分配自由能，记录单位、转化、检测上下限和实际构建体。不同终点分别组织，确有校准依据时才转换。

整理 `partition_measurements.tsv`：measurement_id、scaffold/client、构建体与序列引用、context、measurement_type、value/unit、重复和实验来源、检出/删失/失败状态。A-containing 体系还包含其他组分和条件，不能仅用 A/B 序列相同就合并实验。

检查是否有足够独立对象和变异范围支持当前建模问题。只有少量重复、没有可留出的独立序列时，先做测量描述或探索拟合；二元标签或只给排序时可开展对应分析，但不能称为定量 PC 模型。

## 2. 先确定推广目标与验证设计

读取 [验证设计、特征与交付](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/target-partition-modeling/references/validation.md)。明确要预测同一 scaffold 下的新 client、新家族、新条件，还是新 scaffold，再据此划分独立单位。相邻窗口、同一蛋白、WT/Mut、同源和实验来源的重叠在建模前处理。

保存 `split_manifest.tsv` 和评价方案，区分模型选择与最终评价。无法实现所需独立性时缩小结论，例如只报告同体系序列内拟合，不用随机拆窗口声称推广到新蛋白。单 scaffold 数据不能评价跨 scaffold 泛化。

## 3. 选择特征与模型

先建立训练集均值等简单基线，再按数据资格比较长度、组成、电荷/芳香模式等可解释特征和适度正则化模型。需要时比较 FINCHES/其他物理特征或 ESM 表示，说明它们分别描述什么，不因维度增加就默认优越。

使用已有模型时核对其 scaffold、构建体、client 长度/组成、测量和条件是否覆盖本次对象。匹配者可按原定义推断；外推对象保留适用性标记，原模型不能回答的问题不通过任务背景文字补进去。

物理路线见 [物理模型与 EPIC-IDP](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/target-partition-modeling/references/physical-model.md)。chi 是有效相互作用特征；得到定量 PC 仍需具体分配模型、参数及验证。只有实际重现作者实现、条件与基准时才称复现，体系内新拟合需明确是本次建立的模型。

## 4. 拟合并检验新增方法是否有用

在训练折内拟合插补、标准化、特征选择与调参，在保留的独立对象上评价；验证结果不能反过来调好模型后仍称独立测试。固定表示模型可预提特征，涉及测试标签的选择和校准保留在训练流程内。

在同一评价设计中比较基线、简单特征和新增方法，保存逐对象的 out-of-fold/留出预测。连续终点按明确尺度报告误差和排序表现，分析分歧对象、长度/组成偏移和批次差异；不以训练相关性或少量极端值驱动的总体相关代表可用预测。

模型未优于基线或独立验证不足时保留结果与局限，采用更简单模型、探索排序或返回数据缺口。评价完成后才用确定方案拟合可部署的全数据版本，区分它与留出预测。

## 5. 对新候选预测并交接

对经过身份/序列核验且在适用范围内的 client 生成预测，保存所用体系、原生终点、变换尺度、模型版本与范围标记。没有可信区间方法就不生成区间；PC 换算仅在测量定义允许时进行。

`partition_predictions.tsv` 每行含 client/pair、构建体、context、model_ref、predicted_value/unit、scale、applicability、prediction_status、validation_ref、raw_artifact 和 limitations。将实测、训练拟合、独立留出和新候选预测分开，避免把已有观测的拟合值当作新发现。

交付测量审计、特征与处理、划分、模型/基线结果、逐对象预测和适用范围。用户需要解释区域或设计验证时，再结合成对机制/突变分析提出比较，不从相关特征单独断言因果。数据/模型不足则交付已完成部分与补证入口。

比较分配测量或评价模型时，按[测量、验证与预测的分析图](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/target-partition-modeling/references/validation.md#测量验证与预测的分析图)选图。只有数据审计或少量不相容观测时，优先交带条件和单位的表。图保留与模型验证相同的独立单位和划分。
