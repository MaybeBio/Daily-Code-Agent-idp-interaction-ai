---
name: phase-separation-mutation
description: 分析氨基酸替换、缺失或组合突变对蛋白质相分离的可能影响，选择突变效应模型或配对评分，核对序列、坐标和实验条件，返回影响方向、原始分数及适用限制。适用于指定突变比较和位点扫描；寻找候选关键区段时使用 phase-separation-region。
metadata:
  skill_level: operation
---

# 相分离突变分析

突变可能改变蛋白质形成凝聚体的条件、与伙伴结合的方式，也可能影响凝聚体的流动性或聚集。这些变化是不同的预测目标。“更容易相分离”通常指在给定条件下更容易形成浓相，不等于液滴更多、更有流动性，也不直接等于致病。

本 skill 比较野生型（WT）与突变体，筛选可能影响相分离的变体，并解释影响方向和依据。需要整蛋白倾向或关键区域分析时，可在已安装的情况下分别使用 `phase-separation-predict` 或 `phase-separation-region`。

## 确定分析目标

根据问题区分指定突变比较、指定区域的位点扫描，以及缺失／组合突变分析。已有变体清单时直接比较这些变体；用户没有要求全面扫描时，不默认展开全长所有替换。

明确关注自身相分离、与指定伙伴共同相分离，还是进入已有凝聚体。记录已有实验条件及观测指标，例如饱和浓度、液滴形成、分配系数或流动性。条件未知时，可以做模型范围内的相对比较，但不能给出实际浓度阈值或声称适用于所有环境。

## 准备输入

核对物种、accession、异构体和实际 WT 序列。对每个替换核对原残基和位置，例如 `R521C` 必须满足 WT 第 521 位是 R。坐标从 1 开始、包含两端；切片或构建体同时保存局部坐标与原蛋白坐标。序列不匹配的记录先列出原因，不静默改成 canonical 序列上的另一个位点。

生成实际突变序列，并保留变体 ID 与输入记录的对应关系。组合突变在同一条 WT 序列上同时引入；缺失和插入保留对齐关系，不能把后续位置平移后仍称为原蛋白坐标。具体比较规则见 [配对比较](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-mutation/references/paired-comparison.md)。

膜蛋白按研究所在侧选择连续区段，注明膜锚定和伙伴。常规水相 LLPS 模型不适合直接解释跨膜螺旋；不同侧的片段不拼接成天然序列。研究实际实验构建体时使用真实序列，包括标签、linker 和截短。

磷酸模拟替换作为氨基酸突变分析；S／T→D／E 不等同于真实磷酸化。只有工具明确支持相应修饰时，才解释真实 PTM 的模型输出。

## 选择工具

先选择能回答当前问题、且输入适用的模型。直接突变效应预测、序列评分差和物理相互作用变化分别呈现，不按统一“突变分数”混合。表中“—”表示尚未核实明确倾向。

| 工具／用法 | 训练数据或建模依据 | 方法 | 回答的问题与倾向 | 使用说明 |
| --- | --- | --- | --- | --- |
| PSMutPred | 已有实验相分离效应的错义变体；影响任务以随机生成变体作背景 | LR、RF、SVR；分 IP 与 SP 任务 | 是否影响相分离，以及增强／减弱；随机背景不等于实验无效突变 | [PSMutPred](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-mutation/references/psmutpred.md) |
| catGRANULE 2.0 mutagenesis | 人类 LLPS 相关蛋白标签；突变模块比较序列 RF 的局部曲线 | 序列物化特征 RF＋作者突变评分 | 局部相分离倾向变化；与整蛋白 MLP 分数区分 | [catGRANULE 2.0](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-mutation/references/catgranule-2-mutation.md) |
| PSPHunter mutation | 相分离蛋白／背景蛋白标签，独立示例使用 word2vec 子模型 | RF 评分；逐位点替换后比较 | 突变序列评分变化；并非直接用增强／减弱标签训练 | [PSPHunter](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-mutation/references/psphunter.md) |
| LLPSense | LLPSDB v2 的单蛋白体外体系及环境条件 | ProtT5 表征＋13 项条件特征＋XGBoost | 同一条件下 WT／Mut 比较，或条件响应变化；自身相分离体系 | [LLPSense](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-mutation/references/llpsense.md) |
| FINCHES | 粗粒化力场相互作用参数；不使用突变效应分类标签 | Mpipi／CALVADOS 系列参数＋解析相互作用计算 | IDR 自身或与指定伙伴的相互作用变化；机制辅助 | [FINCHES](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-mutation/references/finches.md) |
| 其他相分离预测器的配对评分 | 各预测器原有蛋白或区段标签 | 依所选模型 | —；仅作探索性比较，不冒充经过验证的突变效应模型 | [配对比较](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-mutation/references/paired-comparison.md) |

不要求把表中工具全部运行。需要解释机制时，可补充芳香族残基、电荷模式、RG／FG 模式和 IDR 上下文；这些描述本身不能判定突变增强或减弱相分离。

## 执行分析

按所选 reference 准备输入和调用固定模型，优先复用已有环境。WT 与 Mut 使用同一工具、模型版本、模式、序列范围和环境条件；伙伴依赖的比较还要固定伙伴及其状态。突变体所需特征按其实际序列重新计算；不能通过复用 WT 查表记录得到“突变体结果”。

PSMutPred 等直接效应模型按原生变体输入调用，不额外制造一个“WT 突变分数”相减。需要 WT／Mut 配对的工具则保存两者原始输出和差值。条件扫描在每个条件点分别配对，条件响应斜率与固定条件下的增强／减弱分开解释。

小范围比较先使用指定变体；完整扫描按工具实际生成规模估算任务量。PSPHunter 的独立扫描包含原残基对照；输出数量不能直接按 `19 × L` 核对。组合突变单独预测，不相加单突变效应。

保存实际输入序列、变体清单、条件、工具／模型版本、参数、原始输出和诊断信息。按变体 ID 核对结果，保留失败、未覆盖及不支持的变体。工具或资源缺失时继续完成可执行部分，在结果中说明缺项及其影响。

## 解释结果

先确认字段定义和方向，再解释效应：

- PSMutPred 的 IP 回答“是否可能有影响”，SP 回答增强／减弱。IP 支持不足时，不仅凭 SP 给出确定方向；没有核实 IP 界线时，保留连续分数并说明方向预测的条件。
- 普通配对评分可定义 `ΔS = S_mut − S_wt`，但必须注明分数越高代表什么。它不是实验效应量，也不能直接换算成饱和浓度变化。
- 作者原生突变分数保留其公式和符号；尚未核实符号时不自行标注增强／减弱。FINCHES 相互作用参数也不按分类概率解释。
- 有作者界线时注明版本、模式和来源；没有界线时保留连续值与同一模型内的排序，不默认套用 0.5 或“变化超过 10%”。

需要背景分布时，优先使用对应版本的完整官方预测表，注明背景是随机替换、ClinVar 变体还是筛选后的候选。蛋白组分位数不能当成突变效应分位数。只有候选表或找不到完整表时跳过，不据少量极端例子划分高低。

结合所选模型的训练范围、是否处于 IDR／结构域及伙伴条件解释分歧。落在预测关键区域可增加后续验证的理由，不能替代变体效应证据。形成凝聚体、液态性质、不可逆聚集和临床致病性分别保留结论。

## 返回结果

返回变体 ID、WT 校验、实际构建体、原蛋白坐标、工具与模式、原始字段、配对差值或原生效应分数，以及影响方向和判读依据。需要扫描时附位点×替换矩阵，并标明 WT 对照、缺失和失败。

单个变体只有整体分数时用表即可。需要看多变体排序、条件响应或局部变化时，按 [变体结果图](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-mutation/references/paired-comparison.md#变体结果图) 用排序点图、配对图、响应曲线或对齐的序列轨。系统扫描且位置×替换网格有可比数据时，附热图以显示热点和覆盖。

给出与用户目标对应的候选优先级，说明排序依据及尚不能确定的内容。需要实验验证时，建议与预测目标对应的比较和必要对照；不能把模型排名写成已经验证的增强／减弱突变。附原始结果路径；无需固定生成长篇调研报告。
