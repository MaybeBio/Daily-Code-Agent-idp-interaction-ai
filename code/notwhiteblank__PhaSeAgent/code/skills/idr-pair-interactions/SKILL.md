---
name: idr-pair-interactions
description: 使用 FINCHES 分析 IDR–IDR 或 IDR–折叠结构域表面的化学相容性、局部作用区域及匹配变体差异。根据连续无序区和三维结构选择模式，保存数值、表面定义与原蛋白坐标。
metadata:
  skill_level: operation
---

# IDR 与伙伴的相互作用分析

使用 FINCHES 的平均场相互作用和局部矩阵，分析 IDR 与另一 IDR 或折叠结构表面的化学相容性、候选作用区域或 WT/Mut 差异。接收比较问题与实际区域信息；完整发现任务或已有蛋白对都可接入。

## 选择输入模式

| 比较问题 | 所需输入 | 执行入口 |
| --- | --- | --- |
| IDR–IDR | 两个有来源的连续无序区及原蛋白映射 | 下文与[序列模式](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/finches.md)，`scripts/finches_batch.py` |
| IDR–折叠表面 | 连续 IDR、可信三维结构、链/区域与原蛋白映射 | [结构表面模式](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/folded-surface.md)，`scripts/finches_surface.py` |

对每个对象选择与科学问题相关的模式，同一蛋白对可同时采用两种。伙伴没有连续 IDR 时，继续判断其折叠结构表面是否适用；有 IDR 也不自动排除其折叠域参与。保存缺结构、映射未决、科学不适用与执行失败的实际原因，不将某一模式的不适用扩展为整个 FINCHES 不适用。结构域–结构域、特异基序识别和 PTM 依赖机制按对应方法处理，不能把表面化学相容性直接当成结合口袋识别或真实修饰效应。

已匹配输入和方法的结果可复用。跨模式采用各自定义的指标和背景；IDR–IDR epsilon 与表面窗口平均值分别解释。下面的连续双序列配对步骤适用于 IDR–IDR；结构表面模式按其引用准备输入和交付。

## 1. 核验序列并制定区段配对

核对物种、异构体、实际序列、构建体和 IDR 来源。一个蛋白有多个 IDR 时分别保留，按实验线索、机制问题与预算选择区段对；没有区域线索可安排适用 IDR 的探索配对，但记录实际覆盖。

每段保存 region_id、原蛋白从 1 开始的闭区间、序列、长度、IDR 来源及版本。不连续区域、膜两侧片段不拼接成天然连续 IDR。需要变体比较时核对 WT 残基并生成真实突变序列，保留插入/缺失映射。真实 PTM 只有在方法明确支持时解释，不把磷酸模拟替换等同真实修饰。

用 [结果汇总与坐标核验](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/results-and-checks.md) 中的 `finches_results.py coordinates` 对照本次完整序列核对输入区段。报告引用具体模序、位点或“落在某区段内”时，将相应声明一起核验；无此类声明不额外做模序扫描。区段不匹配先修输入，其他独立配对可继续；完整序列无法取得时保留映射未核实，不声称核验通过。

形成 `region_pairs.tsv`，区分 A–B、A–A/B–B 对照和 WT/Mut。client 语境可约定 B 为第一条、A 为第二条；方向只是计算/比较约定，不表示方法预测了招募方向。

## 2. 选择计算与比较尺度

读取 [FINCHES 调用与坐标](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/finches.md)，核对固定版本、数值栈、力场和参数。默认窗口 31 aa 是工具设置，按问题选择适用奇数窗口；短于窗口的区段改用有理由的尺度或记不适用，不填充/拼接凑长度。

需要总体化学作用时计算 epsilon，需要定位区段时计算局部矩阵，两者按问题选择。跨 B 比较先确定长度/尺度与方向约定，记录是否采用固定长度窗口、参考区段或自定义背景；不同长度原始 epsilon 不直接排序为亲和力。

选用 Mpipi 或 CALVADOS 等受支持模型，保存具体版本与设置，不把不同力场结果直接平均。需要盐条件扫描时使用已核对的参数范围，不能把模型条件与真实体系等同。

## 3. 运行并核对数值、轴与覆盖

先在适用的小批次检查接口和轴对应，再按已确认设置批量执行。每对保存实际输入、epsilon、局部矩阵、两轴位置数组、无序轨迹与诊断信息；图形是展示产物，原始矩阵是数值依据。

批量矩阵和置乱使用[长计算与断点](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/long-computation.md)中的现成数值入口 `scripts/finches_batch.py`，先提交配对输入，再按真实作业句柄等待。它不决定候选、区段或重复数。现成入口无法表达本次方法时才扩展驱动，先验证中断后跳过已完成单元、并发占用反馈和失败退出码，再启动长批次。读取指引本身不算通过这些验证。文件被其他进程占用时先处理其他独立单元，再回来续算。

按 reference 将窗口中心/范围映射到原蛋白，核对矩阵尺寸、输入长度和有效窗口数。形状或轴定义不符时保留错误并核对后端，不静默转置。未覆盖端部、不适用、输入未决和计算失败分别保存，不填零。

Mpipi 批量入口完成后自动生成数值交接目录；已有检查点用 `finches_results.py summarize` 补生成，无须重跑模型。它核对矩阵哈希、形状和轴，按两个计算方向分别输出 epsilon、分数含义、置乱计数与尾比例，保存判读版本。写表和解释引用这些字段；详细定义与调用见 [结果汇总与坐标核验](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/results-and-checks.md)。其他后端或自定义尺度先核验语义并提供相应解析，不能套用该 Mpipi 汇总器。

使用置乱或其他背景时，先说明它检验的是组成、顺序还是局部模式。原始 epsilon 的正负与相对背景的位置分别解释：`null ≤ observed` 的比例高，表示多数置乱分数更低，不表示原序列更强吸引。尾比例保留分子、分母及等值规则，不改称双侧 p、置信度或结合概率。确需显著性检验时，另行确定零假设、检验统计量、有限置乱处理和多重比较，再验证实现；不临时将较小尾比例改名为 p 值。

## 4. 解释相容性、局部区域与变体

基线校正后负值偏吸引、正值偏排斥，零是该尺度基线；没有通用的“接近 +1 无偏好”规则。epsilon 是模型描述量，不标为 kcal/mol、Kd、PC 或结合概率。它对第一条长度敏感且不默认交换对称，没有通用 partner 界线。

全局弱而局部强时保留局部机制假设。比较固定长度的局部窗口仍需考虑窗口数量和极值选择；报告最强窗口时说明选择规则、扫描范围和窗口数，不把局部中心称为接触残基。

WT/Mut 固定伙伴、方向、模型和条件，保存原值及 `mut − wt`。同长度替换下更负的 epsilon 表示模型作用更偏吸引；缺失/截短同时改变长度和区域，不能将全部差值归因于局部化学变化。组合突变独立计算。

二元相容性用于提出可验证区域和机制，不能单独证明多组分共同凝聚或选择性招募。未偏离置乱背景不能推出“只有 client 机制”；FINCHES 也不能简化为只看净电荷符号的模型。需要“偏向 A”的判断时加入合适的 scaffold/背景对照；仅自相互作用与异型作用比较不等于完整选择性模型。

分类名称按实际条件命名：尺度不一致不等于与文献冲突；已经运行但未胜对照不叫未运行或方法不适用。
更改统计定义或判读时，保留旧版，从相同原始结果生成新版本交接，再更新引用该结果的元数据、分类、排序理由和报告段落；输入与数值方法未变时不重跑模型。交回协调者时列出本次替换的版本和仍未更新的产物，后者保留待修订状态。

## 5. 交付与下游衔接

`idr_pair_results.tsv` 每行对应 region_pair/方法/条件，含 pair_id、两段 region_id、方向、model/version、salt/其他参数、window、epsilon、数值定义、result_status、local_matrix/position_refs、selection_rule、interpretation 和 limitations。

数值交接保留 `summary.json`、`metrics.tsv`、`handoff.md` 和作为提交标记的 `manifest.json`。下游每条解释与排序理由记录交接 revision、pair_id、metric；具体序列声明另引用坐标核验条目。交接目录的 completed 仅表示预期数值单元已核对，不表示整个科研任务完成。交付前检查本次实际引用的数值含义、坐标及版本，不要求再跑一轮全流程或重新检索所有文献。

`interaction_windows.tsv` 保存实际选出的两轴窗口原蛋白起止、窗口值、选择规则与扫描规模；不需要定位时可省略。附全部原始结果、失败/未决列表和必要图像。交给机制/排序层时说明支持哪种化学假设、尚缺哪类实验，不将模型差异改称已证实 partner gain/loss。

需要定位局部作用窗口、比较多个适用区段对或查看置乱背景时，按[数值结果的分析图](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/results-and-checks.md#数值结果的分析图)作图。只查一个方向的总体数值时，原生值、条件和有效背景计数表通常已足够。分析图由已完成并核对的结果生成，复用矩阵与检查点。
