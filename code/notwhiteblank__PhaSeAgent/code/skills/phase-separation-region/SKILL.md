---
name: phase-separation-region
description: 定位蛋白质中可能影响相分离的关键区段或基序，选择区域分类、模型归因、缺失扫描或局部倾向曲线，映射原蛋白坐标并提出待验证候选。适用于关键区域分析；区分局部高分、模型重要性与实验必需性。
metadata:
  skill_level: operation
---

# 相分离关键区域分析

相分离可能由多个分散的相互作用位点共同促进，也可能依赖某个结构域或连续区段。这里的“关键区域”是指值得进一步检验其贡献的候选位置；仅凭局部高分，不能认定删除它就会阻断相分离，也不能认定它单独就能形成液滴。

驱动区段分析先分两类：连续 IDR 以 PhaSeMotif 找基序候选，再用组成、局部倾向、PTM 和相互作用解释；折叠结构域按结构域注释、结构和缺失分析解释。两条线分开定位、分开解释，最后再合并候选。

本 skill 定位候选区段，区分 IDR 基序、折叠结构域、区域模型预测、归因／缺失分析和序列机制解释。若已安装其他相关 skill，整蛋白倾向可使用 `phase-separation-predict`，具体替换或构建体比较可使用 `phase-separation-mutation`。

## 确定分析目标

区分寻找促进相分离的区段、调节区段、与指定伙伴相互作用的区段，还是解释某个已知突变。用户只说“找关键区域”时，先按 IDR 和折叠结构域分区：IDR 用 PhaSeMotif 找基序候选，折叠域用结构域方法，同时保留模型未覆盖的调节机制，不承诺找出所有必要区域。

根据已有信息选择证据：有经过核对的实验缺失／片段数据时先利用它；只有序列时，IDR 走 PhaSeMotif，折叠域走注释和结构。寻找抑制区段时，不能只用偏重正向贡献的归因方法，然后把其低分区称为抑制区。

## 准备输入

核对物种、accession、异构体和实际序列。先标出已有的结构域、IDR、膜拓扑及实验构建体范围；缺少无序信息且所选工具需要 IDR 时，先取得可靠 IDR 注释或实际序列的无序预测；已安装 `idr-prediction` 时可使用该能力。不要为了使用某个工具，把整条蛋白直接当成 IDR。

保留序列上下文。需要 IDR 输入的模型分别分析真实连续 IDR；全长模型或曲线工具按其输入要求运行后再映射区段。膜蛋白按胞内侧、胞外／腔内及跨膜区分别解释，常规水相预测器不用于直接判定跨膜螺旋的行为，也不把跨膜段隔开的环拼接起来。

使用从 1 开始、包含两端的原蛋白坐标；每个输入区段保存起止位置及局部坐标对应关系。重复短序列可能出现在多个位置，不能仅取第一次字符串匹配作为基序坐标。实际构建体与天然蛋白分别记录。

PhaSeMotif 先查当前项目工作区（`results/`、`experiments/`）中是否已有可复用结果；候选结果必须同 UniProt、同序列 SHA-256、同模型权重与版本，且 IDR 起止一致；复用后在 `method_decisions.tsv` 记录来源路径和 `reused`。序列或模型不一致时重新运行，不能按 accession 直接套用。

## 选择工具

每次分析先结合用户问题、物种、序列与结构注释，逐项评估下表方法，再选择需要执行的组合。用户限定方法或范围时遵从其要求。评估各方法不等于全部运行，也不默认只运行 catGRANULE 和 ParSe v2，或换成另一套固定组合。

把科学适用性与执行条件分别判断：前者看模型回答什么问题、训练标签和物种、是否需要连续 IDR、输入长度及结构域重叠；后者看兼容环境、权重、完整模型与子模型、官方服务和验证要求。不能因为某个入口较容易调用就认定它最适合，也不能因当前 Python 中不能导入就写“未安装”；先检查已有兼容环境、作者资源和可用入口，仍受阻时写明已检查的范围。

按目标与候选规模检查证据覆盖。若任务仅需对百条级候选池做纯序列物理驱动架构归类（如区分折叠多价、电荷 block 聚两性电解质、芳香 sticker-spacer、极性低复杂度），优先使用一级轻量语法筛查（`gin` 批量 90 维 ZSV + `seq-properties` 的 `idr_grammar_screen.py` 模块物理量与置乱 $z$-score），不要在百条粗筛池上全量跑 `PhaSeMotif` 深度归因或 `FINCHES` 二维窗口矩阵批处理。进入重点蛋白（单蛋白或缩圈后的 Top 10–30 候选）关键区段定位时：连续 IDR ≥50 aa 以 PhaSeMotif 为主方法；先查已核验结果，命中则复用，否则对实际 IDR 运行 `predict_main`，再对 score > 0.5 的 IDR 运行 `analyse_main`，把返回基序作为候选驱动区段。dSCOPE、PSPHunter 用作正交验证，不替代 PhaSeMotif 的 IDR 基序定位。没有 ≥50 aa IDR、输入不满足或环境不可用时，在 `method_decisions.tsv` 记录 `not_applicable` 或 `blocked` 及原因，继续其他分析。折叠结构域：用 Pfam/InterPro 注释、AlphaFold/PDB 结构、表面 patch/pocket、结构域缺失或替换来解释，不用 PhaSeMotif 硬套。组成、成块语法（`gin` ZSV、`seq-properties` 的 `κ`/`SCD`/`block_zscores`）和局部曲线（catGRANULE、ParSe、FuzDrop、LLPhyScore）用于解释已定位的 IDR 区段为什么可能驱动，不靠自编固定窗口布尔硬阈值冒充独立驱动区段证据。需要解释重点候选 IDR 的自身或伙伴局部吸引/排斥区段时，评估 FINCHES 的 IDR–IDR 与 IDR–折叠表面模式；伙伴没有连续 IDR 时，仍按现有结构判断表面模式是否适用。具体输入与执行见 `idr-pair-interactions`。

执行前简要说明拟采用的方法及其用途，并在 `method_decisions.tsv` 保留覆盖下表方法的取舍记录：`region_type｜方法｜要回答的问题｜输入与适用范围｜选用或排除依据｜执行状态与限制`。`region_type` 用 `IDR_motif` 或 `folded_domain`。理由相同的方法可以合并说明，但每种方法的去向要可辨。PhaSeMotif 行必须写明 `run`／`reused`／`not_applicable`／`blocked`、输入 IDR、序列哈希、motif ID 和来源路径；折叠域行写明所用注释/结构/缺失方法。不选用的依据可以是输入不符、问题不匹配或新增信息有限；适用但缺少输入、权重或服务访问条件的，列为暂缓或受阻。未运行不记为阴性，也不要用其他工具的输出替代它的完成状态。

任务卡若建议把片段放回整蛋白模型重打分，先核对模型是否适用于该输入。片段继承全长数据库特征、长度不足而缺失输入或偏离训练语境时，不把片段高低分作为驱动定位的主要依据；可保留为分数来源诊断。全长特征归因不等于残基归因，边界裁剪也不等于系统缺失扫描。需要驱动定位时，继续评估相关区域/缺失/基序方法；原范围内可调整后执行回报，方法知识不足或需其他领域时提出具体调研/协作请求。

表中“—”表示尚未核实明确倾向。按选定方法读取对应 reference；局部曲线工具的调用和判读见局部曲线手册。

| 工具 | 训练数据或建模依据 | 方法 | 输出与倾向 | 使用说明 |
| --- | --- | --- | --- | --- |
| dSCOPE | 实验关键区段作正例，同蛋白其他片段作背景；人类训练、酵母测试 | 序列／物化特征＋RF，TPOT 优化 | 关键区段类别预测；背景片段不等于实验无作用区 | [dSCOPE](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-region/references/dscope.md) |
| PhaSeMotif | 人类高相分离倾向蛋白及背景蛋白中的 IDR 标签 | CNN＋多头注意力；guided backpropagation 提取贡献 | IDR 内促进模型正向预测的基序；以 IDR 语境为主 | [PhaSeMotif](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-region/references/phasemotif.md) |
| PSPHunter driving region | 相分离蛋白／背景蛋白标签；区域通过序列缺失后重新评分定位 | RF；独立示例为 word2vec 子模型＋20 aa 缺失扫描 | 模型对缺失敏感的区段；不是独立关键区域标签训练 | [PSPHunter](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-region/references/psphunter.md) |
| catGRANULE 2.0 profile | 人类 LLPS 相关蛋白标签，序列物化特征 | RF，23 aa 窗口曲线 | 局部相分离倾向；与整蛋白 MLP 输出区分 | [局部曲线](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-region/references/local-profiles.md#catgranule-20) |
| FuzDrop | droplet-driver／client 蛋白及促进液滴的区段 | 无序结合特征＋回归评分 | droplet-promoting region；偏重无序结合和液滴状态 | [局部曲线](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-region/references/local-profiles.md#fuzdrop) |
| ParSe v2 | 相分离 IDR、其他无序区和折叠序列的物理性质 | 聚合物尺度与物化特征分类，滑动窗口 | P／D／F 区段及物理描述；IDR 驱动语境 | [局部曲线](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-region/references/local-profiles.md#parse-v2) |
| LLPhyScore residue-level | 相分离序列与人类／PDB 背景；PDB 物理特征嵌入 | 可解释物理特征评分 | 局部物理倾向及特征分量；— | [局部曲线](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-region/references/local-profiles.md#llphyscore) |
| FINCHES intermap | 粗粒化力场相互作用参数 | 局部窗口间解析相互作用计算 | IDR 自身／与指定伙伴的相互作用区段；机制辅助 | [FINCHES](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-region/references/finches.md) |

PLAAC、RG／FG 模式、芳香族残基、电荷和低复杂度可用于解释候选。将它们标为组成或模式注释，不能把“命中一个模式”写成已找到相分离必需基序。

## 执行分析

执行顺序：先划定 IDR 和折叠结构域；IDR 先用 PhaSeMotif 定位基序，再用组成、局部倾向、PTM 和相互作用解释；折叠域先用注释和结构定位表面/口袋，再用缺失或替换检验。按所选 reference 调用工具，保存逐残基／窗口原始结果和作者输出的区段。PhaSeMotif 的 IDR 分类与基序分析是两个入口；仅运行分类不能返回基序。对每个候选 IDR 先运行 `predict_main`，再对 score > 0.5 的 IDR 运行 `analyse_main`，保存 `idr_predictions.csv`、`motif_analysis.json` 和 `motifs.tsv`；把 `Choose_result` 的 0-based 索引按 `idr_start + i` 映射到 1-based 原蛋白坐标。PSPHunter 的删除窗口分数与完整 WT 分数也不能混称为“该残基相分离概率”。

执行后更新方法取舍记录，区分新运行、复用已核验结果、受阻、未选用及已运行未检出。输入长度不足、分类未达到归因条件、归因失败和有效归因未返回基序是不同状态，分别说明；不降低阈值或随意补长以获得正结果。复用结果先核对序列、模型与参数，不能把同一计算写成新增证据。

核对每条输入的输出状态、长度和坐标定义，再转换到原蛋白。滑动窗口记录窗口长度、步长、中心／起点和端部处理；没有输出覆盖的位置保留缺失，不填零。作者已返回区段时先保留原区段，自行合并或平滑时另存结果并注明规则。

归因分析保留使用的正／负目标、背景或删除基线。自定义缺失比较统一模型、参数和环境；把待测区段从 WT 中删除后重新预测，注明长度变化和模型外推。它可帮助筛选构建体，不能把删除造成的所有变化都归因于一种相互作用。

候选按用户目的整理。需要交叉核对时，比较方法不同的证据，不把同一基础模型的整体分数、局部曲线和归因结果计为三份独立支持。执行细节和候选整理见 [区域结果解读](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-region/references/region-interpretation.md)。

## 解释结果

先回答 PhaSeMotif 给出哪些 IDR 基序候选，再回答哪些组成、局部倾向、PTM 或相互作用解释这些候选；折叠结构域单独回答结构域边界、表面/口袋和缺失证据。同一位置获得多类支持时，列明各自依据，不把同一基序的归因和性质曲线算成两份独立证据，也不直接升级成实验必需区域。

阈值按对应工具解释。分类分数、归因密度、删除后分数和物理相互作用参数不是同一种量；没有作者界线时保留连续值与同一条曲线内的排序。按前若干名或分位数选候选时，说明这是筛选规则。只有完整、适用的背景预测表才能辅助判断分位；找不到时跳过，不自定通用高低界线。

将预测分辨率保留在结论中。15、20 或 23 aa 窗口支持的是相应尺度的候选，不能仅凭峰值指定一个残基为必需位点。单个低分区也可能通过折叠结构域、伙伴结合或 PTM 调节相分离，未检出不代表无作用。

区分实验必要性与充分性：删除或替换后的变化用于检验该背景下的贡献；孤立片段是否能形成浓相回答其独立能力。解释实验结果时结合表达量、稳定性、定位和伙伴结合等因素，不把这些改变造成的凝聚体现象直接当成相分离机制证明。

## 返回结果

先说明方法选择与实际覆盖范围：哪些方法选用、复用、排除、暂缓或受阻，各自依据是什么，留下什么问题。正式报告用方法适用性表，至少列出 PhaSeMotif 的 `run`／`reused`／`not_applicable`／`blocked` 状态和来源路径。简短任务可合并成几句，但不省略 PhaSeMotif 的去向。

返回候选区段时标注 `region_type`（`IDR_motif` 或 `folded_domain`）、原蛋白坐标、序列、长度、证据类型、工具／模型、原始分数或标签、阈值／筛选规则，以及候选优先级的依据。IDR 基序附 PhaSeMotif motif ID 和解释性质；折叠域附结构域注释、结构证据和缺失结果。附逐残基／窗口表与原始输出路径。定位候选或判断多来源重叠时，提供与 IDR、结构域和实际构建体对齐的序列坐标图，按 [区域图](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-region/references/region-interpretation.md#区域图) 区分区间、局部曲线与缺失响应。只查询少量已知区间或做坐标核验时可交表。

如用户需要后续验证，围绕候选提出缺失、边界截短或有针对性的替换，并说明各自检验的问题。需要预测这些改动的效应时转入突变分析，不默认展开全长扫描。工具不可用时保留原因，不把文档调用示例当作已完成的运行结果。
