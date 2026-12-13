---
name: phase-separation-predict
description: 根据蛋白质序列、膜拓扑和研究问题选择相分离预测工具，解释整蛋白或区段分数，并结合序列、结构或相互作用证据评估候选的潜在驱动因素。
metadata:
  skill_level: operation
---

# 相分离预测

液–液相分离（LLPS）是原本混合的体系分成浓相和稀相的过程，蛋白质、RNA 等分子在浓相中富集。是否发生相分离，既取决于分子本身，也取决于浓度、盐、温度和结合伙伴等条件。

本 skill 根据序列或结构预测蛋白质的相分离倾向，以及可能促进相分离的区段。预测分数用于筛选候选和提出实验假设，不能单独证明细胞中发生了 LLPS，也不能直接换算饱和浓度。

## 确定预测目标

根据用户的问题，确定需要预测的是整蛋白、某个区段，还是实际使用的实验构建体；同时区分自组装和伙伴依赖的相分离。用户没有限定时，先按整蛋白相分离倾向处理，并说明所选模型的预测目标。

关注蛋白单独形成液滴的能力时，选择自组装／homotypic／droplet-driver 模型；关注与 RNA 或其他蛋白共同形成凝聚体时，考虑伙伴依赖模型；定位候选区段时，使用区段标签或逐残基曲线。不要把凝聚体成员预测解释成自组装能力。

## 准备输入

核对物种、accession、异构体和序列来源。实验构建体使用实际序列，注明标签、linker、信号肽切除及其他改动。区段采用原蛋白坐标，从 1 开始、包含两端；保留区段坐标与输入记录 ID 的对应关系。

膜蛋白先确认拓扑，再按研究位置取序列：

- 关注胞内侧，取对应的连续胞质区段，例如受体胞质尾部。
- 关注胞外侧或细胞器腔内，取相应区段，并考虑成熟链、糖基化和二硫键对模型适用性的影响。
- 跨膜螺旋通常不适合直接输入常规水相 LLPS 预测器，标记为超出适用范围。
- 关注膜表面的凝聚体，分析对应侧的区段，并结合膜锚定及伙伴信息解释结果。

不要把跨膜段隔开的多个环直接拼成一条天然序列。需要时分别预测连续区段；只有实验构建体确实如此拼接，才按人工序列处理。也不要因为蛋白含跨膜区段就排除其相分离可能性。

全长与切片分别保留结果。对整蛋白训练的模型，切片预测注明外推限制；不能自动沿用全长阈值或全长蛋白组分位数。IDR、低复杂度和类朊病毒组成可用于解释结果，不能单独作为 LLPS 判据；缺少长 IDR 时仍可考虑结构特征模型。

## 选择工具

按预测目标、输入类型和可用环境选择工具。先读所选工具的使用说明，确认其训练标签和适用范围。需要交叉预测时，选择方法或训练目标不同的工具；PhaSePred 已使用 PScore、catGRANULE 等作为特征，这些输出不能当作独立证据计数。

表中“—”表示尚未核实明确倾向。安装、调用、输出字段和阈值均放在各工具的 reference 中。

| 工具 | 训练数据／建模依据 | 方法 | 倾向 | 使用说明 |
| --- | --- | --- | --- | --- |
| PScore | PDB 中的平面 π 接触统计，结合已知相分离序列优化评分 | 接触倾向预测＋加权评分 | 长程平面 π–π 接触；不只限于芳香环堆叠 | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/pscore.md) |
| catGRANULE 1.0 | 酵母 granule／foci-forming 蛋白与蛋白组背景 | 物化特征线性评分，Monte Carlo 优化系数 | 颗粒形成；RNA 结合、无序和 RG／FG 模式 | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/catgranule-1.md) |
| catGRANULE 2.0 ROBOT | 多数据库的人类 LLPS 相关蛋白；去除已知正例及其互作蛋白后抽取负例 | 整蛋白：ElasticNet 选特征＋MLP；区段曲线：序列特征随机森林 | — | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/catgranule-2.md) |
| FuzDrop | 已报道 droplet-driver／client 蛋白及促进液滴的区段，配合蛋白组背景 | 无序结合特征＋二元逻辑回归评分 | 无序结合和液滴状态；区分整体 driver 与局部 DPR | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/fuzdrop.md) |
| DeePhase | LLPSDB 单一天然蛋白体系与 PDB 结构蛋白；Swiss-Prot 用于 word2vec 预训练 | 工程特征＋word2vec，随机森林模型组合 | homotypic／自身相分离 | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/deephase.md) |
| PSPredictor | LLPSDB 相分离序列与 PDB 单结构域折叠蛋白背景 | evolutionary word2vec＋GBDT | — | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/pspredictor.md) |
| PSAP | 人工整理的已知人类 PPS 蛋白与人类蛋白组背景 | 序列特征＋随机森林 | — | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/psap.md) |
| PhaSePred | PhaSepDB、LLPSDB、PhaSePro 的实验标签，分别整理 PS-Self／PS-Part | 多特征 XGBoost 集成 | SaPS：自组装；PdPS：伙伴依赖 | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/phasepred.md) |
| LLPhyScore | 人工整理的相分离序列；负例分别来自人类蛋白组、PDB 或二者 | PDB 物理特征嵌入；遗传算法／随机优化学习可解释评分 | IDR 驱动、多种物理相互作用；并非只看 π–π | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/llphyscore.md) |
| PSPer | FUS-like 蛋白的结构域组织规则，以蛋白组序列作背景 | HMM-like 概率模型 | 类朊病毒 RNA 结合蛋白、FUS-like 架构 | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/psper.md) |
| ParSe v2 | 相分离 IDR、其他无序区段与折叠蛋白的序列／物理性质集合 | 聚合物尺度与物化特征分类，滑动窗口 | IDR 驱动的相分离区段 | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/parse.md) |
| PSPire | LLPSDB、PhaSePro、PhaSepDB、DrLLPS 标签及结构信息 | 残基／结构特征＋XGBoost | 补充识别无 IDR 蛋白；考虑结构表面特征 | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/pspire.md) |
| MolPhase | 多个 LLPS 数据库及人工文献筛选的 homotypic 相分离构建体；PDB 背景 | 物化序列特征＋XGBoost | homotypic／自身相分离 | [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/molphase.md) |

预测可结合序列或结构注释解释候选驱动线索。需要分析突变效应或定位关键区段时，可分别选用 `phase-separation-mutation` 或 `phase-separation-region`。PLAAC、IUPred、SEG 可作辅助特征。区分 DeePhase 与图像模型 DeepPhase。

## 执行预测

- **推荐环境池与工具完整性检查**：本地运行 PhaSePred 统一通过 `bash(..., env="llps-cpu")` 执行（官方环境池已集成 `PScore`、`ESpritz`、`PLAAC`、`SEG`、`DeepCoil` 等特征依赖及数据路径）；开跑前可运行 `phasepred check-tools --strict` 确认就绪，禁止自建临时 `uv`/Python 环境或扫描宿主旧 Conda 目录。
- **同物种全特征双轴输出**：当输入为已核实的人类 canonical 全长序列时，优先评估人源 10 特征模式（`hSaPS` 自组装与 `hPdPS` 伙伴依赖双轴并列输出，保存连续原始得分，不因缺少长 IDR 而将某轴得分抹为 `NA`）；异构体、截短构建体或非人类蛋白使用对应的 8 特征序列模式（`SaPS` / `PdPS`）并注明适用范围。
- **野生型 vs 突变体 FASTA ID**：PhaSePred CLI 特征字典以 FASTA ID/accession 为键；对比同一蛋白的 WT 与突变体（如 `P35637` WT vs `P525L`）时，使用唯一 FASTA ID（如 `>P35637_WT` 与 `>P35637_P525L`），避免互相覆盖，无需绕开 CLI 重写调用层。
- **DeepCoil 全 0 说明**：PhaSePred 中 `DeepCoil` 为二值化特征（`1.0 if max(raw_cc) >= 0.82 else 0.0`）。对不含 coiled-coil 结构域的蛋白（如 FUS `P35637`），逐残基概率接近 0（`0.000`）且 `DeepCoil = 0.0` 属正常生物学结果，并非工具失效。

PhaSePred 先查已有结果，再计算。`run_batch.py` 默认先查本地 2022-02-11 网站存档
（`PhaSePred/data/raw/external/phasepred_web/`）：序列与 accession 一致且所选模式全覆盖时，
直接采用存档分数和 rnk，不启动特征或模型；未覆盖的 accession 才进入本地批量评分。
需要联网补充时加 `--lookup-web`；要看查表明细或单独产出缺失 FASTA 时再用
`scripts/phasepred_lookup.py`。结果里的 `source` 区分 `archive-lookup`、`web-api` 和
`local-model`，不要把查表结果写成模型推理。

```bash
python <skill>/scripts/run_batch.py \
  --fasta proteins.fasta --modes SaPS,PdPS \
  --out results/phasepred --cache cache/phasepred
```

（`--resources` 默认自动读取 `$PHASEAGENT_CONDENSATE_RESOURCES` 或内置 `resources/execution/condensate-tools.json`。）

需要单独查看查表覆盖时，可先运行：

```bash
python3 <skill>/scripts/phasepred_lookup.py --fasta proteins.fasta \
  --out results/phasepred_lookup.tsv --missing-fasta results/phasepred_missing.fasta \
  --cache cache/phasepred
```

覆盖不全时，`run_batch.py` 只对未覆盖序列计算共享特征，再对所选模式评分。缺失特征保留缺失状态，
不临时回填 CSV、插补或修改模型。工具故障返回具体依赖和日志；安装、版本兼容与特征实现修复在工具维护任务中完成。

优先复用已有环境，按工具 reference 调用固定模型。PhaSePred 的现有环境与随 skill 脚本见 [执行入口](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/tools.md)；hSaPS／hPdPS 的人类 canonical 序列资格按 [PhaSePred 使用说明](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/phasepred.md)核对。不要自动重训模型。

批量输入保证 FASTA ID 唯一。完成后按 ID 核对输入与输出，保留被跳过、失败或缺特征的记录，不能靠行序映射，也不能只取第一行。逐残基输出映射回原蛋白坐标。

批量预测的计算预算决定批次大小与顺序。按完整合格输入清单续批，保留可复用缓存及逐对象的完成、待算、缺特征和不适用状态。评分前不得自行用名额删去已合格候选。遇到明确的总预算或真实资源限制时，交付部分覆盖和恢复入口，分数比较注明实际已评分范围。

保存输入、实际参数、工具与模型版本、原始输出及 stderr。复用缓存时核对序列、模式、参数和模型／查表版本。文档给出调用示例不代表环境已安装；工具无法运行时，说明缺少哪项依赖或资料，继续完成可执行的部分。

记录结果来自本轮模型推理、同输入同版本的既有预测，还是网站存档查表。
用户要求实际计算时调用模型，匹配的特征缓存可以加速推理；仅查到官网分数
不能写作已运行模型。允许复用预测结果的任务可按缓存资格复用，不为增加
执行记录重复计算。模型修复或重训属于维护工作，不因某个候选分数低就改模型。

## 解释分数

从对应 reference 确认输出是分类分数、Z-score、百分位，还是区段标签，再判断高低。

- 有作者阈值时，注明来源、模式与比较符号，报告是否达到该界线。低于界线表示模型支持较弱，不作为实验阴性。
- 没有可靠阈值时，保留连续值和相对排序，不凭分数范围默认使用 0.5。
- 有完整背景预测表时，可补充该分数所处的分位。官方分类界线和经验分位分别解释；仅含筛选后候选的表不能代表总体分布。已有数据见 [分数分布参考](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/score-distributions.md)，找不到完整表就跳过。
- 仅在同一工具、版本、模式和输出类型内比较原始分数，不直接平均不同工具的分数。

区分整体倾向与局部峰值、自组装与伙伴依赖、液滴形成与聚集输出。结合工具倾向、缺失特征和序列外推范围解释分歧；高分不确定具体驱动机制，低分也不排除模型适用范围之外的相分离。

## 评估潜在驱动因素

为候选提名或综合判读时，按 [驱动线索评估](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/driver-evidence.md) 结合具体区段、结构域、相互作用伙伴或相关条件，找出能支撑驱动假设的观察。先复用已有注释和文献，再按缺项选取所需分析。IDR、残基组成和模型特征按实际支持的范围解释。只查询现有分数时可直接返回对应结果。

## 返回结果

交付每个蛋白／区段的原始分数、判读和依据，注明工具、模式、版本、坐标，以及影响结果的缺特征或适用限制。结论对应用户最初的预测目标，并附原始输出路径。

评估了驱动因素时，按对象交付线索、证据来源、适用条件和复核状态，与模型分数一同供下游使用。

整批打分默认在结果表之外提供一张分布图，便于判断分数的集中范围、离散程度和高分尾部。用户关心候选次序时，用同一模式下的排序点图标明重点对象。单个蛋白只有少量整体分数时用表即可。需要对照背景、比较分组或展示局部曲线时，按 [分数图的选择](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/score-distributions.md#分数图的选择) 使用实际数据。

资料不足时说明尚不能判读的字段及其影响。工具说明已包含执行所需的已核实规则；没有明确阈值或可用接口时保留限制，不要求读取论文或本地资料目录。
