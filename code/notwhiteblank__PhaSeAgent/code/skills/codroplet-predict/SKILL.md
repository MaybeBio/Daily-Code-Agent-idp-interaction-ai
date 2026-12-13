---
name: codroplet-predict
description: 使用作者 CoDropleT 固定版本与 AlphaFold2 表示预测指定蛋白对的共同凝聚倾向，核对特征、权重、配对覆盖和近似逐位置输出。适用于共同凝聚候选分析，不直接预测结合亲和力或 client 招募方向。
metadata:
  skill_level: operation
---

# CoDropleT 共同凝聚预测

准备与作者模型匹配的 AlphaFold2 表示，对指定蛋白对运行 CoDropleT，交付原始分数、近似逐残基 profile 和适用范围。它回答共同凝聚模型问题，不直接预测结合亲和力或 client 招募方向。

## 1. 确定模型范围与配对输入

核对实际序列、物种、异构体/构建体及序列校验值，建立 pair_id 到两条输入的映射。读取 [作者实现、输入输出与调用](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/codroplet-predict/references/author-notebooks.md)，了解训练依据和本次实现限制，再决定是否用于候选重排。

作者研究以自然人类凝聚体的 CD-CODE 记录构造成对标签，并限制训练序列长度。它不是用每对纯化蛋白的直接结合标签训练，也未显式建模本次细胞刺激、RNA 和浓度；这些背景仍需独立核查。超出范围的物种、长度或构建体明确标记外推，不为通过输入而静默截短。

指定 A 对候选 B 时按需求生成 pair 表，可加入有依据的自配对/已测对照。只需 A–B 时无需计算全部 B–B；输入第一/第二侧保留约定，不用对称假设合并未经核对的输出。

## 2. 准备并审查 AlphaFold2 表示

在 PhaSeAgent 中统一通过 `bash(..., env="llps-gpu")` 执行（底座自动注入 `PHASEAGENT_CONDENSATE_RESOURCES` 指向内置 `condensate-tools.json`）；使用
[批量执行入口](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/codroplet-predict/references/batch-execution.md)衔接 MSA、表示生成与 GPU 配对；由入口处理缓存、
超时和恢复。输入就绪后一次提交作业，使用宿主完成通知取得结果。资源或权限故障交回具体缺项，
不在研究运行中安装替代软件、改写比对算法或更换数据库。需要开发新方法时另立工具开发任务。

已有表示先核对生成序列、模型设置和版本，匹配者复用；否则按作者修改版 ColabFold 入口生成。坐标 PDB/mmCIF 不能替代表示，WT/Mut、截短和异构体需匹配各自真实输入。

使用 `llps-gpu` 环境时，`run_batch.py` 会自动读取其中的已训练 checkpoint 与 AF2 `model_3_ptm`
权重。需要本地生成表示或调用共享环境时，按 [本地生成与配对入口](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/codroplet-predict/references/author-notebooks.md#本地生成与配对入口)
使用随 Skill 提供的脚本。权重可共享；表示对应实际输入序列和生成设置，不能用示例数组替代。

逐蛋白核对 single、pair、structure 三类数组、长度/通道、文件唯一性与来源。同一个 protein ID 在整张表中只能代表一个输入和一套表示；不同序列或生成配置使用不同标识。不能让作者代码从多个不一致表示中任取第一个。

创建与源码字段一致的 CSV，保留本次序列与表示审计表。没有权重、表示或兼容环境时交付输入审计与缺项，不生成示意预测。

## 3. 运行指定配对并检查是否漏项

按 reference 的固定版本调用，显式使用实际训练权重，保存模型/表示版本、参数、运行目录和诊断信息。先小批次确认输入和输出对应，再批量推进；复用表示但不覆盖已有结果。

核对原始输入 raw_id 与输出 ID 的集合，而非只检查进程成功。缺表示的蛋白会造成配对被过滤，作者数据生成器还可能按 batch size 截断末尾不足一批的记录；推荐推断 batch size 为 1，并对全部预期配对逐条核对状态。

CLI 入口在所述版本存在参数传递问题，使用 reference 中已核对的 `main(args)` 方式或作者 notebook，不把失败归因于科学结果。输入/依赖问题只阻塞相应配对，已完成结果保留并可交给下游。

## 4. 提取成对分数和近似 profile

输出分数按 raw_id 关联回 pair_id，不能按文件行序猜配对。代码内部仍沿用 solubility 名称，交付时说明实际 checkpoint 与共同凝聚任务，不能据名称改称溶解度测量。

profile 在该实现中去除 padding 后按第一条、第二条序列拼接；用真实长度拆分并核对总长，再映射到原构建体。它是未经 sigmoid 的作者近似逐位置输出，不能当作残基概率、严格可加贡献、接触图、必要位点或精确相互作用能。

## 5. 判读并交付

保留连续分数、作者阈值用途与本次筛选规则。用于候选内排序时说明模型版本、实际候选集合及外推；原论文某分析采用的 cutoff 不自动成为所有细胞条件的 partner 判定界线。

交付 `codroplet_scores.tsv`：pair_id/raw_id、两侧序列与表示引用、checkpoint/code_ref、原生分数、适用性、prediction_status、profile_refs、raw_artifact、within_run_rank/selection_rule 和 limitations。另交全部预期配对的成功、缺失、失败和截断核查。

与 CD-CODE 成员等证据合并时考虑其训练来源相关性，不把数据库提名和模型分数当作完全独立实验证据。高分仍需背景和关系核查，不能直接称为 B 被 A 招募或已验证直接结合。

一对蛋白的全局分数通常用简短表格。对同配置的候选批次，按[分数与 profile 分析图](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/codroplet-predict/references/author-notebooks.md#分数与-profile-分析图)展示排序或分布。需要定位模型线索时，再展示实际逐位置 profile。每张图保留配对映射、模型版本和缺失范围。
