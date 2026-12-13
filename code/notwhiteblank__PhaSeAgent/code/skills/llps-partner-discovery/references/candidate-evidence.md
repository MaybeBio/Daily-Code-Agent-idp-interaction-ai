# 候选证据与选源

先明确关系问题，再选择能提名候选且可核查原始依据的来源。以下是选源和数据资格，不表示所有数据库或工具已经装配。

## 选择路线

| 路线 | 可选来源/分析 | 提名作用与核查重点 |
| --- | --- | --- |
| 目标互作 | IntAct、BioGRID、STRING 的原始证据及 A 的结合研究 | 区分直接接触、复合物关联、遗传/功能关联与预测；STRING 综合分不作为直接结合概率 |
| 目标邻近 | APEX/BioID/TurboID 研究及适用公开数据 | 确认 bait、标签、细胞、刺激和对照，提名空间/时间邻近候选 |
| 共纯化与定量蛋白组 | AP-MS、PRIDE/ProteomeXchange、原论文附件 | 核对实验对象、污染背景、鉴定/推断、重复和效应，区分原作者结果与本轮重算 |
| 凝聚体组成 | CD-CODE、适用 PhaSepDB 条目及具体凝聚体研究 | 从 A 的凝聚体关联追到成员与原文；同凝聚体是候选关系，不自动生成全部直接互作 |
| 目标相关分配 | 含 A 或 A 区段体系的 partitioning/富集实验 | 记录 scaffold 身份、其他组分、测量定义和构建体；PC、沉淀比、荧光比和质谱富集量分开 |
| 调控与扰动 | 原始 B 敲除/救援、修饰、浓度或活性干预研究 | 保留 B 对 A 的具体终点，B 不富集也可提名 regulator |
| 生物学背景 | UniProt、HPA、匹配细胞/条件的表达与定位研究 | 判断是否可能相遇与起作用；通用注释和 mRNA 是不同层次的背景 |
| 探索补充 | 条件相关蛋白集合、功能/网络邻域或有依据的序列扫描 | 说明候选宇宙、探索规则和盲点；预测提名不成为实验支持 |

## 从没有数据的起点推进

先检索 A 的凝聚体、互作及调控研究，找到代表性实验与可及附件，再比较哪些数据最接近用户条件。可取得匹配的定量表时优先利用；只有其他背景的数据时保留迁移条件。没有合格组学数据仍可用逐条原始研究和成员证据提名，不以等待全套数据阻塞研究。

有多套数据时，比较对象/构建体、物种、细胞、条件、对照、独立重复、原始/处理层级、可及性和大小，再决定本轮分析与独立核查的分工。保留相同来源的重复使用，避免将一个研究既作候选发现又声称独立复现。

## 候选合并与进入精细分析

先按物种和规范蛋白汇合，保留一对多映射、来源原名和每条观察。源数据只到基因或蛋白家族时，身份歧义先保留，不凭 canonical accession 消除证据分辨率。

`candidate_pool.tsv` 至少包含 candidate_id、target_id、species、gene_id/symbol、uniprot/isoform、mapping_status、candidate_origin、original_observation、inclusion_reason、source_ids。`candidate_origin` 区分数据库注释、外部已发表分析、本轮计算和探索预测；枚举可按宿主映射，含义需保留。

`context_screen.tsv` 覆盖全部候选，至少含 candidate_id、context_id、localization/expression/condition_evidence、context_status、decision、reason、source_ids。状态区分支持、冲突、未知和身份未决；筛选决定另列，不让未知自动成为排除。

进入精细分析的名单写明规则和容量。保留关系证据较强、机制不同、模型分歧或新颖但可检验的候选，比例随问题决定。未选入者标记背景排除、身份待核、复核容量截断或暂缓；“未计算”不能写成模型不支持。

## 来源入口

[IntAct](https://www.ebi.ac.uk/intact/)、[BioGRID](https://thebiogrid.org/)、[STRING](https://string-db.org/)、[PRIDE](https://www.ebi.ac.uk/pride/)、[CD-CODE](https://cd-code.org/)、[HPA](https://www.proteinatlas.org/)。运行时记录实际版本与访问结果；查询接口由对应操作 Skill 或实际文档提供。
