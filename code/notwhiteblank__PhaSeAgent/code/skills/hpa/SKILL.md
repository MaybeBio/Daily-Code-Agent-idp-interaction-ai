---
name: hpa
description: 查询人类蛋白在 Human Protein Atlas 的亚细胞定位、可靠性和实验背景，区分实验定位与预测定位及 gene-level 适用范围。
metadata:
  skill_level: operation
---

# HPA 能力

仅对已核实的人类对象使用。非人类说明不适用；custom 序列需要可靠身份，
不能静默映射人类同源蛋白。HPA 信息可为文献解释提供背景，不能单独证明相分离。

独立 HTTP 与解析脚本见 [tools.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/hpa/references/tools.md)。
按需求获取 JSON/XML 和解析字段，批量时共享来源级采集，
不为每个对象启动完整分析。

Ensembl ID 随 HPA 版本可能变化，经当前 HPA 搜索候选精确核对 Gene 字段和
UniProt 身份；不可直接把模糊候选第一条当作目标。Unknown gene 时重新核实 ID。
JSON 使用纯 ENSG 标识；XML 按需提供定位明细、图像、预测定位与版本。

报告分开陈述 ICC/IF 实验定位和 in silico 预测，保留 reliability、细胞系与
抗体信息（实际来源提供时）。HPA 是 gene-level 数据，不能写成异构体特异结果。
失败、无注释和未读取 XML 分别记录。注明 Human Protein Atlas 来源、日期及
可得版本；数据许可 CC BY-SA。

用于研究背景筛查时，先说明所问的物种、细胞/组织和处理条件。组织特异性、
实际表达量、细胞类型表达、亚细胞定位和双方共定位分开；“Low tissue specificity”
不表示具体细胞中高表达或与另一蛋白共同表达，稳态定位也不直接证明应激态分布。
按来源实际提供的范围保留表达数值/单位、检测或定性证据。

查询成功但粒度不足时，明确本轮实际提取了什么、仍缺什么；继续核对正式可用字段、
匹配表达图谱或原始文献，必要时向协调者请求 transcriptomics / single-cell 补查。
不默认重分析原始测序，也不把当前接口字段有限写成 HPA 本身没有该数据。
定位无明显冲突只支持该背景判断；来源未知不填成支持或排除。

## 展示定位与表达

- 核查少数蛋白的定位时，用表列出定位、证据类型、可靠性和实际背景。需要比较一组蛋白的区室覆盖时，可用蛋白 × 区室的分类矩阵，区分实验、预测和未知，保留背景与可靠性。跨来源共同标注某区室只作为背景线索。
- 需要比较组织表达时，可用 XML `tissue_rna` 的实际组织与 nTPM 做排序点图。多蛋白且数据集和单位一致时可用热图。只有 JSON 特异性/分布分类时用分类表。IHC 的 `tissue_protein` 等级按类别展示，按来源实际提供的未知和未检出分别记录。基于汇总值的图注明统计层级。
- 定位形态确实关系到判断时，可引用已核对的 HPA 原始 ICC/IF 图像。使用 `subcellular_detail` 提供的 `image_url` 前确认图像与对象、抗体及实验背景相符，注明来源。只有链接或定性说明时照实提供，图像本身不增加定量结论。
