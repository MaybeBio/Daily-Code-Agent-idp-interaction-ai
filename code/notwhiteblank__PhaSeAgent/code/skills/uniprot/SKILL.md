---
name: uniprot
description: 获取并核对 UniProt 蛋白身份、物种、异构体、FASTA、功能与 GO 信息，支持一批 accession 的共享取数与按需解析。
metadata:
  skill_level: operation
---

# UniProt 能力

围绕当前问题选择条目、序列或字段，使用现有独立适配器；不要求启动完整 run。
工具使用见 [tools.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/uniprot/references/tools.md)。辅助脚本随本 Skill 安装，不依赖总 Faculty 或 Python 包。

批量 accession 可经 UniProt stream API 共同取条目和 FASTA，核对返回集合和缺失项。
基因名和自由文本用 UniProt search，并带已知物种；检查候选的名称、物种、
reviewed 状态和用户上下文。无法消歧时保留候选，不能取第一条或默认人类。

同一原始条目复用为功能注释及 GO（解析脚本或按需读取 xrefs），不要
重复采集；用户只问局部字段时只解析相关信息。GO 保留 BP/MF/CC、证据代码、
来源和引用，原记录无 qualifier 则为 null，不自行补充。

记录规范 accession、taxon、实际序列及哈希、FASTA header 的 SV= 版本、原始输入
映射。异构体以自身序列为准；批量返回没有该序列时可用异构体 FASTA 端点定向
核实，不能静默使用 canonical。canonical 注释不能冒充异构体特异注释。

HTTP 错误是来源失败，不是空注释。缓存保留原采集日期，未知数据库版本明确说明。
区分 Swiss-Prot 与 TrEMBL；引用注明 UniProt 来源及日期，数据许可 CC BY 4.0。

## 展示注释结果

核查身份、FASTA、单条功能或 GO 注释时，用表或原始序列。研究问题涉及结构域、定位片段、变异或修饰位点的位置关系时，按经核对的序列绘制线性注释图。用原始 feature 的起止位置表示区间和位点，保留 accession、异构体、序列版本和证据。坐标不明或无法从 canonical 映射的注释在表中注明，不能画出推测边界。

批量取数若存在影响下游的身份歧义或未返回对象，可用计数条形图汇总成功、未决和失败，标注分母为请求对象数并附映射明细。GO 条目本身是注释，富集图需有独立分析及背景集合。
