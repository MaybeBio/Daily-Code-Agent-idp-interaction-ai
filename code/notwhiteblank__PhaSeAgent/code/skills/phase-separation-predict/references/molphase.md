# MolPhase

## 依据与倾向

Liang et al. (2024)，DOI：10.1038/s44318-024-00090-9；[官网](https://molphase.sbs.ntu.edu.sg/)。

正例从 LLPSDB、PhaSePro、DrLLPS、PhaSepDB、CD-CODE 和文献中筛选能够发生 homotypic 相分离的构建体，包含 606 条去冗余序列；以 PDB 蛋白作负例背景。序列物化特征进入 XGBoost。其目标侧重自身相分离；π–π、无序和 PLD 的特征重要性不能自动解释为蛋白的真实主导机制。

## 安装与调用

网页无需安装，提交序列后可查看 `Prediction Score`，下载图及 Table。分开保存 IDR、Pi-Pi、LCR、PLD、FCR 等辅助曲线。官网还链接预计算蛋白组结果的 [PhaseHub](https://phasehub.sbs.ntu.edu.sg/)。

发表版方法说明在线输入为 **40–3000 aa** 的蛋白序列；当前页面提供序列文本框。不要据此假定支持多记录 FASTA。结果下载表结构以实际导出核对。已核材料未确认作者公开的完整本地推理包或 CLI；不以第三方抓取脚本替代作者实现。

## 结果与阈值

整体 Prediction Score 与 IDR 等特征分数是不同输出。分数较高表示 homotypic 模型支持较强；正文 p.9 **推荐 0.5 作为初始 cutoff**。这是 MolPhase 整体输出的推荐界线，不是 IDR 阈值、逐残基界线或经过实验证实的 LLPS 概率；原文未明确边界相等时的处理，保留边界值并核对所用服务实现。

可从作者预计算结果补整体分布，但需先确认是否完整蛋白组、是否只导出高分候选、物种和模型版本。没有核实匹配的完整评分表，跳过分位判读。
