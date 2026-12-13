# LLPhyScore

## 依据与倾向

Cai, Vernon, Forman-Kay (2022)，DOI：10.3390/biom12081131；[作者仓库](https://github.com/julie-forman-kay-lab/LLPhyScore)。

仓库整理了 565 条相分离正例序列，负例来自人类蛋白组和 PDB。方法使用 PDB 提取的物理统计建立序列嵌入，通过遗传算法和随机优化学习评分参数。它面向 IDR 驱动的相分离，考虑蛋白–水、疏水、氢键、π–π、电荷等特征，不归类为只靠 π–π 的工具。

## 安装与调用

按作者独立包说明安装 Python 依赖并解压，使用支持这些旧依赖及模型的独立环境：

```bash
git clone https://github.com/julie-forman-kay-lab/LLPhyScore.git
cd LLPhyScore
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
tar -xvf standalone_package/LLPhyScore-standalone-20220627.tar.gz -C standalone_package
cd standalone_package/LLPhyScore
python LLPhyScore_standalone.py -i /absolute/path/proteins.fasta -m human+PDB -s all -o /absolute/path/llphyscore.csv
```

模式为 `human+PDB`、`human` 或 `PDB`，表示负训练背景；默认 `human+PDB`。`-s` 可选 `raw`、`percentile`、`zscore`、`modified_zscore`、`all`，还可输出 `residue_level` 或 `top100_residue_sum`。模型模式与输出类型都写入报告。

## 结果与阈值

默认返回相对参考背景的百分位，不是 LLPS 概率。raw、Z-score 和百分位的数字不能共用界线。先核对百分位在当前实现中以 0–1 还是 0–100 表示，再换算。

commit `b4c77594bd9cdf49eeb243eebe21b79d56c516fb` 的仓库 `src/Predictor.py::get_percentile_ranking` 直接返回 SciPy `percentileofscore`，尺度为 **0–100**；`residue_level` 入口调用默认 `smooth_window=50`。独立压缩发行包需核对是否使用相同实现，再套用这项说明；不要重复平滑而不作记录。

例如，正确换算后的第 95 百分位表示高于约 95% 的参考分数，第 5 百分位表示处于较低端；两者不是通用阳性／阴性阈值。2022 年发表版 的工具比较采用“接受 PDB 背景约 2%”的规则。若复现该比较，按对应模型的 PDB 分布确定界线，不能取人类 P98 或把 raw 分数 0.98 作为替代。

作者 `data/cleaned/` 提供人类／PDB 分别配三套权重的 raw 参考 CSV，使用时选择与模型匹配的一套。论文 s001 附件的 Table S3 另含 20355 条人类记录、原始八特征总分与原标签；不把作者的背景标签改写成实验阴性。八特征总分的中位数约 −314、P95 约 37、P99 约 352.92；这些不是百分位。更多背景汇总见 [分布说明](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/score-distributions.md)。
