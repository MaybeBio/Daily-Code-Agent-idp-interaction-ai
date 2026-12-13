# PScore

## 适用范围

PScore 从 PDB 结构中的平面 π 接触统计建立序列评分，再用已知相分离序列优化。它侧重长程平面 π–π 接触，涉及主链和非芳香族侧链，不能简化为芳香族残基含量。主要验证对象是天然全长序列，任意切片属于外推。

## 安装与调用

从[作者仓库](https://github.com/haocai1992/PScore-online)的离线下载入口取得 Source code 2。需要 Python、NumPy 和完整的 `DBS/` 目录；在含该目录的位置运行：

```bash
python elife_phase_separation_predictor.py /absolute/path/proteins.fasta -output /absolute/path/pscore.txt
```

`-residue_scores` 输出逐残基分数，`-score_components` 输出分量。按 FASTA ID 核对输出覆盖，保留被长度或残基检查跳过的记录。原文评估使用 ≥140 aa 的序列；短序列是否接受及如何处理，取决于安装版本，不能从“命令成功”推断其已获同等验证。

## 结果与阈值

整体输出形如 `PScore: <value> >ID`。分数越高，模型支持越强；它不是 0–1 概率。

| 整体分数 | 判读 |
| --- | --- |
| ≥4 | 作者使用的强预测参考线 |
| <1 | 作者在无序蛋白比较中使用的低分组 |
| 1–4 之间 | 保留连续值；没有校准的“中等概率”定义 |

逐残基峰值不套整体阈值。低分表示该模型支持弱，不能证明不发生相分离。在 ≥4 的参考线上，原研究的人类背景约 5.1%、PDB 背景约 0.1% 通过，32 条自足相分离测试序列中检出 26 条；这些比例只对应原评估集合。

人类网站存档的 P05／中位数／P95／P99 分别约为 −0.9700／0.8500／4.0200／6.2600，统计中排除缺分记录。其他物种与完整口径见 [分数分布](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/score-distributions.md)。全长背景不直接用于切片校准。

来源：Vernon et al., 2018，DOI 10.7554/eLife.31486；阈值与评估依据为正文及附录。
