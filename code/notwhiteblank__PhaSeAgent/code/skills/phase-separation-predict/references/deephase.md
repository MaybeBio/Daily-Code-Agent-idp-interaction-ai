# DeePhase

## 依据与目标

Saar et al. (2021)，DOI：10.1073/pnas.2019053118；[作者仓库](https://github.com/kadiliissaar/DeePhase)、[网页](https://deephase.ch.cam.ac.uk/)。

目标是 homotypic LLPS。LLPSDB 数据筛选单一天然蛋白体系；PDB 提供结构蛋白背景，Swiss-Prot 用于 word2vec 预训练。工程特征和 word2vec 各自进入随机森林模型，最终组合评分。论文整理 LLPS+、LLPS−、PDB* 类别，不能把每个低倾向类别都当成所有条件下的实验阴性。

## 安装与调用

作者提供 notebook 而非已核实的统一 CLI：

```bash
git clone https://github.com/kadiliissaar/DeePhase.git
cd DeePhase/__PREDICT
```

使用 `predict_deephase_score_from_sequence.ipynb`，保留相邻 `tools/` 目录的模型、词嵌入及特征计算资源。[源代码](https://raw.githubusercontent.com/kadiliissaar/DeePhase/main/__PREDICT/deephase_utils.py) 可确认依赖 NumPy、pandas、scikit-learn、Biopython、gensim，并调用 `tools/iupred2a.py` 等资源。作者未提供已核实的完整环境锁；按 commit `4c4f5f9dbdf7824388705f4eb140be9e85bc8fb9` 准备环境，不默认旧模型兼容最新版依赖。

下例按作者 notebook 的单序列方式调用；从 `__PREDICT` 目录运行，以满足相对路径：

```python
import pandas as pd
from deephase_utils import DeePhase

sequence = "MASSGSSYGG"  # 输入示意；实际换成待分析的完整序列。
print(DeePhase(pd.DataFrame({"sequence_final": [sequence]})))
```

示意短序列不作为阳性示例或受支持长度的证明。当前函数末尾使用 `.item()`，因此不能把多行 DataFrame 直接当作批量接口；批量需逐条调用并保留 ID。[作者 notebook](https://raw.githubusercontent.com/kadiliissaar/DeePhase/main/__PREDICT/predict_deephase_score_from_sequence.ipynb)

## 结果与阈值

输出是 `DeePhase score: ...`。发表版方法部分 定义每个多类别模型的分数为 `P(LLPS+) + 0.5 × P(LLPS−)`，最终再组合工程特征和嵌入模型。不能描述成简单二元概率。值越高表示自组装倾向越强；没有核实统一的高／低分类界线，保留连续值。

源码里 IDR 的 0.5 和上述类别权重的 0.5 都有各自用途，不拿来当整体 LLPS 界线。其他论文在横向比较中采用 0.5，不等于本工具作者发布了通用校准规则。没有可用的完整背景分布，跳过分位判读。

DeepPhase（Yu et al.，免疫荧光图像模型）是另一个工具，PhaSePred 的 `DeepPhase` 特征不来自本工具。
