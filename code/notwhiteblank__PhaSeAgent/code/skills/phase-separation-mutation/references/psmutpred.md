# PSMutPred

## 依据与适用范围

Decoding Missense Variants by Incorporating Phase Separation via Machine Learning，Nature Communications，2024，DOI 10.1038/s41467-024-52580-3；[作者仓库与 README](https://github.com/Morvan98/PSMutPred)。

训练使用已知相分离效应的错义变体。IP 区分影响相分离的变体与随机生成的背景变体；背景不是逐一验证无效的突变。SP 区分增强与减弱。作者提供 LR、RF、SVR 的 IP 输出及 LR、RF 的 SP 输出；不要把用于临床解释的后续模型与这些相分离效应字段混淆。

公开 `predict_df` 入口依赖仓库的人类序列及特征资源，以 UniProt entry name 查找，例如 `EPS8_HUMAN`。它不是接收任意 FASTA 的通用接口。其他物种、不同异构体、缺失／组合突变不能直接套用这一调用。

## 安装与调用

复用环境前检查模型和 `data/` 资源是否齐全；新环境按作者定义创建，不自动重训：

```bash
git clone https://github.com/Morvan98/PSMutPred.git
cd PSMutPred
conda env create -f environment.yml
conda activate psmutpred
```

README 建议 Python 3.7。核对 `environment.yml` 中的实际环境名；运行时留在仓库根目录，因为源码含相对资源路径。

准备 TSV，必需列为 `wt_aa`、`mt_aa`、`position`，分别是单字母原残基、替换残基及从 1 开始的整数位置。额外变体 ID 在外部保留，用这三列与结果关联，不依赖行序。先逐条校验范围、`WT != Mut` 及原残基，并比对**完整 WT 序列**与仓库对应 entry 的序列。

在仓库根目录运行 Python：

```python
import pandas as pd
from model import predict_df

variants = pd.read_csv("/absolute/path/variants.tsv", sep="\t")
query = variants[["wt_aa", "mt_aa", "position"]].copy()
query["position"] = query["position"].astype(int)
result = predict_df(query, "EPS8_HUMAN")
result.to_csv("/absolute/path/psmutpred.tsv", sep="\t", index=False)
```

替换示例 entry 为经核对的目标 entry。源码也提供低层 `predict`，但仅传入另一条序列不代表其基因相关特征资源适用，不作为任意构建体的现成调用。

## 结果与阈值

| 字段 | 含义与判读 |
| --- | --- |
| `pred_ip_lr`、`pred_ip_rf`、`pred_ip_svr` | IP 原始分数；较高表示模型更支持有影响。SVR 不按校准概率解释 |
| `pred_sp_lr`、`pred_sp_rf` | SP 分类分数；靠近 1 偏向增强，靠近 0 偏向减弱。不能仅凭中间值断言无影响 |
| `pred_aw_ip_rf`、`pred_aw_ip_svr` | 源码增加的氨基酸替换背景加权 IP 版本；与原版分开记录 |
| `rank_ip_*`、`pred_aw_ip_*_rank` | 背景分位；分别核对对应的背景文件和版本，不当作有影响的概率 |
| `rank_sp_lr`、`rank_sp_rf` | 使用前核对实现；当前源码存在映射字段疑点，不能据此给出 SP 分位结论 |

上述字段可在作者 [model.py](https://github.com/Morvan98/PSMutPred/blob/main/model.py) 核对。当前 `rank_sp_*` 映射使用了 `pred_ip_*` 字段，而不是相应的 `pred_sp_*`。保留原始输出，默认使用原始 SP 分数；不悄悄修代码后仍称为作者原版结果。

**已核实的统一 IP 高低阈值：无。** 不把 IP 与 SP 都机械切为 0.5。SP 两端表示方向偏好；若以 0.5 作二分类界线，应明确只是所选分类规则，不代表已验证的效应显著性。IP 支持较弱或不确定时，SP 方向只能作条件性预测。

背景分布与模型版本分别保留。发表数据整理了 307 个已知影响变体；另一个 ClinVar／ESM1b 验证总体有 140321 条记录，原始分数汇总如下：

| 发表表字段 | P05 | 中位数 | P95 | P99 |
| --- | ---: | ---: | ---: | ---: |
| `score_ip_rf` | 0.0905 | 0.2431 | 0.4847 | 0.6347 |
| `score_ip_svr` | −0.0623 | 0.1376 | 0.6126 | 0.9179 |
| `score_sp_lr` | 0.0976 | 0.5686 | 0.8845 | 0.9448 |
| `score_sp_rf` | 0.1092 | 0.3553 | 0.6408 | 0.7411 |

这些是论文所用版本的已有分数，不是当前加权 `pred_aw_*` 模型的校准表，也不是随机无效变体总体。SVR 存在负分，进一步说明不能按 0–1 概率解释。较低 SP 分数是减弱方向偏好，不是低影响；IP 与 SP 的分位也不能互换。上表分位采用 linear 方法，仅作该总体的相对位置参考。

MOESM7 是后续 VUS 临床分类结果，不冒充完整 LLPS 效应预测背景。上述 SP rank 实现说明对应仓库 commit `1b6ce2f6f586cf037c040a6b2fb5efafd332974c`；其他版本先检查字段映射再使用。
