# PSAP

## 依据与方法

van Mierlo et al. (2021)，DOI：10.1016/j.celrep.2021.108705；[作者仓库](https://github.com/Guido497/phase-separation)。

采用人工整理的 **90 个人类 PPS 正例**与蛋白组背景，以序列特征训练随机森林；正例要求相分离相关的细胞和体外证据。特定机制或颗粒偏向尚未核实。该训练集定义来自发表版方法与 Table S1；不能把 notebook 的 216 个输出列误写成 216 个训练特征。

## 安装与调用

仓库区分重训与预训练预测；使用 [predict_using_pretrained_model](https://github.com/Guido497/phase-separation/tree/master/predict_using_pretrained_model)：

```bash
git clone https://github.com/Guido497/phase-separation.git
cd phase-separation/predict_using_pretrained_model
```

准备 `.fa` 格式输入，并让 notebook 能找到 `finalized_RF.sav` 与 `RF_original_input_data.pbz2`。打开 `4.Predict_new_sequences_using_pretrained_model.ipynb`，按作者说明从上到下执行，指定输入和输出路径。作者记录的依赖线索见下文，兼容性在运行时验证；不另造 CLI 或拿重训 notebook 替代固定模型预测。

以下接口按 commit `6e4ffed2b24cf9502ebbc46de1ce67d386abfc4e` 整理。notebook 元数据记录 Python 3.6.8；论文 p.14 列出 NumPy 1.18.0、pandas 0.23.4、Biopython 1.73、scikit-learn 0.22。运行还涉及 IUPred2A、SciPy、pickle5 等；这些是作者记录的兼容线索，不是完整环境锁，旧 pickle 模型不保证兼容最新版库。

## 结果与阈值

作者子目录说明，输出 CSV 含 **216 个预测列**，取这些预测列的平均得到最终 phase separation likelihood score。平均前确认列名，不能把 ID、长度或其他特征列一起平均。[作者输出说明](https://github.com/Guido497/phase-separation/tree/master/predict_using_pretrained_model)

高分表示较高模型支持。没有核实统一分类阈值，保留平均值和单列结果。发表版 Table S2 含 17817 条评分记录和 8 条重复 accession；与 Table S1 的 90 个正例 accession 没有交集，不能称为包含正例的完整蛋白组，也不能当作实验阴性集。按原始记录统计时，中位数为 0，P95 为 0.0075；这份表的尺度不支持机械套用 0.5，跨模型版本仍需核对。完整统计见 [分布说明](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/score-distributions.md)。

`RF_original_input_data.pbz2` 是输入 dataframe，不是预测分数表；它与此 Table S2 分开保存。
