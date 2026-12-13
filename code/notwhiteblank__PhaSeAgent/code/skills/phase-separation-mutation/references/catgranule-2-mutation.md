# catGRANULE 2.0 突变分析

## 依据与适用范围

[作者算法说明](https://tools.tartaglialab.com/doc/catgranule2/documentation)、[操作教程](https://tools.tartaglialab.com/doc/catgranule2/tutorial)、[作者仓库](https://github.com/tartaglialabIIT/catGRANULE2.0)。

整蛋白模型使用 ElasticNet 选特征和 MLP；局部曲线与突变模块使用仅依赖序列物化特征的 RF，并比较 WT 与突变体的曲线。作者用已知效应突变和 TDP-43 扫描数据评估模块；不能把 RF 写成直接由增强／减弱标签训练的突变分类器。TDP-43 毒性扫描也不能逐点等同于相分离实验测量。

## 安装与调用

使用独立环境安装作者依赖：

```bash
git clone https://github.com/tartaglialabIIT/catGRANULE2.0.git
cd catGRANULE2.0
git checkout 11f69a43dc437da3d3bcb1c975cbb57a6c0cf2ec
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

保留仓库的 `src/ChemicalPhysicalScales_Py_dictionary` 和 `src/TRAINED_MODELS`；序列接口使用 `ONLY_PHYSCHEM/RandomForest/gridsearchCV_Object.pkl`，不需要重训。以下函数在仓库根目录导入。

[网页](https://tools.tartaglialab.com/catgranule2) 提交单蛋白序列时选择 `Perform mutagenesis analysis`。保存任务链接、WT 曲线、突变矩阵／曲线及结果页说明。运行前确认扫描是否覆盖所需替换；指定变体比较只提取对应变体，不用默认扫描范围代替用户请求。

接口与公式按上述 commit 的 `trialNotebook.ipynb` 及根目录推理函数整理。在仓库根目录调用，WT FASTA 只含一条记录，Mut FASTA 含指定替换后的序列；下面按 notebook 的原生定义计算同长度变体的 mutation score：

```python
import numpy as np
from compute_profiles_and_predictions import (
    compute_score_and_profile_from_fasta_file,
    compute_score_profile_fatsa_DF,
)

wt_profiles, wt_scores = compute_score_and_profile_from_fasta_file("/absolute/path/wt.fasta")
if len(wt_profiles) != 1:
    raise ValueError("WT FASTA must contain one record")
wt = np.asarray(wt_profiles[0], dtype=float)
denominator = float(np.mean(wt))
if not np.isfinite(denominator) or denominator <= 0:
    raise ValueError("WT profile mean must be finite and positive")

result = compute_score_profile_fatsa_DF("/absolute/path/mutants.fasta")

def mutation_score(profile):
    mut = np.asarray(profile, dtype=float)
    if mut.shape != wt.shape or not np.all(np.isfinite(mut)):
        raise ValueError("Mutation profile must match WT positions and be finite")
    return float(np.sum(mut - wt) / denominator)

result["mutation_score"] = result["LLPS_Profile"].map(mutation_score)
result.to_json("mutations.json", orient="records", indent=2)
```

函数名 `compute_score_profile_fatsa_DF` 按作者源码原样拼写。`LLPS_Score` 来自仅序列物化特征的 RF，不是整蛋白全特征 MLP。该路线的曲线已经平滑并按对应 RF 分数缩放，比较时保持相同处理；不再自行进行第二次归一化。缺失／插入使曲线不再同长度时，不直接使用这个逐位置相减公式。

## 结果与阈值

局部曲线按 23 aa 窗口解释，不能把曲线峰值当成单残基实验证据。保留作者原生 mutation score 与其符号定义；它与整蛋白 MLP 分数的差值不是同一指标。

作者 notebook 的公式是 `sum(profile_mut − profile_wt) / mean(profile_wt)`。它不是均值差，也不是除以 WT 曲线总和；不保证落在 −1 到 1，不能跨不同长度直接比较。WT 曲线均值为正时，正值表示突变曲线总评分增加，负值表示降低；这是模型倾向变化，不是实验效应量。

公式同时见 2025 年发表版方法部分。在线服务另记任务版本，不能假定与固定本地实现始终相同。

没有验证过的统一“差值多大算有效”阈值。需要相对排序时，只比较同版本、同范围、同一评分定义的变体。少量设计变体或已筛选实验案例不能用于估计全体突变的背景分布。

来源：Monti, Fiorentino et al., 2025，Genome Biology，DOI 10.1186/s13059-025-03497-7。
