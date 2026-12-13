# catGRANULE 2.0 ROBOT

## 依据与方法

Monti, Fiorentino et al. (2025)，DOI 10.1186/s13059-025-03497-7；[GitHub](https://github.com/tartaglialabIIT/catGRANULE2.0)、[算法文档](https://tools.tartaglialab.com/doc/catgranule2/documentation)、[操作教程](https://tools.tartaglialab.com/doc/catgranule2/tutorial)。

训练采用多数据库收集的人类 LLPS 相关蛋白；负例从人类蛋白组移除正例及其一阶互作蛋白后抽样。整体预测从序列、AlphaFold 结构和 RNA 结合相关特征出发，经 ElasticNet 选择后使用 MLP。官网另说明，区段曲线使用仅依赖序列物化特征的随机森林。应分别记录具体输出来自哪个模型。

## 安装与调用

[网页](https://tools.tartaglialab.com/catgranule2) 可输入 FASTA 或 PDB，提交后用任务链接取结果。保存整体分数、区段 txt 和图。仅做相分离预测时不启用 mutagenesis。

本地按仓库 README 创建独立 Python 环境、安装仓库依赖，再打开作者 notebook：

```bash
git clone https://github.com/tartaglialabIIT/catGRANULE2.0.git
cd catGRANULE2.0
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

以下接口按作者仓库 commit `11f69a43dc437da3d3bcb1c975cbb57a6c0cf2ec` 整理。在仓库根目录运行，保留 `src/ChemicalPhysicalScales_Py_dictionary` 和 `src/TRAINED_MODELS`。FASTA 接口为：

```python
from compute_profiles_and_predictions import compute_score_profile_fatsa_DF

result = compute_score_profile_fatsa_DF("/absolute/path/proteins.fasta")
result.to_json("catgranule2.json", orient="records", indent=2)
```

函数名原文拼为 `fatsa`，不要自行改成 `fasta`。返回 `Name`、`LLPS_Score`、`LLPS_Profile`；这个 FASTA 路线使用 `ONLY_PHYSCHEM/RandomForest/gridsearchCV_Object.pkl`，不能将其整体分数称为全特征 MLP 分数。曲线经过 21 点平滑、峰值归一化并乘以相应 RF 分数。

PDB 路线使用包含结构特征的全特征模型；输入是一个或多个 PDB 文件路径组成的字符串，不是目录。多个路径可用逗号分隔：

```python
from compute_profiles_and_predictions import compute_score_and_profile_from_pdb

result = compute_score_and_profile_from_pdb("/absolute/path/protein.pdb")
result.to_json("catgranule2_pdb.json", orient="records", indent=2)
```

返回 `FileName`、`LLPS_Score` 和 `LLPS_Profile`。结构与实际序列必须一致，AlphaFold 置信度相关特征也需正确；不能随意用缺少该语义的晶体结构占位。README 的 `training_catGRANULE2.py` 是重训入口，不作为预测调用。依赖与模型兼容性以实际运行结果为准。

## 结果与阈值

先核对入口：全特征整体模型是 MLP，当前本地 FASTA 路线是序列 RF；二者的整体分类分数通常越接近 1，模型支持越强。2025 年发表版 Fig.6A 和补充 Fig.S4D 将 **0.5** 画为 catGRANULE 2.0 的整蛋白分类参考线。它不是逐残基峰值或 mutation-score 阈值；恰好等于界线时保留边界状态，分类标签按所用实现核对，不推测未明示的比较符号。分数不是已校准的实际 LLPS 概率。

不能沿用 1.0 的零分基线。发表版 Table S3 包含 20200 个唯一 accession、`LLPS_score`、`training`、`test`、`known_LLPS`。全表与不属于训练／测试的 10817 条分别统计，见 [分布说明](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phase-separation-predict/references/score-distributions.md)。不能把含训练蛋白的全表称为独立测试；全长背景也不能校准任意切片。
