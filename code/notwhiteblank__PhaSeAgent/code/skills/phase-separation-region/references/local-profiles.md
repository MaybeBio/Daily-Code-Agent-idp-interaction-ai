# 局部相分离倾向曲线

局部评分用于提出候选边界，不能直接回答删除效应或实验必需性。按所选工具读取本页对应部分，保存原生曲线、窗口定义和输入坐标。

## catGRANULE 2.0

使用[网页](https://tools.tartaglialab.com/catgranule2)提交 FASTA，保存区段文本和图；仅要局部曲线时不启用全突变扫描。本地接口按 commit `11f69a43dc437da3d3bcb1c975cbb57a6c0cf2ec`：

```bash
git clone https://github.com/tartaglialabIIT/catGRANULE2.0.git
cd catGRANULE2.0
git checkout 11f69a43dc437da3d3bcb1c975cbb57a6c0cf2ec
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

保留 `src/ChemicalPhysicalScales_Py_dictionary` 和 `src/TRAINED_MODELS`，从仓库根目录调用：

```python
from compute_profiles_and_predictions import compute_score_profile_fatsa_DF

result = compute_score_profile_fatsa_DF("/absolute/path/proteins.fasta")
result.to_json("catgranule2_profiles.json", orient="records", indent=2)
```

原函数名拼作 `fatsa`。返回 `Name`、`LLPS_Score` 和 `LLPS_Profile`；此序列入口使用 RF，不是全特征 MLP。局部计算窗口为 23 aa，曲线另经 21 点平滑、峰值归一化并按 RF 整体分数缩放。不要再次归一化后仍称原生曲线。

局部曲线没有核实的统一区域阳性阈值。发表版整蛋白图中的 0.5 参考线不适用于局部峰；报告同曲线峰值、连续范围和筛选规则，不把窗口峰指定为单残基必需性。

来源：Monti, Fiorentino et al., 2025，DOI 10.1186/s13059-025-03497-7；作者仓库推理函数。

## FuzDrop

[官网](https://fuzdrop.bio.unipd.it/)每次接受一条序列，前端要求至少 45 aa，可用 FASTA／纯序列或单个 UniProt accession，只接受标准氨基酸。保存整体 `pLLPS`、逐残基 `pDP`、作者 DPR 区间及 TSV；尚未确认作者独立 CLI。

| 来源版本 | DPR 规则 |
| --- | --- |
| 2022 服务器论文 Table 1 | 连续 ≥10 aa 满足 `pDP ≥0.60` |
| 2026-10-15 前端教程 | 连续 ≥5 aa 满足 `pDP ≥0.60` |

早期 ≥25 aa 是另一统计口径。按任务版本保留规则；前端文字不能单独证明后台实现一致。整体 driver 使用 `pLLPS ≥0.60`，低整体分数但含 DPR 的蛋白仍可能依赖伙伴。aggregation hot-spots 的 `Sbind ≥2.2` 且连续 ≥5 aa 是聚集相关输出，不混作 DPR。

高 `pDP` 表示局部 droplet-promoting 倾向，不能单独证明区段是招募基序或孤立片段足以相分离。

来源：Hardenberg et al., 2020，DOI 10.1073/pnas.2007670117；Hatos et al., 2022，DOI 10.1093/nar/gkac386；前端教程。

## ParSe v2

使用[单序列页](https://stevewhitten.github.io/Parse_v2_web/)输入纯序列，25–10000 aa、20 种常见残基，不带 FASTA 标题；批量使用[FASTA 页](https://stevewhitten.github.io/Parse_v2_FASTA/)。下载 residue 和 region CSV。未核实正式本地 CLI，不使用推测命令。

P 为可能促进相分离的无序窗口，D 为其他无序窗口，F 为折叠倾向窗口。对已标为 P 的窗口，distance >1 表示到分类边界的距离超过正例平均；0–1 更靠近边界。距离不是概率，F 也不代表绝不参与相分离。

网页 region 包含至少 20 个连续残基，且至少 90% 同一标签。优先保留作者区段，自行合并另记规则。`Uπ`／`Uq` 等 potential 各有拟合定义，不当作同一尺度，也不设整蛋白统一界线。

来源：Wilson et al., 2023，DOI 10.1002/pro.4756；作者网页。

## LLPhyScore

独立环境安装并解压作者发行包，以下在仓库目录运行：

```bash
git clone https://github.com/julie-forman-kay-lab/LLPhyScore.git
cd LLPhyScore
git checkout b4c77594bd9cdf49eeb243eebe21b79d56c516fb
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
tar -xvf standalone_package/LLPhyScore-standalone-20220627.tar.gz -C standalone_package
cd standalone_package/LLPhyScore
python LLPhyScore_standalone.py -i /absolute/path/proteins.fasta -m human+PDB -s residue_level -o /absolute/path/residues.csv
```

`human+PDB`、`human`、`PDB` 是不同背景权重。保留模式与特征分量；raw 物理分数不是概率，不套 0.5。仓库 `residue_level` 默认平滑窗口为 50，独立包版本仍检查是否相同；新增平滑记录窗口与端点处理，不重复平滑而不说明。

发表版接受约 2% PDB 背景的规则属于整序列比较，不能给逐残基曲线定 P98。不同权重的曲线不直接平均。

来源：Cai, Vernon, Forman-Kay, 2022，DOI 10.3390/biom12081131；上述固定版本源码。

## 整理候选

保留原始逐残基／窗口表、作者原生区段和自行整理的候选表。不同方法可支持相邻但不完全重合的范围，不强制取交集。没有作者界线时可按同曲线峰值或排序选择候选，注明这是本次筛选规则；没有匹配的完整局部背景，就跳过分位判断。
