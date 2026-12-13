# PhaSeMotif

## 依据与适用范围

论文，Nature Communications，2026；[仓库与安装说明](https://github.com/TingtingLiGroup/PhaseMotif)、[网页](https://predict.phasemotif.pro/)。论文名写作 PhaSeMotif，Python 包名为 `PhaseMotif`。

模型先用人类相分离相关蛋白及背景蛋白的 IDR 标签训练分类器，再结合 CNN、多头注意力与 guided backpropagation 提取对正向预测有贡献的基序。标签不是逐个短基序的实验必要性标签；同蛋白的 IDR 可能被赋予相同训练标签。模型归因不等于因果证明，也不用于系统排除抑制区段。

在区域分析中，PhaSeMotif 是 IDR 驱动区段的主入口：它给出 IDR 内的基序候选，组成、局部倾向、PTM、相互作用和结构上下文随后解释这些候选。折叠结构域不用 PhaSeMotif 硬套，按结构域注释、结构表面/口袋和缺失分析处理；不要为了达到 50 aa 输入长度而截取或拼接折叠域。

## 安装与输入

在 PhaSeAgent 中已预置 `llps-motif` 官方环境池，直接通过 `bash(..., env="llps-motif")` 调用即可，无需新建或手动 `conda activate`。独立部署时按 README 创建 Python 3.8 环境并准备对应 PyTorch／CUDA，作者给出的 GPU 组合为：

```bash
conda create --name phasemotif python=3.8
conda activate phasemotif
conda install pytorch==2.3.1 torchvision==0.18.1 torchaudio==2.3.1 pytorch-cuda=12.1 -c pytorch -c nvidia
git clone https://github.com/TingtingLiGroup/PhaseMotif.git
cd PhaseMotif
python setup.py install
```

有兼容环境时复用；不将 CUDA 组合当成所有主机的强制条件。作者还提供带权重的容器 `ghcr.io/tingtingligroup/phasemotif`；使用时记录具体 digest，而不只记录 `latest`。

源码入口会选择可用的 CPU／GPU，模型路径由包内 `model_save/8.pth` 确定；运行前确认已安装包确有权重。当前入口接受大写常见氨基酸及 U，拒绝小于 50 aa 的输入，见 [predict.py](https://github.com/TingtingLiGroup/PhaseMotif/blob/main/PhaseMotif/predict.py)。候选区段含 ≥50 aa 的连续 IDR 时默认运行；不足 50 aa 的 IDR 记为 `not_applicable`，不补齐、重复序列或随意拼接以绕过限制。

## 复用已有结果

先查当前项目工作区（`results/`、`experiments/`）中同一 UniProt 的 PhaSeMotif 输出。复用条件：accession、序列 SHA-256、模型权重 SHA-256 与版本、IDR 起止完全一致；至少要有 `idr_predictions.csv`、`motif_analysis.json` 和 `motifs.tsv`。只有分类结果时补跑 `analyse_main`。复用后记录来源与序列哈希；序列或模型不一致时重新运行，不能按 accession 直接套用。

## 调用

输入 JSON 为记录列表，每项含 `id` 和实际 IDR `sequence`；原蛋白起止位置在输入清单另存。下面的文件读取是调用示例，不是作者新增的命令行接口：

```python
import json
from pathlib import Path
import pandas as pd
import PhaseMotif as pm

records = json.loads(Path("/absolute/path/idrs.json").read_text())
names = [row["id"] for row in records]
sequences = [row["sequence"] for row in records]
pred = pm.predict_main(sequences, names)
pred.to_csv("idr_predictions.csv", index=False)

# 0.5 用作当前流程的 IDR 分类筛选界线，不能用于归因密度。
scores = pd.to_numeric(pred["Predict Score"], errors="coerce")
selected = pred.loc[scores > 0.5]
if not selected.empty:
    analysis = pm.analyse_main(
        selected["IDR"].tolist(), selected["IDR Name"].tolist(), paint=True
    )
    analysis.to_json("motif_analysis.json", orient="records", force_ascii=False, indent=2)
```

`predict_main` 仅分类，`analyse_main` 才提取基序。作者默认写入 `PM_analyse/PM_predict_result.csv`、`PM_analyse/PM_analyse_result.csv` 和可选图片。默认分析 CSV 只保存展开后的基序及 cluster，不能代替含完整 `Density`／`Times` 的返回 DataFrame；因此额外保存 JSON。每次独立任务使用不同工作目录，避免同名输出覆盖。

## 输出、坐标与阈值

| 字段 | 解读 |
| --- | --- |
| `Predict Score` | IDR 分类分数；当前代码和论文使用过 0.5 的判读背景。它不是短基序必需性的概率 |
| `Density` | 当前代码按最大值归一化的逐位置归因密度；一个很高的峰不保证绝对证据很强 |
| `Times` | 位置被选择的相对量，当前代码再次按最大值归一化；不能当成原始独立重复次数或置信度 |
| `Choose_result`、`Key Region` | 作者选择的重要位置与基序序列；索引与合并规则需核对所用版本 |
| `Cluster_label` | 序列组成类别；不等于某种相互作用已经得到验证 |

以下归因说明对应 commit `4c7c289473d7d13cb09e6aa079f5210b07221e4d` 的 `guided_backpro.py` 和 `utils/analyse.py`。`Density` 和 `Times` 列表的索引从 0 开始；`Choose_result` 也是经排序的 **0-based 残基索引列表，不是区间端点对**。索引 `i` 映射为原蛋白 `idr_start + i`。

`Key Region` 将所选位置按连续性分组，不连续处以分隔符生成不同序列。优先把 `Choose_result` 的连续索引组直接映射成区间，再与返回肽段核对；不要仅靠第一次字符串匹配定位重复基序。上述规则属于已记录 commit，升级时重新核对。

论文的归因以 15 aa 特征窗口为基础。**归因密度没有通用 0.5 阈值**，基序选择还与 IDR 长度相关；优先保留作者返回结果，不自定“密度 >0.5＝关键位点”。代码返回空列表可能是输入不支持、低分后归因失败或其他异常；保留日志，不统一写“没有基序”。

## 已有分数参考与预计算坐标

发表版 Supplementary Data 1 的人类 train／test／val 合计 14894 条 IDR，分类分数中位数约 0.3148、P95 约 0.8900、P99 约 0.9833；其中 test 为 2979 条，分别约 0.3335、0.8976、0.9852。分位用 linear 方法，单位是 IDR，合并表含训练记录。约三成超过 0.5 只描述这个总体；不能据此换算新物种或人工序列的分位，也不能给归因密度定界线。

Supplementary Data 2 是已筛选基序表。只有需要复用该表时才检查以下列；新运行模型无需此附件：

1. `IDR_range=(a,b)` 按 0-based、包含两端解释，验证 `len(IDR)==b-a+1` 及 `Sequnce[a:b+1]==IDR`；`Sequnce` 是作者表内完整序列列名的原拼写。
2. 将目标实际序列与表内完整序列比较，不能仅凭 accession 套到其他异构体或新版序列。
3. 基序在 IDR 中多次出现且无归因索引可消歧时，保留所有位置；不取第一次字符串匹配。

该表 17594 条基序记录的范围长度都与 IDR 相符，但其中 599 条无法从表内全长序列按范围还原，另有 143 条基序存在多个匹配。两个检查可能重叠，计数单位都是基序记录，不是独立蛋白或 IDR。未通过序列核对的行不直接输出原蛋白坐标。这些检查结果提示为何必须逐行核验，不代表已自动修复附件。

来源：PhaSeMotif，Nature Communications，2026，DOI 10.1038/s41467-026-69252-z；作者代码及发表表格的上述汇总。
