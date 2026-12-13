# FINCHES：相互作用辅助分析

FINCHES 支持 IDR–IDR 与 IDR–折叠表面模式。折叠伙伴的输入与数值入口通过 `skill({ name: "idr-pair-interactions", resource: "references/folded-surface.md" })` 读取。区分 IDR 序列变体与改变折叠结构/可及表面的变体，按实际输入选择模式，不能把折叠域突变直接作为无序链替换。

## 依据与适用范围

[作者仓库](https://github.com/idptools/finches)、[文档](https://finches.readthedocs.io/en/stable/)、[在线工具与适用限制](https://www.finches-online.com/)。论文为 Ginell et al.，*Sequence-based prediction of intermolecular interactions driven by disordered regions*，Science，2025，DOI 10.1126/science.adq8381。

FINCHES 从 Mpipi、CALVADOS 等粗粒化模型的参数计算序列间相互作用，不是用突变增强／减弱标签训练的分类器。适合解释 IDR 自相互作用、与指定伙伴的相互作用和局部接触候选；单凭一个相互作用数值不能证明体系会发生 LLPS。

在线工具说明默认采用生理缓冲液条件、150 mM NaCl；本地参数调节能力按具体 force field 版本核对。不要把在线默认环境当成任意实验条件。折叠伴随结合等情形超出常规 IDR 解释范围。

## 安装与调用

按仓库 README 准备兼容环境及编译依赖。作者提供 Python 3.12 环境路线；仅克隆并安装的核心命令为：

```bash
git clone https://github.com/idptools/finches.git
cd finches
python -m pip install -e .
```

如果缺少 Cython、数值库或模型依赖，按 README 补齐后再运行，不把上述三行视为所有机器上的完整环境准备。

下面用 JSON 保存经核对的实际序列，键为 `wt`、`mut`、`partner`；自身相互作用与异型相互作用分别比较：

```python
import json
from pathlib import Path
from finches import Mpipi_frontend

seqs = json.loads(Path("/absolute/path/sequences.json").read_text())
mf = Mpipi_frontend()
wt, mut, partner = seqs["wt"], seqs["mut"], seqs["partner"]
result = {
    "self_wt": float(mf.epsilon(wt, wt)),
    "self_mut": float(mf.epsilon(mut, mut)),
    "partner_wt": float(mf.epsilon(wt, partner)),
    "partner_mut": float(mf.epsilon(mut, partner)),
}
Path("epsilon.json").write_text(json.dumps(result, indent=2))
mf.interaction_figure(wt, partner, fname="wt_partner.png")
mf.interaction_figure(mut, partner, fname="mut_partner.png")
```

仅有一个 WT 区段、要定位自身相互作用时，使用 `mf.interaction_figure(wt, wt, fname="wt_self.png")`。作者仓库 `docs/idr_idr.rst` 已给出数值矩阵返回结构：

```python
import numpy as np

matrix_result, disorder_1, disorder_2 = mf.intermolecular_idr_matrix(wt, partner)
values, positions_1, positions_2 = matrix_result
np.savez("wt_partner.npz", values=values, positions_1=positions_1, positions_2=positions_2,
         disorder_1=disorder_1, disorder_2=disorder_2)
```

保留两条序列的位置数组，不从图片颜色反推精确分数。接口按 commit `be9269e2b5030fd474723a3bca421a26e07bb999` 的作者 docs 与前端实现整理。

## 结果与阈值

`epsilon` 是相互作用描述量，`intermap` 是区段间相互作用图。按同一力场版本、序列范围、窗口和环境比较；图中正负与吸引／排斥的关系按该模型的基线解释。当前源码将相互作用矩阵中的负值视为吸引分量，但参数还有力场专属基线，见 [epsilon 实现](https://github.com/idptools/finches/blob/main/finches/epsilon_calculation.py) 和 [前端实现](https://github.com/idptools/finches/blob/main/finches/frontend/frontend_base.py)。

**统一 LLPS 高低阈值：不适用。** 已从仓库 `docs/background.rst` 和 `docs/epsilon.rst` 核对：基线校正后，负值代表吸引、正值代表排斥；全局 epsilon 随第一条序列长度变化，第二条序列按平均环境处理，因此 `epsilon(a,b)` 不应默认等于 `epsilon(b,a)`。

同长度替换、同伙伴和同一模型下，更负的 epsilon 表示模型中的相互作用更偏吸引，仍不能单独断言更容易形成浓相。缺失／截短比较还含有第一条序列长度变化；不同长度和不同力场的原始值不直接比较或平均。epsilon 是平均场相互作用描述量，不作为结合自由能或结合亲和力解释。

局部图默认窗口为 31，图的坐标是窗口位置，不是已验证的残基接触。图形入口可能对预测折叠区进行遮罩；零值须检查是否来自遮罩，不能直接称为无相互作用。固定并记录 WT／Mut 图的窗口、色阶、遮罩和背景归一化设置。相互作用候选还需结合伙伴依赖性验证，本文给出的数值矩阵与 epsilon 接口可直接用于保存结果，不从论文图或网页颜色反推数值。
