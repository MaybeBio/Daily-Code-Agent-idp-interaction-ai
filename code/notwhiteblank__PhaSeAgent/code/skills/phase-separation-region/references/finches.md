# FINCHES：区段相互作用候选

## 适用范围

FINCHES 使用 Mpipi／CALVADOS 等粗粒化力场参数计算 IDR–IDR 或 IDR–折叠结构表面的化学作用；它不是实验关键区域分类器。适合寻找自身或与指定伙伴相互作用较强的区域，不能仅凭吸引图证明该区域必要或充分。折叠伙伴的输入与数值入口通过 `skill({ name: "idr-pair-interactions", resource: "references/folded-surface.md" })` 读取；伙伴没有长 IDR 时继续判断该模式是否适用。

## 安装与调用

以下接口按 commit `be9269e2b5030fd474723a3bca421a26e07bb999` 的前端和 docs 整理。使用兼容 Python 环境，作者提供 Python 3.12 路线；安装需要相应数值库及编译依赖：

```bash
git clone https://github.com/idptools/finches.git
cd finches
git checkout be9269e2b5030fd474723a3bca421a26e07bb999
python -m pip install -e .
```

准备 JSON，`query` 和 `partner` 是实际连续 IDR 序列；查自身相互作用时令两者相同。保存矩阵与窗口位置，不从图的颜色反推精确数值：

```python
import json
from pathlib import Path
import numpy as np
from finches import Mpipi_frontend

seqs = json.loads(Path("/absolute/path/idrs.json").read_text())
mf = Mpipi_frontend()
query, partner = seqs["query"], seqs["partner"]
matrix_result, disorder_1, disorder_2 = mf.intermolecular_idr_matrix(query, partner)
values, positions_1, positions_2 = matrix_result
np.savez("interaction.npz", values=values, positions_1=positions_1, positions_2=positions_2,
         disorder_1=disorder_1, disorder_2=disorder_2)
mf.interaction_figure(query, partner, fname="interaction.png")
```

## 判读

局部图默认窗口为 31。先核对位置数组是窗口位置，再映射到两条输入 IDR 的原蛋白坐标；窗口不能解释成单残基接触。

按力场基线校正后，负值表示吸引、正值表示排斥。图形入口可能遮罩预测折叠区，零值需辨认是否来自遮罩。固定并记录窗口、力场、色阶、遮罩和背景归一化设置，不直接比较不同力场原始值。

全局 `epsilon(a,b)` 依赖第一条序列长度，第二条按平均环境处理，不默认与 `epsilon(b,a)` 相等；不是结合自由能或亲和力。在线默认 150 mM NaCl 也不代表任意实验条件。没有通用 LLPS 或关键区域阈值，按指定伙伴及同模型的局部相对强弱提出候选。

来源：Ginell et al., 2025，Science，DOI 10.1126/science.adq8381；[作者仓库](https://github.com/idptools/finches)与[正式文档](https://finches.readthedocs.io/en/stable/)。
