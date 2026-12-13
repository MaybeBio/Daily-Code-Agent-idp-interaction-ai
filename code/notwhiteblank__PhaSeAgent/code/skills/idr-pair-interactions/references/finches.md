# FINCHES 调用与坐标

本页为 IDR–IDR 序列模式。FINCHES 还支持 IDR–折叠结构域表面，见[结构表面模式](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/folded-surface.md)；伙伴没有适用连续 IDR 时按该分支判断，不能据此结束整个方法的适用性分析。

## 版本与资源

接口依据作者仓库 commit `be9269e2b5030fd474723a3bca421a26e07bb999` 的 `frontend_base.py`、`mpipi_frontend.py` 与 epsilon 文档。切换版本需重新核对签名和坐标，不把这一版本说明当作所有版本通用接口。

依赖包括 Python、NumPy/SciPy、Cython、soursop/mdtraj、metapredict 等；作者 README 提供 Python 3.12 的安装路线。先按数值栈和编译要求准备兼容环境，再安装源码。下面不代替完整环境求解：

在 PhaSeAgent 中统一通过 `bash(..., env="llps-cpu")` 调用 FINCHES（无需手动激活环境）。独立部署时先确认 `from finches import Mpipi_frontend` 能导入；环境缺失或版本确有差异时按下方作者路线准备：

```bash
git clone https://github.com/idptools/finches.git
cd finches
git checkout be9269e2b5030fd474723a3bca421a26e07bb999
python -m pip install -e .
```

确认 `from finches import Mpipi_frontend` 能导入。不要在已有不兼容环境中反复升级核心依赖；环境冲突时使用独立兼容环境。

## 输入和数值接口

本示例的 JSON 是调用约定，不是 FINCHES 原生文件格式。提供 `seq1`、`seq2` 两条经过核对的连续 IDR 和可选 `window`；原蛋白范围与完整参数另存任务元数据。下面代码可保存为本次运行脚本，以实际输入文件和独占输出目录为参数执行。

```python
import json
import sys
from pathlib import Path
import numpy as np
from finches import Mpipi_frontend

record = json.loads(Path(sys.argv[1]).read_text())
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
s1, s2 = record["seq1"], record["seq2"]
w = record.get("window", 31)
if (not isinstance(w, int) or isinstance(w, bool)
        or w < 1 or w % 2 != 1 or min(len(s1), len(s2)) < w):
    raise ValueError("Use a positive odd window no longer than either IDR")

model = Mpipi_frontend(salt=0.150, dielectric=80.0)
matrix_result, disorder1, disorder2 = model.intermolecular_idr_matrix(
    s1, s2, window_size=w, use_cython=True, null_shuffle=False
)
values, positions1, positions2 = matrix_result
half = (w - 1) // 2
expected1 = np.arange(half + 1, len(s1) - half + 1)
expected2 = np.arange(half + 1, len(s2) - half + 1)
if (values.shape != (len(expected1), len(expected2))
        or not np.array_equal(positions1, expected1)
        or not np.array_equal(positions2, expected2)):
    raise ValueError("Matrix axes differ from the documented window convention")
np.savez(out / "interaction.npz", values=values,
         positions1=positions1, positions2=positions2,
         disorder1=disorder1, disorder2=disorder2)
summary = {"epsilon_1_in_2": float(model.epsilon(s1, s2)),
           "window": w, "salt_M": 0.150, "dielectric": 80.0}
(out / "summary.json").write_text(json.dumps(summary, indent=2))
```

`salt` 的此处设置为 0.150 M、`dielectric` 为 80，来自该前端的默认设置；不代表实测缓冲条件，也不表示模型精确重现所有实验环境。使用其他受支持参数时保存实际值。两种 weighting 在示例中沿用该版本默认 True；无序轨迹由该前端处理。真实无序资格仍来自输入注释，不由是否生成轨迹决定。

## 坐标与数组检查

作者接口把矩阵和位置数组放在返回值第一项，无序轨迹是另外两项。所述 commit 的 Cython `matrix_scan` 返回矩阵、第 1 条位置、第 2 条位置，与上述示例一致。其纯 Python 分支末尾位置数组顺序与 Cython 不同；更换后端时需重新核对，不直接将此示例的轴定义套上去。

保留原始数组；用不同长度的两条输入核对轴对应和矩阵尺寸，不能在形状不符时静默转置或交换蛋白。上例对不符情况直接报错，需核对实际后端/版本后处理，不猜测修复。

该窗口约定为从 1 开始的局部窗口中心，不作端部填充。奇数窗口 `w` 的中心 `p` 覆盖 `[p−(w−1)/2, p+(w−1)/2]`。若连续输入 IDR 在原蛋白的起点为 `a`，原蛋白窗口范围为 `[a+p−(w−1)/2−1, a+p+(w−1)/2−1]`。例如原起点 101、31 aa 窗口的局部中心 16，对应原蛋白 101–131。没有完整窗口覆盖的端部保留为未覆盖。

不连续构建体不能只加一个偏移，按构建体映射分别转换。矩阵 shape、位置数组、有效窗口数和输入长度核对后再提取局部极值。

## 数值解释

epsilon 使用力场专属基线，基线校正后负值偏吸引、正值偏排斥。固定力场与参数解释，不能跨 Mpipi/CALVADOS 直接平均。第一条长度影响全局 epsilon，第二条按平均环境处理，因此顺序与长度都需保留。

已保存的 Mpipi 批量检查点使用 [结果汇总与坐标核验](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-pair-interactions/references/results-and-checks.md) 的数值入口生成方向说明和置乱计数，不再临时重写尾比例解析。序列区间、模序和位点声明另与完整序列核对；窗口轴符合约定不等于这些声明已核验。

数值矩阵、无序轨迹和显示遮罩分开。作者图形入口可遮罩预测折叠区，显示为零不一定表示原始作用量为零；不要从图片颜色反推数值。改用 shuffled 背景时记录重复数和随机设置，结果解释为相对所选背景的变化，不再沿用未经核对的原始零点。

该版本的 `disorder_1`、`disorder_2` 是布尔开关，只控制另外返回的显示轨迹，不参与前面计算的数值矩阵。只取 epsilon/intermap、无序资格另有来源时，批量入口显式设为 False，避免每次置乱重复执行 metapredict；不把返回的全 1 显示轨迹当作真实无序预测。需要绘图轨迹时单独取得并保存。更换版本后先核对这一行为。

来源：Ginell et al., Science 2025, DOI [10.1126/science.adq8381](https://doi.org/10.1126/science.adq8381)；[作者代码](https://github.com/idptools/finches)、[epsilon 说明](https://finches.readthedocs.io/en/stable/)。版本说明及数组约定由对应源码和文档确定，科学适用性仍需结合实际输入与比较设计。

作者 [General caveats](https://finches.readthedocs.io/en/latest/general_caveats.html) 明确指出，intermap 不包含长程关联，描述局部区域的相互作用潜力，不直接给出实际结合态或保证该相互作用会发生。某个易相互作用区可能对许多伙伴都偏吸引；据此不能认定对 A 的排他特异性。不同力场的绝对 epsilon/intermap 不直接可比，所用力场未捕捉的物理化学也不由 FINCHES 补足。
