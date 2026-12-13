# CALVADOS 2 / 3 / pCALVADOS2 / C2RNA 操作指南

本页提供 `llps-gpu` 环境中 `CALVADOS 0.7.0` 的标准参数表路径、单链/多链立方盒、多域折叠蛋白（CALVADOS 3）、磷酸化修饰（pCALVADOS 2）及 Slab 直接共存模拟的完整调用方式。

## 1. 内置参数表路径与选型

在 `llps-gpu` 中可通过 `Path(sys.prefix) / "opt/cg-forcefields/calvados"` 或 `importlib.resources.files("calvados").joinpath("data")` 直接读取以下官方参数表：

| 文件名 | 模型版本 | 适用场景与特殊残基 |
| --- | --- | --- |
| `residues_CALVADOS2.csv` | CALVADOS 2 | 纯无序蛋白/无序区（IDR）构象与相共存基准（20 种标准氨基酸） |
| `residues_CALVADOS3.csv` | CALVADOS 3 | **含折叠域 + IDR 的多域蛋白（MDP）**，须配合折叠域弹性网络约束使用 |
| `residues_pCALVADOS2.csv` | pCALVADOS 2 | 含磷酸化丝氨酸（单字母 `B` / 三字母 `SEP`）与磷酸化苏氨酸（单字母 `O` / 三字母 `TPO`）的 IDR |
| `residues_C2RNA.csv` | CALVADOS 2 + RNA | 蛋白–RNA 共凝聚（含 `RBC`/`p` 磷酸骨架珠与 `RNA`/`r` 碱基珠） |
| `residues_C2PEG.csv` | CALVADOS 2 + PEG | 含 PEG 拥挤剂（单字母 `J` / `PEG`）的相行为模拟 |

- **积分步长与帧间隔**：`CALVADOS` 默认时间步长为 $10\text{ fs}$（$0.01\text{ ps}$）。`wfreq` 表示每隔多少步保存一帧 `.dcd`（例如 `wfreq=100000` 对应每 $1\text{ ns}$ 一帧；$1\text{ }\mu\text{s}$ 总步数为 `steps=100_000_000`）。
- **GPU 指定**：在 `Config(..., platform="CUDA", gpu_id=0)` 中设置，或在进程外设置 `CUDA_VISIBLE_DEVICES=<id>` 并保持 `gpu_id=0`（推荐用 `CUDA_VISIBLE_DEVICES` 做多卡隔离调度）。

## 2. 纯 IDR 多链立方盒与 Slab 直接共存模拟（CALVADOS 2）

```python
from pathlib import Path
import sys
from calvados.cfg import Config, Components
from calvados import sim

ff_dir = Path(sys.prefix) / "opt/cg-forcefields/calvados"
residues_csv = ff_dir / "residues_CALVADOS2.csv"
work = Path("work/run_slab_WT")
work.mkdir(parents=True, exist_ok=True)
fasta = work / "constructs.fasta"
fasta.write_text(">WT\nMASNDYTQQATQSYGAYPTQPGQGYSQQSSQPYGQQSYSGYSQSTDTSGYGQSSYSSYGQ\n", encoding="utf-8")

# 多链立方盒比较用 box=[20, 20, 20], topol="grid", slab_eq=False
# Slab 直接共存相图/c_sat 估计用长方体盒子与 slab_eq=True 预汇聚：
cfg = Config(
    sysname="WT_r1",
    box=[15.0, 15.0, 150.0],     # nm；立方盒示例：[20.0, 20.0, 20.0]
    temp=298.0,                  # K
    ionic=0.15,                  # 离子强度 (M)，如 0.15 对应 150 mM，0.50 对应 500 mM
    pH=7.0,                      # 自动计算 His 质子化分数
    topol="slab",                # "slab" | "grid" | "random" | "center"
    slab_width=20.0,             # 初始浓相汇聚宽度 (nm)
    slab_eq=True,                # 先用外势沿 z 汇聚浓相，再放开生产采样
    steps_eq=5_000_000,          # 50 ns 预平衡
    steps=100_000_000,           # 1.0 us 生产步数 (10 fs/step)
    wfreq=100_000,               # 每 1.0 ns 写一帧 DCD
    logfreq=100_000,
    platform="CUDA",
    gpu_id=0,
    restart="checkpoint",
    frestart="restart.chk",
    random_number_seed=20261129,
)
cfg.write(str(work), name="config.yaml")

comp = Components(
    molecule_type="protein",
    nmol=1,
    restraint=False,
    charge_termini="both",       # "both" | "N" | "C" | "none"
    ffasta=str(fasta),
    fresidues=str(residues_csv),
)
comp.add(name="WT", nmol=80)
comp.write(str(work), name="components.yaml")

sim.run(path=str(work), fconfig="config.yaml", fcomponents="components.yaml")
```

### Slab 浓/稀相浓度与接触图后处理

```python
from calvados.analysis import SlabAnalysis, calc_contact_map

out_dir = work / "analysis"
out_dir.mkdir(exist_ok=True)
slab = SlabAnalysis(
    name="WT_r1",
    input_path=str(work),
    output_path=str(out_dir),
    ref_name="WT_r1",
    verbose=True,
)
slab.center(start=300, center_target="all")   # 丢弃前 300 帧弛豫段并居中浓相
slab.calc_profiles()
slab.calc_concentrations()                    # 用内置 BLOCKING 估计 c_sat / c_dense 及标准误
slab.df_results.to_csv(out_dir / "slab_concentrations.csv", index=False)
slab.plot_density_profiles()
calc_contact_map(path=str(work), sysname="WT_r1", output_path=str(out_dir), is_slab=True)
```

## 3. 多域折叠蛋白模拟（CALVADOS 3 + 折叠域约束）

当研究对象同时含折叠结构域（如 hnRNPA1 RRM1/RRM2 域、TDP-43 NTD/RRM 域、G3BP1 NTF2L/RRM 域）与无序区时，使用 `residues_CALVADOS3.csv` 并开启折叠域谐振弹性网络约束，避免把折叠域错误模拟成解折叠柔性链：

1. 在 `pdb_folder` 下放入全长预测或拼接结构 `<name>.pdb`（如从 RCSB 或 AlphaFold 数据库获取的模型；若使用 PAE 筛选约束则一并放入 `<name>.json`）。
2. 编写 `domains.yaml`（残基编号从 1 开始、两端包含）：
   ```yaml
   HNRNPA1_FL:
     - [14, 97]
     - [105, 184]
   ```
3. 组件配置开启 `restraint=True`：
   ```python
   comp = Components(
       molecule_type="protein",
       nmol=1,
       restraint=True,
       charge_termini="both",
       fresidues=str(ff_dir / "residues_CALVADOS3.csv"),
       fdomains=str(work / "domains.yaml"),
       pdb_folder=str(work / "input_pdb"),
       restraint_type="harmonic",   # "harmonic"（指定 domains.yaml 区间，默认 cutoff 0.9 nm, k=700 kJ/mol/nm^2）或 "go"（基于AF2 PAE）
       use_com=True,                # 按残基质心建珠（CALVADOS 3 标定约定）
       k_harmonic=700.0,
   )
   comp.add(name="HNRNPA1_FL", nmol=20)
   ```
   > 同一批比较中若同时含截短的纯 IDR 臂（如 `HNRNPA1_LCD`），为保持与全长构建体完全一致的氨基酸相互作用基线，纯 IDR 臂同样使用 `residues_CALVADOS3.csv`（仅将该无折叠域构建体的 `restraint` 设为 `False`）。

## 4. 磷酸化丝/苏氨酸模拟（pCALVADOS 2）

比较未修饰态与特定 Ser/Thr 位点磷酸化态时，复制 `residues_pCALVADOS2.csv` 到运行目录，按实验 pH 更新 `SEP`（单字母代码 `B`）和 `TPO`（单字母代码 `O`）的电荷，并在磷酸化构建体 FASTA 中将目标磷酸化位点替换为 `B`（pSer）或 `O`（pThr）：

```python
import pandas as pd

pH = 7.4
df_res = pd.read_csv(ff_dir / "residues_pCALVADOS2.csv", index_col="three")
for pres, pka in (("SEP", 6.01), ("TPO", 6.30)):
    df_res.loc[pres, "q"] = -1.0 - 1.0 / (1.0 + 10.0 ** (pka - pH))
local_res_csv = work / "residues_pCALVADOS2_pH7.4.csv"
df_res.reset_index().set_index("one").to_csv(local_res_csv)
```
磷酸化位点若包含 pTyr（该表未内置 `PTR`），在报告中明确区分已参数化的 pSer/pThr 与未内置位点，不静默用 Glu/Asp 突变冒充真实磷酸基。
