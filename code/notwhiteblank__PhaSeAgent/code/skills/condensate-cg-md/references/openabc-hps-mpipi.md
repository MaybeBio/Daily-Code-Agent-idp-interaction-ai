# OpenABC（HPS-Urry / HPS-KR / Mpipi / MOFF）操作指南

本页提供 `llps-gpu` 环境中 `OpenABC 1.0.7`（Liu et al., *PLoS Comput. Biol.* 2023）调用 **Mpipi**、**HPS-Urry**、**HPS-KR** 与 **MOFF** 力场的核验代码模式、Debye 静电屏蔽换算及多链体系搭建流程。

## 1. 关键调用顺序与盐浓度换算

1. **`create_system` 先于添加力项**：在 `OpenABC` 中，`model.create_system(top, use_pbc=True, box_a=..., box_b=..., box_c=...)` 必须在 `add_protein_bonds`、`add_contacts`、`add_dh_elec` **之前**调用（`create_system` 初始化 `self.use_pbc` 与 `openmm.System`；顺序颠倒会抛出 `AttributeError: object has no attribute 'use_pbc'`）。
2. **离子强度 $I$（$\text{mol/L}$）换算 Debye 长度 $\lambda_D$（$\text{nm}$）**：
   在水溶液相对介电常数 $\varepsilon_r(T)$ 下，单价盐浓度 $I$（单位 $\text{M}$）对应的 Debye 屏蔽长度：
   ```python
   import math
   from openmm import unit

   def debye_length_nm(ionic_M: float, temp_K: float = 300.0, dielectric: float = 80.0) -> unit.Quantity:
       # lambda_D = sqrt(eps0 * eps_r * k_B * T / (2 * N_A * e^2 * I))
       eps0 = 8.8541878128e-12
       kb = 1.380649e-23
       na = 6.02214076e23
       echg = 1.602176634e-19
       ld_m = math.sqrt(eps0 * dielectric * kb * temp_K / (2.0 * na * (echg ** 2) * (ionic_M * 1000.0)))
       return (ld_m * 1e9) * unit.nanometer
   # 例：300 K, eps_r=80 下，150 mM -> 0.786 nm；500 mM -> 0.431 nm
   ```
   `Mpipi` 原论文（Joseph et al., 2021）在 $150\text{ mM}$ NaCl 标准条件下采用 $\kappa^{-1} = 0.795\text{ nm}$（$\kappa = 1.26\text{ nm}^{-1}$），$\varepsilon_r = 80.0$；做盐浓度扫描（如 $150\text{ mM}$ vs $500\text{ mM}$）时对所有臂使用同一公式计算 `ldby` 并在 `methods.json` 记录。

## 2. Mpipi 多链蛋白（及蛋白–RNA）模拟模板

`Mpipi` 使用非加和的 $20 \times 20$ Wang–Frenkel 成对参数矩阵（内置于 `openabc/forcefields/parameters/Mpipi_parameters.csv` 及 `lammps_Mpipi_RNA.in`），显式刻画 Tyr/Phe/Trp 与 Arg/Lys 之间的 $\pi$–$\pi$ 和阳离子–$\pi$ 吸引。

```python
from pathlib import Path
import openmm
import openmm.app as app
from openmm import unit
from openabc.forcefields import MpipiModel
from openabc.forcefields.parsers import MpipiProteinParser
from openabc.utils.helper_functions import build_straight_CA_chain, write_pdb
from openabc.utils.insert import insert_molecules

work = Path("work/mpipi_A1")
work.mkdir(parents=True, exist_ok=True)

# 1. 由核验过的序列生成单链 CA 模板，并随机无碰撞插入多条链构建初始盒子
monomer_pdb = work / "monomer.pdb"
write_pdb(build_straight_CA_chain(sequence_str), str(monomer_pdb))

multichain_pdb = work / "init_multichain.pdb"
insert_molecules(
    str(monomer_pdb),
    str(multichain_pdb),
    n_mol=18,
    box=[20.0, 20.0, 20.0],   # nm；Slab 共存可先在 [15, 15, 30] 密盒生成再设 box_c=150
)

# 2. 解析单链并向 MpipiModel 追加 n_mol 个分子（若含单链 RNA 则额外配合 MpipiRNAParser）
protein_parser = MpipiProteinParser(str(monomer_pdb))
model = MpipiModel()
for _ in range(18):
    model.append_mol(protein_parser)

init_pdb = app.PDBFile(str(multichain_pdb))
model.create_system(init_pdb.getTopology(), use_pbc=True, box_a=20.0, box_b=20.0, box_c=20.0)
model.add_protein_bonds(force_group=1)
model.add_contacts(force_group=2)
model.add_dh_elec(ldby=debye_length_nm(0.15, temp_K=300.0, dielectric=80.0), dielectric_water=80.0, force_group=3)

# 3. 能量最小化 + LangevinMiddleIntegrator CUDA 生产采样
integrator = openmm.LangevinMiddleIntegrator(
    300.0 * unit.kelvin,
    0.01 / unit.picosecond,   # 阻尼系数：平衡采样推荐 0.01–0.1 ps^-1（若测输运扩散需单独核查阻尼影响）
    0.01 * unit.picosecond,   # 10 fs 步长
)
platform = openmm.Platform.getPlatformByName("CUDA")
sim = app.Simulation(init_pdb.getTopology(), model.system, integrator, platform, {"Precision": "mixed"})
sim.context.setPositions(init_pdb.getPositions())
sim.minimizeEnergy(maxIterations=1000)
sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin, 20261129)

sim.reporters.append(app.DCDReporter(str(work / "traj.dcd"), 100_000, enforcePeriodicBox=True))
sim.reporters.append(
    app.StateDataReporter(
        str(work / "thermo.csv"),
        100_000,
        step=True,
        time=True,
        potentialEnergy=True,
        temperature=True,
        speed=True,
        separator=",",
    )
)
sim.step(100_000_000)   # 1.0 us (10 fs/step)
```

## 3. HPS-Urry 与 HPS-KR 模拟模板

将上节第 2 步替换为 `HPSParser` 与 `HPSModel`，其余入盒、最小化与采样流程完全一致：

```python
from openabc.forcefields import HPSModel
from openabc.forcefields.parsers import HPSParser

hps_parser = HPSParser(str(monomer_pdb))
model = HPSModel()
for _ in range(18):
    model.append_mol(hps_parser)

model.create_system(init_pdb.getTopology(), use_pbc=True, box_a=20.0, box_b=20.0, box_c=20.0)
model.add_protein_bonds(force_group=1)
# scale 可选 "Urry"（推荐，Regy et al. 2021）或 "KR"（Dignon et al. 2018）；标准设置 mu=1, delta=0
model.add_contacts("Urry", mu=1, delta=0, force_group=2)
model.add_dh_elec(ldby=debye_length_nm(0.15, temp_K=300.0, dielectric=80.0), dielectric_water=80.0, force_group=3)
```

## 4. 含折叠域蛋白的处理策略

- 若首要研究含折叠结构域 + IDR 的多域蛋白（如全长激酶、RRM 蛋白），优先选用 [CALVADOS 3](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/condensate-cg-md/references/calvados-workflow.md#3-多域折叠蛋白模拟calvados-3--折叠域约束)（已针对多域蛋白整体重新拟合参数并原生支持 `domains.yaml` 弹性网络）。
- 若需在 `Mpipi` 或 `HPS-Urry` 框架下保留折叠结构域几何：
  1. 以折叠域实验/AlphaFold $C_\alpha$ 坐标初始化对应区段（而非 `build_straight_CA_chain` 直链）；
  2. 对折叠域内部残基对（参考结构 $C_\alpha$ 距离 $< 0.9\text{ nm}$ 且序列间隔 $\ge 3$）在 `model.system` 中叠加 `openmm.HarmonicBondForce` 弹性网络约束（$k \approx 500\text{–}700\text{ kJ}\cdot\text{mol}^{-1}\cdot\text{nm}^{-2}$），或在 `OpenABC` 中使用 `MOFFParser` + `MOFFMRGModel` 原生接触项。折叠域内已加弹性约束的残基对注意核查非键排除或刚体设置，并通过 Pilot 短跑验证折叠域 RMSD 稳定（$< 0.25\text{ nm}$）。
