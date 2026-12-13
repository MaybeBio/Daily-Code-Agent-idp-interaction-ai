---
name: condensate-cg-md
description: 使用 llps-gpu 中的成熟残基级粗粒化力场（CALVADOS 2/3/pCALVADOS2/C2RNA、Mpipi、HPS-Urry/HPS-KR、MOFF）运行无序蛋白与多域蛋白自组装、区段扰动/盐效应对照及 Slab 直接共存分子动力学模拟。适用于残基级相分离驱动机制、链间接触归因与饱和浓度建模；不用于全原子显式溶剂界面精细采样、小分子炼金术自由能计算，或无需轨迹采样的序列快速打分（后者用 idr-pair-interactions 或 phase-separation-predict）。
metadata:
  skill_level: operation
---

# 相分离残基级粗粒化分子动力学（HPS / CALVADOS / Mpipi）

在 `llps-gpu` 官方环境中直接调用经过实验基准标定的残基级粗粒化力场（`CALVADOS 0.7.0` 与 `OpenABC 1.0.7` + `OpenMM 8.2`），完成无序区（IDR）与多域蛋白（MDP）的单链构象、多链自组装接触归因或 Slab 直接共存模拟。研究运行中直接使用内置已发表参数表，不手写线性疏水近似势或在官方池内临时安装包。

## 1. 按体系与科学终点选择成熟力场

所有内置参数表索引位于 `Path(sys.prefix) / "opt/cg-forcefields/INDEX.json"`，通过 `bash(..., env="llps-gpu")` 调用。不同力场有各自的相互作用基线与标定范围，同一比较矩阵固定同一力场与版本，不跨力场直接平均能量或接触数。

| 力场模型 | 所属包 | 参数依据与标定对象 | 适用体系与核心优势 | 操作参考 |
| --- | --- | --- | --- | --- |
| **CALVADOS 2** | `calvados` | Ashbaugh–Hatch + Debye–Hückel；基于大量 IDR SAXS/$R_g$ 与相行为实验优化（Tesei & Lindorff-Larsen, 2022） | 纯 IDR 单链紧致度、多链自组装与 Slab 直接共存浓度估计 | [CALVADOS 工作流](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/condensate-cg-md/references/calvados-workflow.md) |
| **CALVADOS 3** | `calvados` | 面向多域蛋白重标定参数 + 折叠域中心谐振/Go 弹性网络约束（Cao et al., *PNAS* 2024） | **含折叠结构域 + IDR 的多域蛋白**（如激酶域+IDR、RRM+LCD），维持折叠域几何同时采样无序臂互作 | [CALVADOS 工作流](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/condensate-cg-md/references/calvados-workflow.md) |
| **pCALVADOS 2 / C2RNA** | `calvados` | 在 CALVADOS 2 上扩充 pSer/pThr（pH 依赖电荷）或双珠 RNA 参数 | 丝/苏氨酸磷酸化效应对照（`SEP`/`TPO`）或 IDR–RNA 共凝聚 | [CALVADOS 工作流](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/condensate-cg-md/references/calvados-workflow.md) |
| **Mpipi** | `openabc` | Wang–Frenkel 短程势 + Debye–Hückel；显式区分 $\pi$–$\pi$ 与阳离子–$\pi$ 成对矩阵（Joseph et al., *Nat. Comput. Sci.* 2021） | 富含芳香族/Arg（如 RGG/PLD）的相分离排序、突变比较及蛋白–RNA 混相体系 | [OpenABC (HPS/Mpipi)](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/condensate-cg-md/references/openabc-hps-mpipi.md) |
| **HPS-Urry / HPS-KR** | `openabc` | Ashbaugh–Hatch 疏水标度（Urry 2021 修正版 / Kapcha–Rossky 2018 原版）+ Debye–Hückel | 经典疏水–静电贴纸间隔比较、跨文献 HPS 基准复现（默认优先选 **HPS-Urry**） | [OpenABC (HPS/Mpipi)](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/condensate-cg-md/references/openabc-hps-mpipi.md) |
| **MOFF** | `openabc` | 最大熵优化 $C_\alpha$ 势 + 原生接触对维持折叠域（Latham & Zhang, *Biophys. J.* 2021） | 多域蛋白备选模型，可与 MRG-CG DNA 联用 | [OpenABC (HPS/Mpipi)](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/condensate-cg-md/references/openabc-hps-mpipi.md) |

**体系几何与观测量匹配**：
- **区段接触归因 / 截短与点突变相对比较（L1/L2）**：多链等温立方盒（NVT，统一盒子体积、温度、离子强度与链数或残基数浓度），输出链间接触矩阵、团簇分布及相对于理想气体/同组成打乱序列的接触富集度。截短体与全长链长不同时，报告理想气体归一化的接触富集比 $E = C_{\text{inter}} / C_{\text{ideal}}$，不直接裸比总接触数。
- **饱和浓度 $c_{\text{sat}}$、浓相浓度 $c_{\text{dense}}$ 或相边界（L2/L3）**：长方体 Slab 直接共存几何（如 $15 \times 15 \times 150\text{ nm}$，$N \ge 60\text{–}100$ 链），先做浓相汇聚预平衡再放开 $z$ 轴采样，验收居中后的轴向密度平台与稀/浓相稳态。立方盒接触数不折算为绝对 $c_{\text{sat}}$。

## 2. 生产前必过试跑与标定门禁（Pilot Gate）

在投入多臂长时生产模拟前，按 `md-plan-study` 与 `md-verify-model-inputs` 先闭环以下三项短试跑核验（通常 10–20 分钟内完成），任何一项未过先修正输入或方案，不在未验体系上直接跑完整生产矩阵：

1. **拓扑与参数核验**：确认构建体序列、残基起止映射、端基电荷、目标温度与盐浓度（换算为准确的 Debye 屏蔽长度 $\lambda_D$ 或 `ionic` 摩尔浓度）；多域蛋白确认折叠域边界（`domains.yaml` 或原生接触）已施加约束且未把折叠域误当柔性无序链处理。
2. **单链/短试跑物理合理性与非渗流浓度预检**：对参考构建体跑短程单链或稀溶液试跑（如 $50\text{–}200\text{ ns}$），检查势能有限无爆炸、温度稳定，且无序区回转半径 $R_g$ 处于合理无序链范围（而非瞬间坍缩成致密死球或完全僵直）；同时精确核算多链盒子的真实链摩尔浓度（$c = N / (V \cdot N_A)$）与残基体积分数，确保体系未处于密堆积全盒渗流死团（最大团簇占比恒为 $1.0$ 而丧失液滴成核/解离动态分辨率），超限则扩大盒边长或改用 Slab 直接共存几何。积分步长与力场匹配（`CALVADOS` 默认 $10\text{ fs}$；`OpenABC` 常用 $10\text{ fs}$，经稳定性验证后谨慎选用）。
3. **吞吐率实测与总墙钟预算核算**：在目标单卡上实测 `steps/s`（$\mu\text{s/h}$），据此反推总臂数 $\times$ 重复数 $\times$ 单轨时长在可用 GPU 卡数上的真实总耗时，确保留出平衡丢弃段与后处理时间。多卡并行前先运行 `nvidia-smi` 核查空闲设备，避开已有高负载卡。

## 3. 执行对照模拟与复现留痕

- **匹配对照与净电荷解耦设计**：每次机制检验至少包含参考构建体与单因素改变的匹配对照（如区段缺失、电荷块突变、同组成随机打乱序列 `scrambled`、高盐静电屏蔽对照或未修饰 vs `SEP`/`TPO` 磷酸化态）。**当待测点突变改变了整链净电荷（如带电簇 `E/D→A` 或 `R/K→A`）时，必须同步配对保持整链净电荷与氨基酸组成完全不变的局部/全段序列排布打乱对照（charge-preserving shuffle）**，以剥离整链同号静电排斥能改变与局部基序接触贡献。正式定稿判别每个条件至少运行 $\ge 2\text{–}3$ 条不同随机种子与独立初态构象的重复轨迹。
- **调用规范**：
  - 选用 **CALVADOS 2 / 3 / pCALVADOS2 / C2RNA** 时，读取 [references/calvados-workflow.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/condensate-cg-md/references/calvados-workflow.md) 获取 `Config`、`Components`、多域 `domains.yaml` 约束与 `SlabAnalysis` 代码模板。
  - 选用 **Mpipi / HPS-Urry / HPS-KR / MOFF** 时，读取 [references/openabc-hps-mpipi.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/condensate-cg-md/references/openabc-hps-mpipi.md) 获取 `OpenABC` 构建拓扑、盐浓度转 $\lambda_D$、多链入盒与 OpenMM CUDA 运行模板。
- **中途检查点与续跑**：开启周期性 `.chk` / `.xml` 状态保存与日志输出；单臂超时或数值发散时单独记录状态并诊断，不用损坏轨迹混入统计。

## 4. 平衡判读、统计不确定性与交付

1. **去平衡与自相关误差估计**：丢弃初始弛豫段（通常前 $20\%\text{–}30\%$，并通过势能、最大团簇尺寸或 Slab 密度剖面随时间收敛曲线核实），在生产稳态区间采用分块自举（moving-block bootstrap）或 `calvados.BLOCKING` 计算均值与 $95\%$ 置信区间；单条轨迹的相邻帧不作为独立样本。
2. **证据边界说明**：残基级每残基一珠模型反映序列化学组成、疏水/芳族贴纸与平均场静电驱动的构象与凝聚趋势；涉及折叠域原子级特异结合界面、显式二价金属配位或全原子氢键网络的问题，在结论中明确标明残基级分辨率边界。
3. **标准交付物**：保存参数与软件版本清单（`methods.json`，含力场名、参数表路径与 SHA-256、温度、离子强度、盒子尺寸、链数、步长、总采样时长与丢弃比例）、各臂原始与汇总指标表（`tables/`）、收敛诊断与比较图（`figures/`：回转半径/团簇时间序列、区段接触热图或差值图、Slab 轴向密度剖面）及运行状态清单（`status.json`、`manifest.json`）。
