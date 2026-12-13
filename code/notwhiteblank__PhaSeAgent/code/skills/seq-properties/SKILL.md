---
name: seq-properties
description: 用 localCIDER 与向量化置乱零模型描述蛋白/IDR 的序列组成、理化性质、电荷分离度（κ/SCD）及残基对成块语法（blockiness z-scores），支持单序列精细剖面与百/千条候选按模块批量物理架构推断；这些描述量不作为独立 LLPS 真值判定。
metadata:
  skill_level: operation
---

# 序列性质与模块成块语法能力

在 `env="llps-cpu"`（含 `localCIDER` 与 `NumPy`）下按分析粒度选用以下两个脚本（详情见 [tools.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/seq-properties/references/tools.md)）：

1. **`scripts/seq_panorama.py`（单序列或少量区段的完整理化参数与线性窗口剖面）**：
   支持 `--seq`、多记录 FASTA `--input`、`--profiles`、`--format json|md`、`--out`。
2. **`scripts/idr_grammar_screen.py`（面向 1～1,000+ 条候选蛋白的模块切分与成块语法批量画像，秒级完成）**：
   接收 `--fasta` 与可选 `--modules`（1-based 连续 IDR 与折叠域边界表），对每条连续 IDR 计算解析聚合物物理量（`FCR`、`NCPR`、`SCD`、`κ`、`Ω`、芳香族密度与间距变异系数 `aromatic_spacing_cv`、`R/(R+K)`、`Q/N/G/S` 比例、`RG/GR` 二肽计数）以及基于 `n_scrambles` 次同组成随机打乱零模型的 8 类残基组成块度 $z$-score（如 `pos-neg`、`aro-aro`、`pol-pol`），输出模块级物理架构标签（`architecture_tags`）。

## 物理分析铁律（优先调用现成脚本、严禁全长混算与方向混淆）

- **优先直接调用 `scripts/idr_grammar_screen.py`**：批量评估数十至上千条候选蛋白的模块与成块语法时，直接运行本技能已验证的 `scripts/idr_grammar_screen.py`（传入 `--fasta` 与 `--modules`），**不要绕过现成脚本自行手写一套未校准的置乱或归类脚本**。
- **先拆模块再算语法，并正确处理结构骨架蛋白**：多结构域蛋白必须先结合 `idr-prediction`（MobiDB-lite 等）与结构域注释（UniProt/InterPro）把**折叠结构域**与**连续 IDR** 分开（传入 `--modules` 或仅切出真实连续 IDR）。严禁在整条全长蛋白上直接算全局 `|NCPR|`/`FCR`（折叠核会稀释局部带电 block），也严禁把疏水/电荷滑窗无差别扫过球状折叠结构域核心。对于角蛋白/中间丝杆（IF rod，如 PF00038）及胶原三螺旋蛋白，须整体归为 `cytoskeletal_or_structural_filament_reference`，**严禁在扣除杆状区后把其两端的甘氨酸富集尾区机械判为 `IDR_dominant` 液滴驱动蛋白**。
- **区分成块度 $z$-score 的正负物理方向**：`z(pos-neg) > 0` 代表正负电荷显著成块分离；但对芳香族残基（F/W/Y），**`z(aro-aro) < 0`（及低间距变异系数 `aromatic_spacing_cv`）代表均匀分散的 sticker-spacer 排布（促液-液相分离），而 `z(aro-aro) > 0`（如 $\ge 1.5$）代表芳香族聚集成团（反而偏向固相聚集）**——严禁仅凭无方向 $p$ 值将芳香聚团与均匀分散混为一谈。判断语法时结合人源 `gin`（预计算 90 维 ZSV）与 `idr_grammar_screen.py`，**严禁自行拍脑袋发明未校准的固定窗口布尔硬门槛并套用于全候选池**。
- **两级计算尺度边界**：几百条蛋白规模的纯序列物理结构推断直接用 `gin` + `idr_grammar_screen.py` 秒级完成；无需、也不应在几百条粗筛池上全量跑重型二维窗口矩阵与置乱检查点（`idr-pair-interactions` 留给缩圈后的重点候选或明确配对机制问题）。
- **物理描述不冒充相分离定论**：`κ`、`SCD`、成块 $z$-score、Das–Pappu 状态区与 `architecture_tags` 回答的是“若发生多价组装，其潜在物理驱动模式是什么”，不能单独替代相分离倾向模型（`phase-separation-predict`）或实验相图证据。

## 展示结果

单个或少量构建体用表或配对点图对比关键物理量；展示局部电荷或疏水性沿序列变化时运行 `seq_panorama.py --profiles --format json` 按核验坐标绘图；百条级候选池用 `idr_grammar_screen.py --out grammar_screen.tsv` 汇总各物理架构类别的分布与代表性模块参数。
