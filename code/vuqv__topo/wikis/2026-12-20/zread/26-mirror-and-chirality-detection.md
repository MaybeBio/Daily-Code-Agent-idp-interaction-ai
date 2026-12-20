

本页记录了 `topo.analysis.mirror`，该后处理分析用于标记当 Cα Gō 轨迹折叠到原生结构的全局镜像中时，基于帧（per-frame）的情况，并给出每条轨迹的判断结论。这是 *Trajectory Analysis* 深度探讨组的第二个入口点：它直接消耗并扩展了 [Native Contact Q Analysis](25-native-contact-q-analysis) 的机制，并将成为那些仅使用 Q 的折叠成功统计数据的重要配套工具。

## 问题：为什么仅凭 Q 对手性视而不见

每残基一个珠子的结构基础模型几乎对手性视而不见。其势能奖励原生 **距离**（接触），但基本上没有项来奖励原生 **手性**：通过平面反射每个坐标会产生一种结构，其键长、接触距离和回转半径（radius of gyration）完全相同，但手性相反。因此，对映体折叠（enantiomeric fold）处于几乎同样深的能量盆地中，链在折叠过程中可能会陷入错误的对应异构体中并保持在那里。至关重要的是，镜像保留了几乎所有的原生接触，因此 Q 值将其读取为折叠（`Q → 1`）——仅仅根据 Q 值，运行结果看起来是原生的，而基于反射的普通 RMSD 对齐会掩盖缺陷。这两个故障模式都以相反的方式扭曲了集合中的折叠/未折叠比例。

Sources: [mirror.py](topo/analysis/mirror.py#L2-L16), [mirror_detection.rst](docs/usage/mirror_detection.rst#L26-L46), [mirror_detection.rst](docs/usage/mirror_detection.rst#L12-L23)

该模块通过 **两个基于参考的、仅限 Cα 的度量标准** 来填补这一空白，它们与 Q 正交，并共同产生一个稳健的每帧镜像标志：

| 度量标准 | 衡量内容 | 反射表现 | 为什么 Q 无法替代 |
|---|---|---|---|
| `Q` | 形成的原生接触比例 | 不变（接触是距离） | 将镜像折叠视为“已折叠” |
| `RMSD_ratio` | 到反射原生与到原生的仅限适当旋转的拟合比 | 镜像 → `≪ 1` | 反射允许的 RMSD 对齐会掩盖它 |
| `K` | 匹配原生局部手性符号的窗口比例 | 镜像 → `0`，原生 → `1` | 读数与接触计数无关 |

Sources: [mirror_detection.rst](docs/usage/mirror_detection.rst#L129-L135), [mirror.py](topo/analysis/mirror.py#L6-L9)

## 模块架构

`topo/analysis/mirror.py`（626 行）被组织为：两个数学度量标准部分、二级结构（SS）段解析部分、组合分类器、轨迹拓扑辅助程序，以及一个 CLI 驱动程序（`python -m topo.analysis.mirror`）——采用与 `native_contacts` 相同的“CLI + 可导入库”结构。它特意复用了 `topo.analysis.native_contacts` 作为 Q 和原生 Cα 几何结构的单一事实来源（`load_universe`、`reference_residue_geometry`、`build_native_contacts`、`fraction_native_contacts`），并使用 topo 的链/残基映射辅助程序（`_norm_chain`、`get_residue_mapping`）以及 `topo.utils.external.run_stride` 进行二级结构检测。

Sources: [mirror.py](topo/analysis/mirror.py#L52-L61), [mirror.py](topo/analysis/mirror.py#L27-L31), [__init__.py](topo/analysis/__init__.py#L14-L22)

所有原子态的 `pdb_file` 是 **原生几何结构的单一事实来源**：其 Cα 坐标定义了 RMSD 参考，其重原子定义了原生接触，且其 STRIDE 输出定义了 SS 骨架。每帧工作仅涉及 CG 轨迹：

```mermaid
flowchart TB
    PDB["All-atom reference PDB<br/>(single source of truth)"]
    TRAJ["CG trajectory .dcd<br/>+ optional .psf"]

    subgraph REF["Reference-side setup (once)"]
        CA["ca_native via reference_residue_geometry"]
        SS["STRIDE / segments file<br/>to SS endpoints and SS residue set"]
        NC["build_native_contacts<br/>heavy-atom pairs and dnat"]
    end

    PDB --> CA
    PDB --> SS
    PDB --> NC
    CA --> REFS["native_c, reflected_c, chi_ref"]

    subgraph FRAME["Per-frame scoring loop"]
        POS["frame Cα positions"] --> M1["aligned_rmsd vs native_c and reflected_c"]
        POS --> M2["fraction_native_contacts gives Q"]
        POS --> M3["pos at endpoints, local_chirality gives K"]
    end

    TRAJ --> POS
    REFS --> M1
    REFS --> M3

    subgraph OUT["Classification and output"]
        CLS["classify_mirror"]
        CSV["mirror.csv, 7 columns"]
        SUM["tail summary and TRAJECTORY_MIRROR"]
    end

    M1 --> CLS
    M2 --> CLS
    M3 --> CLS
    CLS --> CSV
    CLS --> SUM
```

Sources: [mirror.py](topo/analysis/mirror.py#L489-L553), [mirror.py](topo/analysis/mirror.py#L563-L576)

公共 API 在包级别导出（`from topo.analysis import ...`），包括：`kabsch_proper`、`mirror_rmsd`、`local_chirality`、`chirality_agreement`、`segment_endpoints_from_stride`、`segment_endpoints_from_file`、`classify_mirror`。

Sources: [__init__.py](topo/analysis/__init__.py#L14-L36)

## 度量标准 1 —— 镜像敏感 RMSD

每个帧被拟合到 **两个参考上**：(a) 居中的原生 Cα 几何结构，以及 (b) 单个笛卡尔轴取反后的显式反射副本。拟合是 **仅限适当旋转的 Kabsch**（Proper-rotation-only Kabsch）：在协方差 `H = XᵀT` 的 SVD 之后，最后一个对角线条目由 `d = sign(det(V·Wᵀ))` 修正，因此 `R = V·diag(1,1,d)·Wᵀ` 总是满足 `det R = +1`。该修正 **至关重要** —— 若在拟合中允许非正常旋转（improper rotation），会静默吸收反射并将镜像映射到原生上，从而破坏整个测试。反射 *仅* 通过否定轴（`det = −1` 映射）引入，从不通过对齐引入。由于适当旋转的拟合会自由重新定向，因此反射轴的选择（`--reflect-axis`，默认为 `x`）不会影响结果。

Sources: [mirror.py](topo/analysis/mirror.py#L80-L94), [mirror.py](topo/analysis/mirror.py#L111-L132), [mirror_detection.rst](docs/usage/mirror_detection.rst#L57-L91)

> [!TIP]
> 在审查或移植此代码时，请将 `kabsch_proper` 中的 `diag(1, 1, d)` 决定因素修正视为该方法的核心不变式：第 4 个单元测试直接断言对于原生和反射目标，返回的旋转 `det ≈ +1`。省略它会重新引入标准 RMSD 的反射盲区。

每帧输出是对称的：`(rmsd_native, rmsd_reflected)`，镜像折叠产生的 `rmsd_reflected < rmsd_native`。在循环之外预计算居中的原生和反射参考；每帧工作包括一个居中步骤、两个 Kabsch 拟合和两个 RMSD 减少操作。

Sources: [mirror.py](topo/analysis/mirror.py#L539-L541), [mirror.py](topo/analysis/mirror.py#L563-L566), [mirror.py](topo/analysis/mirror.py#L97-L108)

## 度量标准 2 —— 手性比例一致性 K

手性被量化为 **局部** 量。二级结构元素（长度 ≥ `min_seg_len` = 4 的螺旋和折叠）的起始和结束 Cα 坐标被打平并排序成一个有序折线 `P` —— 故意包含连接子向量，从而捕获整个 SS 骨架的手性，而不仅仅是元素内部。对于键向量 `v_k = P[k+1] − P[k]`，每个窗口获取归一化符号三元积：

```
chi_i = ((v_i × v_{i+1}) · v_{i+2}) / (|v_i| |v_{i+1}| |v_{i+2}|)  ∈ [−1, 1]
```

该伪标量在适当旋转和平移下是不变的，在反射下变号（`chi(reflect(P)) = −chi(P)`）—— 正是 RMSD 比率无法直接看到的两个属性。对帧与原生手性符号进行比较得出每帧 **比例一致性 (K)**：匹配原生符号的窗口比例。`K → 1` 是原生手性；`K → 0` 是镜像。分母通过 `eps = 1e-8` 进行保护，因此重合端点不会产生 NaN。

Sources: [mirror.py](topo/analysis/mirror.py#L138-L176), [mirror.py](topo/analysis/mirror.py#L179-L189), [mirror_detection.rst](docs/usage/mirror_detection.rst#L96-L128)

几何不变性在单元测试中得到了直接执行（第 5-6 号测试）：`local_chirality(reflect(P)) == −local_chirality(P)`，且在适当旋转下相等。

Sources: [test_mirror.py](tests/test_mirror.py#L87-L99)

## SS 端点解析：三向优先级

SS 端点（用于 K）和完整的 SS *残基集*（用于默认的 SS-only Q）都遵循相同的优先级链：显式 `--segments` 文件 → 预计算 `--stride` 输出 → 在参考上自动运行 STRIDE。STRIDE 路径解析固定的列 `LOC` 记录（`LOC AlphaHelix MET 1 A ... MET 13 A`），仅保留 helix/strand 记录，丢弃短于 `min_len` 的元素，并通过 topo 的 `(chain, resid) → 0-based index` 映射将每个 1-based 残基编号映射为 0-based 珠子索引 —— 与 `native_contacts.py` 约定相同，且支持多链。两个 `ValueError` 防御机制覆盖了退化输入：少于 2 个 SS 段（< 4 个端点）使得手性未定义，而零个 SS 残基使得 SS-only Q 未定义。

```mermaid
flowchart TD
    START["resolve_segment_endpoints or resolve_ss_residues"]
    START -->|"--segments given"| SEGFILE["segment_endpoints_from_file<br/>1-based 'label start end' lines"]
    START -->|"--stride given"| LOC["segment_endpoints_from_stride<br/>fixed-column LOC record parsing"]
    START -->|"neither"| RUNSTRIDE["run_stride on reference PDB<br/>TOPO_STRIDE then PATH then vendored"]
    RUNSTRIDE --> LOC
    SEGFILE --> MAP["chain, resid to 0-based bead index<br/>via get_residue_mapping"]
    LOC --> MAP
    MAP --> GUARD["sorted endpoints of at least 4 points<br/>or sorted SS residue set"]
```

Sources: [mirror.py](topo/analysis/mirror.py#L195-L233), [mirror.py](topo/analysis/mirror.py#L236-L271), [mirror.py](topo/analysis/mirror.py#L281-L342), [external.py](topo/utils/external.py#L1-L14)

注意此处的不对称性：端点辅助程序仅保留每个元素的 *两个端部*（用于手性折线），而配套的残基辅助程序（`segment_residues_from_stride` / `_from_file`）扩展了每个 `[start, end]` 范围以返回元素内部的 *每个* 残基 —— 相同的解析，不同的集合。显式段文件在两种情况下都使用单链 `1..n_residues` 约定；多链结构应改用 STRIDE。

Sources: [mirror.py](topo/analysis/mirror.py#L274-L280), [mirror.py](topo/analysis/mirror.py#L312-L327)

## 组合的每帧分类器

每帧 `is_mirror` 标志需要 **三个信号一致** —— 折叠、手性反转，且对反射参考有明显的更好拟合：

```
is_mirror = (Q > q_fold) & (K < k_thresh) & (RMSD_ratio < rmsd_ratio_thresh)
          = (Q > 0.5) & (K < 0.3) & (RMSD_reflected/RMSD_native < 0.9)   # defaults
```

每个门控（gate）都有明确的排除目的：`Q > 0.5` 将 *错误手性的塌陷* 与未折叠的线圈区分开来（未折叠的帧是无序的，而不是“镜像”）；`K < 0.3` 要求大多数局部转向与原生符号不一致；而基于 **比率**（而非单纯的 `RMSD_reflected < RMSD_native`）的门控要求反射拟合至少紧凑约 10%，因此接近的帧不会被标记。比率分母由 `eps = 1e-12` 向下取整，所有三个阈值均可通过 CLI 调整。

Sources: [mirror.py](topo/analysis/mirror.py#L348-L365), [mirror_detection.rst](docs/usage/mirror_detection.rst#L138-L159), [test_mirror.py](tests/test_mirror.py#L116-L133)

## CLI 参考：`python -m topo.analysis.mirror`

```bash
python -m topo.analysis.mirror \
    -r reference.pdb \          # all-atom reference (native Cα + STRIDE source)
    -f traj/traj.dcd \          # CG trajectory to score
    -o mirror.csv \             # combined output CSV
    [-p traj/traj.psf] \        # CG topology (optional)
    [-s stride.dat | --segments seg.txt] \
    [--reflect-axis x] [-b start] [-e end]
```

| 标志 | 类型（默认值） | 含义 |
|---|---|---|
| `-r` / `--reference` | str (必填) | 全原子参考：原生 Cα、原生接触 (Q)、STRIDE 源 |
| `-f` / `--dcd` | str (必填) | 要评分的 CG 轨迹 |
| `-o` / `--output` | str (必填) | 输出 CSV 路径（父目录已创建） |
| `-p` / `--psf` | str (可选) | CG 拓扑；如果省略，则从参考 PDB 派生出仅含 Cα 的拓扑 |
| `-s` / `--stride` | str (可选) | 预计算的 STRIDE `LOC` 输出 |
| `--segments` | str (可选) | 显式 `label start end` 段文件（1-based）；优先级高于 STRIDE |
| `--reflect-axis` | x/y/z (`x`) | 为反射参考取反的轴 |
| `--min-seg-len` | int (`4`) | 保留用于手性的最小 SS 元素长度 |
| `-b` / `-e` | int (`0` / `-1`) | 帧范围 `[start, end)`，支持负索引 |
| `--cutoff` / `--local-separation` / `--tolerance` | `4.5` / `3` / `1.2` | 原生接触定义，与 `native_contacts` 相同 |
| `--q-ss-only` | bool (`True`) | 仅计算两个残基均在 SS 元素内的接触的 Q 值 |
| `--q-fold` / `--k-thresh` / `--rmsd-ratio` | `0.5` / `0.3` / `0.9` | 分类器阈值 |
| `--summary-last-frames` | int (`133`) | 用于轨迹判断结论的尾部窗口 |

Sources: [mirror.py](topo/analysis/mirror.py#L421-L475), [mirror_detection.rst](docs/usage/mirror_detection.rst#L244-L305)

两个值得显式化的 CLI 语义。首先，此处的 **Q 默认情况下仅限 SS** (`--q-ss-only True`)：接触仅在两个残基位于定义 K 的相同螺旋/链内时才计算，从而专注于折叠的 SS 核心；传入 `--q-ss-only False` 可恢复全分子定义 —— 两者给出的 *绝对* Q 值不同，而 K 和 RMSD 比率不受影响。其次，驱动程序断言 **一珠一残** 模型（`n_beads == n_res`），若 CG 轨迹和参考不匹配则引发 `ValueError`。

Sources: [mirror.py](topo/analysis/mirror.py#L455-L460), [mirror.py](topo/analysis/mirror.py#L501-L522), [mirror_detection.rst](docs/usage/mirror_detection.rst#L306-L316), [mirror.py](topo/analysis/mirror.py#L544-L550)

## 阅读输出：CSV 模式与轨迹判断结论

每帧写入一行，包含七个列 —— `Frame, Q, K, RMSD_native, RMSD_reflected, RMSD_ratio, is_mirror`。捆绑文档中的示例：帧 `26665`，`Q=0.694, K=0.091, RMSD_native=11.98, RMSD_reflected=5.34, RMSD_ratio=0.446, is_mirror=True`。控制台还会打印全运行的镜像帧比例和基于尾部的判断结论。

Sources: [mirror.py](topo/analysis/mirror.py#L578-L590), [mirror_detection.rst](docs/usage/mirror_detection.rst#L319-L341)

**轨迹判断结论** 不是逐帧标志的简单计数：它在 *最后* `--summary-last-frames` 帧（默认为 133）上取每个信号的平均值，并将 **尾部平均值** 重新通过相同的三个阈值进行限制 —— `mean Q > 0.5 ∧ mean K < 0.3 ∧ mean RMSD_ratio < 0.9 → TRAJECTORY_MIRROR`。尾部的两个设计理由都是刻意的：早期轨迹通常是未折叠的，因此在仍为线圈时判断手性会稀释判断结论；且窗口按 **帧数而非纳秒** 指定，因为写入 CG `.dcd` 的时间步长通常是不可靠的占位符。在所有情况下，CSV 中的 `is_mirror` 列都是权威的逐帧输出。

Sources: [mirror.py](topo/analysis/mirror.py#L592-L621), [mirror_detection.rst](docs/usage/mirror_detection.rst#L212-L238)

### 实例：来自 CG 运行的镜像

捆绑的测试用例最终构象在无反射的拟合下叠加在原生结构上时，视觉上显得有些错误，但数字更加明确：

![Native vs mirror-image Cα folds](https://github.com/vuqv/topo/blob/main/docs/usage/img/mirror.png?raw=true)

| 度量标准 | 值 | 解读 |
|---|---|---|
| `Q` (SS-only) | `0.679` | 已折叠（> 0.5）；仅凭 Q 会将其称为原生 |
| `K` | `0.000` | 每个局部转向均反转 |
| `RMSD_native` | `10.93 Å` | 原生上的仅限适当旋转拟合 |
| `RMSD_reflected` | `8.41 Å` | 反射原生上的拟合更紧凑 |
| `RMSD_ratio` | `0.769` | `< 0.9` — 反射参考显然更好 |
| `is_mirror` | `True` | 满足所有三个条件 |

这正是该分析旨在防范的故障模式：**按接触折叠，按手性错误**。

Sources: [mirror_detection.rst](docs/usage/mirror_detection.rst#L162-L209)

## 用于自定义流水线的 Python API

对于导入驱动的分析，所有核心函数都是可导入的；`build_cg_universe` 通过从参考 PDB 派生出仅含 Cα 的拓扑来处理 PSF 可选的情况（`mda.Merge(ca).load_new(dcd)`），因为 DCD 仅携带坐标。`resolve_frame_range` 实现了支持负索引的 Python 风格 `[start, end)`。

```python
from topo.analysis import mirror_rmsd, local_chirality, chirality_agreement, classify_mirror
from topo.analysis.mirror import build_cg_universe
from topo.utils.external import run_stride
from topo.analysis import reference_residue_geometry
from topo.analysis.native_contacts import load_universe
from topo.utils.nonbonded import get_residue_mapping

u_ref = load_universe("reference.pdb")
ca_native, _ = reference_residue_geometry(u_ref)
key_to_index, _, _ = get_residue_mapping(u_ref)
endpoints = segment_endpoints_from_stride(run_stride("reference.pdb"), key_to_index)
chi_ref = local_chirality(ca_native[endpoints])

u_cg = build_cg_universe("reference.pdb", "traj/traj.dcd")   # psf optional
for ts in u_cg.trajectory:
    pos = u_cg.atoms.positions
    rn, rr = mirror_rmsd(pos, ca_native)
    K = chirality_agreement(local_chirality(pos[endpoints]), chi_ref)[0]
    # ... collect rn, rr, K, Q, then classify_mirror(Q, K, rn, rr)
```

| 函数 | 作用 | 返回 |
|---|---|---|
| `kabsch_proper(mobile, target)` | 仅限适当旋转的拟合 (`det = +1`) | 旋转后的坐标 |
| `mirror_rmsd(ca_frame, ca_native, axis)` | 双向参考 RMSD | `(rmsd_native, rmsd_reflected)` |
| `local_chirality(points)` | 归一化符号三元积 | `(M−3,)` 或 `(n_frames, M−3)` |
| `chirality_agreement(chi_frames, chi_ref)` | 符号匹配比例 | 每帧 `(n_frames,)` |
| `classify_mirror(Q, K, rn, rr, ...)` | 向量化 3 门控规则 | `(rmsd_ratio, is_mirror)` |
| `build_cg_universe(ref, dcd, psf)` | 带拓扑回退的轨迹 Universe | `mda.Universe` |

Sources: [mirror_detection.rst](docs/usage/mirror_detection.rst#L344-L382), [mirror.py](topo/analysis/mirror.py#L371-L386), [mirror.py](topo/analysis/mirror.py#L389-L402)

## 验证：确定性测试套件

`tests/test_mirror.py` 无需模拟运行：合成原生参考是来自固定种子的随机 Cα 坐标，通过精确生成的适当旋转和显式反射算子对属性进行测试，外加一个针对 2 帧 DCD（原生帧，然后是反射帧）的端到端 CLI 冒烟测试。完整的映射：

| 测试 | 属性固定 | 断言 |
|---|---|---|
| `test_identity_native_frame` | #1 | 原生帧：`rmsd_native ≈ 0 < rmsd_reflected` |
| `test_proper_rotation_invariance` | #2 | 旋转后的 R 依然以 `rmsd_native ≈ 0` 拟合原生 |
| `test_mirror_frame` | #3 | 反射帧：`rmsd_reflected ≈ 0 < rmsd_native` |
| `test_kabsch_is_proper` | #4 | 两个目标的拟合旋转均为 `det ≈ +1` |
| `test_chirality_sign_flip` | #5 | `chi(reflect(P)) == −chi(P)` |
| `test_chirality_rotation_invariance` | #6 | 在适当旋转下手性不变 |
| `test_K_native_and_mirror` | — | 原生为 `K == 1`，反射为 `K == 0` |
| `test_classifier_sanity` / `_rmsd_ratio_gate` | #7 | 3 门控规则 + 接近平局的不标记行为 |
| `test_too_few_segments_raises` | #8a | < 2 个 SS 段引发 `ValueError` |
| `test_degenerate_bond_guarded` | edge | 重合端点保持有限的 `chi` |
| `test_cli_end_to_end` | e2e | CSV 架构；第 0 行原生样式，第 1 行镜像样式 |

Sources: [test_mirror.py](tests/test_mirror.py#L1-L40), [test_mirror.py](tests/test_mirror.py#L43-L110), [test_mirror.py](tests/test_mirror.py#L116-L153), [test_mirror.py](tests/test_mirror.py#L172-L216)

> [!TIP]
> 端到端 CLI 测试是提供格式化输入的便捷模板：一个每残基一个 `CA` 的最小 PDB、一个带有 1-based `label start end` 行的三行段文件，以及一个通过 `topo.analysis.mirror` 自身的加载器写入的两帧 DCD。在信任任何基于解释的指标之前，先以这种方式复现原对镜像对比作为一致性检查。

## 工作流集成与解读

预期工作流是对现有 Q 管道的低成本附加：(1) 运行折叠模拟并对 Q 进行评分；(2) 检查手性后再信任较高的 Q 值，使用 `python -m topo.analysis.mirror -r reference.pdb -f traj/traj.dcd -o mirror.csv`；(3) 进行解读 —— 真正的原生运行具有 `K → 1` 和 `RMSD_native < RMSD_reflected`，而镜像运行具有高 Q、`K → 0`、`RMSD_ratio < 0.9` 和 `TRAJECTORY_MIRROR = True`；(4) 在估计折叠/未折叠比例时使用判断结论来清理统计数据，这样镜像伪影既不会被算作原生成功，也不会被基于反射的 RMSD 算作严重未折叠。

Sources: [mirror_detection.rst](docs/usage/mirror_detection.rst#L385-L404)

对于更广泛的背景，请将此页面与相邻目录条目一起阅读：底层接触机制和 Q 定义在 [Native Contact Q Analysis](25-native-contact-q-analysis) 中；为什么力场允许这种伪影在 [Gō-like Energy Function](8-go-like-energy-function) 和 [Contact Matrix Construction](9-contact-matrix-construction) 中有记载；基于脚本的对应部分位于 [Analysis Script Library](27-analysis-script-library)，扩展的导入模式在 [Python API Usage](30-python-api-usage) 中。
