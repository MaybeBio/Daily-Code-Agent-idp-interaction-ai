# 工具用法

本 Skill 提供两个纯本地计算脚本，均在 `env="llps-cpu"` 下运行，不绑定特定仓库路径。

## 1. 单序列 / 少量区段全景与窗口剖面（`seq_panorama.py`）

```bash
"$PYTHON" "$SKILL_DIR/scripts/seq_panorama.py" --input constructs.fasta --format json --out panorama.json
```

支持 `--seq`、`--profiles`、`--format json|md`。多记录 FASTA 返回 `results` 数组，保留输入 header 首 token；非标准残基显式报 `invalid_sequence`；不适用的 `κ` 输出 `null` 与 `kappa_note`。

### 窗口结果与绘图

`--profiles --format json` 输出 `panorama.profiles` 下的 `hydropathy`、`ncpr` 和 `sigma` 数组。横轴读取同一记录的 `profile_positions`（相对于输入序列的 1-based 窗口中心，`profile_window_length` 为 5，步长为 1，仅保留完整窗口，排除首尾零填充）。天然连续切片按起点偏移到原蛋白坐标，缺映射或未计算范围留白。

## 2. 百/千条候选模块切分与成块语法批量画像（`idr_grammar_screen.py`）

适用于对数十至上千条候选蛋白（含非人源、剪接异构体、突变体或 `gin` 未收录蛋白）从纯序列角度推断相分离物理架构，无需重型二维互作矩阵：

```bash
# 推荐：传入全长 FASTA 与 1-based 模块边界表（区分连续 IDR 与折叠结构域）
"$PYTHON" "$SKILL_DIR/scripts/idr_grammar_screen.py" \
  --fasta candidates.fasta \
  --modules candidate_modules.tsv \
  --min-idr-len 30 \
  --n-scrambles 500 \
  --out idr_grammar_screen.tsv
```

`candidate_modules.tsv` 含表头：`accession`、`module_type`（如 `IDR` 或 `folded_domain`）、`start`、`end`（均为 1-based 闭区间）、可选 `label` 与 `source`（如 `MobiDB-lite`、`InterPro`）。若输入 FASTA 本身已是切好的连续 IDR 片段，可省略 `--modules`（输出会显式标记 `input_scope="whole_record_treated_as_single_region"`）。

输出指标与含义：
- **解析聚合物参数**：`fcr`、`ncpr`、`kappa`（局部电荷分块度）、`scd`（序列电荷装饰度，负大值提示显著异种电荷吸引分块）、`omega`、`aromatic_fraction`、`aromatic_spacing_cv`（芳香族残基间距变异系数，低值提示均匀分散的 sticker-spacer 排布）、`arg_lys_ratio`、`qn_gs_fraction`、`rg_gr_dipeptide_count`。
- **同组成打乱成块度 $z$-score（`block_zscores`）**：对 8 类残基组（`pol/hyd/pos/neg/aro/ala/pro/gly`）计算同源分块（如 `pos-pos`、`aro-aro`、`pol-pol`）与异源分离分块（如 `pos-neg`、`pol-aro`、`pos-aro`）相对 `n_scrambles` 次同组成随机打乱序列的标准化偏差。例如 `pos-neg >= 2.0` 提示显著正负电荷 block 分离；`aro-aro <= 0` 且芳香比例高提示芳香残基较随机/均匀分布而非聚成疏水团块。
- **架构归类（`architecture_tags`）**：汇总 `folded_domain_plus_idr_modular`、`charge_block_polyampholyte`、`polyelectrolyte_heterotypic_candidate`、`aromatic_sticker_spacer_idr`、`rg_aromatic_idr`、`polar_low_complexity_idr`、`folded_domain_without_long_idr` 等物理模式标签供下游假设与机制分类复用。
