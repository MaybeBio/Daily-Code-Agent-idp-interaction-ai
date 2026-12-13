---
name: gin
description: 查询 GIN（Grammars Inferred using NARDINI+，Cell 2025 人类 IDRome 分子语法资源）：IDR 的 GIN 语法簇归属、90 维 NARDINI+ 成块/组成 Z-score 向量（ZSV）、坐标、HPA 定位与 GO 注释，支持单蛋白与百/千级候选批量查询。
metadata:
  skill_level: operation
---

# GIN 查询能力

GIN 是 Ruff, King et al. (*Cell* 2025) 对人类蛋白质组 24,508 条预测 IDR（长度 ≥ 30 aa）的分子语法资源：每条 IDR 含 90 维 NARDINI+ Z-score 向量（ZSV，由 36 维残基对序列成块度特征与 54 维组成特征构成，基于 $10^5$ 次置乱零模型计算），并归入 30 个 GIN 语法簇。数据来自 GitHub 仓库 `kierstenruff/RUFF_KING_Grammars_of_IDRs_using_NARDINI-` 的 `general_data/`。

在 `env="llps-cpu"` 或 `env="bio-core"` 运行 `scripts/gin_query.py`，输出单行 JSON。脚本使用 `--data-dir` 指定的目录，默认读取 `$PHASEAGENT_DATALAKE_ROOT/gin`。`download` 会复用已有表，目录只读时把缺表下载到临时缓存。隔离模式下，依赖临时缓存的下载和查询放在同一次 Bash 调用里。

```bash
# 第一步：下载到本地缓存（含 90 维 ZSV 表，支持共享缓存与镜像回退）
"$PYTHON" "$SKILL_DIR/scripts/gin_query.py" download --data-dir "$DATA" --zscores

# 第二步：单蛋白查询（附带 36 维成块度 + 54 维组成显著特征摘要）
"$PYTHON" "$SKILL_DIR/scripts/gin_query.py" idrs --data-dir "$DATA" --uniprot P35637 --with-zscores --with-sequence

# 第三步：百/千级候选池秒级批量筛查（一次加载表，全量结果写出 TSV/JSON）
"$PYTHON" "$SKILL_DIR/scripts/gin_query.py" batch --data-dir "$DATA" \
  --input candidates.tsv --id-col uniprot --with-zscores --out gin_grammar_screen.tsv

# 簇级汇总
"$PYTHON" "$SKILL_DIR/scripts/gin_query.py" clusters --data-dir "$DATA"
"$PYTHON" "$SKILL_DIR/scripts/gin_query.py" cluster --data-dir "$DATA" --number 28
```

## 使用与解释规则

- **两类 ZSV 特征分开解读**：`--with-zscores` 自动把 90 维特征拆成 **36 维成块排布特征**（8 类残基组 `pol/hyd/pos/neg/aro/ala/pro/gly` 的同源与异源线性分块 $z$-score，如 `pos-neg` 正高值代表强正负电荷成块）与 **54 维组成特征**。不能只看整条蛋白的全局氨基酸平均比例而忽略局部 block 语法。
- **`cluster 0` 与未收录序列的边界**：
  - `cluster 0` 表示未分配（离全部 30 个质心较远，共 561 条），保留未分配语义，不写作“第 0 簇语法”。
  - `not_in_gin_human_idrome` 表示该蛋白无 ≥ 30 aa canonical 预测 IDR、属特定剪接异构体/突变体或非人源序列；**不得据此判定无相分离潜力**，须结合结构域多价性注释，并对实际序列调用 `seq-properties` 计算模块级理化与成块统计量。
- **簇富集注释不等同单蛋白实验定位**：HPA Location 与 GO MF/BP 为论文簇级统计富集注释，单蛋白定位以 HPA/UniProt 实测证据为准。
- **展示与下游交接**：百条级候选池用 `batch --with-zscores --out` 产出的汇总表作为第一级序列语法证据；仅对缩圈后的重点候选再按需进入 `phase-separation-region` 或 `idr-pair-interactions` 做精细区段与二维矩阵定位。
