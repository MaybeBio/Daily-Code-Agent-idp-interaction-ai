---
name: omim
description: 查询 OMIM 人类孟德尔遗传条目：MIM 号、标题、基因-疾病对应。先用 download 子命令下载 NCBI 公开镜像 mim2gene_medgen，再调用 scripts/omim_query.py 查询；文本检索经 E-utilities 直接查 API。omim.org 官方全量表需注册后手动下载。
metadata:
  skill_level: operation
---

# OMIM 查询能力

OMIM 官网无开放 API（API key 需申请），但 NCBI 提供两条公开通道：
E-utilities 的 `db=omim`（条目号+标题）与 FTP 镜像 `mim2gene_medgen`
（MIM↔Entrez Gene 映射，每日更新）。本 Skill 一个脚本
`scripts/omim_query.py`（依赖 python3 + requests），输出单行 JSON，
退出码 0 成功、1 失败、2 输入错误。**首次使用先 download。**

```bash
# 第一步：下载公开映射表（一次即可，之后可重复使用/定期刷新）
"$PYTHON" "$SKILL_DIR/scripts/omim_query.py" download --data-dir "$DATA"
# 文本检索 OMIM 条目（直接查 API）
"$PYTHON" "$SKILL_DIR/scripts/omim_query.py" search --term "marfan syndrome" --limit 10
# 基因 → MIM 条目（本地映射表 + API 标题）
"$PYTHON" "$SKILL_DIR/scripts/omim_query.py" gene --symbol FBN1 --data-dir "$DATA"
# MIM 号 → 条目 + 基因链接
"$PYTHON" "$SKILL_DIR/scripts/omim_query.py" mim --number 154700 --data-dir "$DATA"
# 可选：用户从 omim.org 注册下载 genemap2.txt 放入 $DATA 后
"$PYTHON" "$SKILL_DIR/scripts/omim_query.py" genemap2 --gene FBN1 --data-dir "$DATA"
```

使用规则：

- 条目前缀语义：`#` 表型（分子机制已知）、`*` 基因、`%` 表型（机制未知）、
  `+` 并入其他条目。转述时保留前缀含义，不把基因条目写成疾病条目。
- `search` 是 NCBI All Fields 检索，相关疾病可能排在精确标题之前；
  找到目标后用 `mim --number` 核对标题全文，不要只凭 search 排序下结论。
- 完整表型-基因明细（genemap2.txt、morbidmap.txt、phenotypic series）需在
  https://omim.org/static/omim/data/download/ 免费注册并同意条款后手动下载，
  放入 data-dir 即可被 `genemap2` 子命令使用；脚本不会绕过注册，缺文件时
  报 missing_data 并给出手动下载指引。引用 OMIM 内容需遵守其数据使用条款。
- `mim2gene_medgen` 只含映射（MIM↔GeneID↔类型），基因符号经 NCBI Gene
  解析（限人类）；HTTP 错误是来源失败，不是"无对应条目"。
  引用注明 OMIM/NCBI 来源、MIM 号与查询日期。

## 展示条目与映射

文本检索、单个 MIM 号核查或少数基因映射通常用表，列出条目类型、标题、ID 和来源。结果条数说明检索覆盖。需要理解多个基因与表型之间的共用或分叉关系，且已取得并核对相应配对时，可用二部关系图或基因 × 表型矩阵。区分 MIM 条目类型，注明每条边的映射来源及范围。查不到的配对标为未取得支持。检索命中和数据库映射数不用于估计疾病频率、外显率或效应大小。
