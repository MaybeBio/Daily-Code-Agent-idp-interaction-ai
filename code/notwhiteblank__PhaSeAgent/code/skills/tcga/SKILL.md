---
name: tcga
description: 查询 TCGA 癌症基因组数据（经 NCI GDC API）：项目、病例、数据文件检索与下载、基因体细胞突变及病例数；直接调用 scripts/tcga_query.py 查询 API，无需预先下载数据。
metadata:
  skill_level: operation
---

# TCGA 查询能力

数据源是 NCI Genomic Data Commons（https://api.gdc.cancer.gov），TCGA 的 33 个
项目在其内以 `TCGA-*` 项目号组织。本 Skill 只有一个脚本
`scripts/tcga_query.py`（依赖 python3 + requests），输出单行 JSON
（`ok` 为 false 时读 `error.code/message`），退出码 0 成功、1 来源失败、2 输入错误。

```bash
"$PYTHON" "$SKILL_DIR/scripts/tcga_query.py" projects --tcga-only --limit 50
"$PYTHON" "$SKILL_DIR/scripts/tcga_query.py" cases --project TCGA-GBM --limit 20
"$PYTHON" "$SKILL_DIR/scripts/tcga_query.py" files --project TCGA-GBM \
  --data-category "Transcriptome Profiling" --data-type "Gene Expression Quantification"
"$PYTHON" "$SKILL_DIR/scripts/tcga_query.py" download --file-ids <id1,id2> --out-dir <dir>
"$PYTHON" "$SKILL_DIR/scripts/tcga_query.py" mutations --gene BRAF --project TCGA-SKCM --limit 20
```

使用规则：

- 先定项目再查病例/文件；`--project` 用 TCGA 项目号（如 TCGA-LUAD），
  不确定时先跑 `projects --tcga-only`。
- `mutations` 不带 `--project` 时返回全 GDC 的唯一 SSM 记录（同一位点跨项目
  只出现一次）；带 `--project` 时经 ssm_occurrences 聚合出该项目的
  突变病例数并按频次排序。`gene_aa_change` 覆盖多个转录本，报告蛋白突变时
  说明所用转录本或 canonical 名称。
- `files` 返回 file_id/md5sum/file_size；`download` 按 file_id 经 POST /data
  取原始文件，下载后核对大小或 md5。受控数据（access=controlled）无法匿名下载，
  需 dbGaP 授权，报告时区分。
- HTTP 错误或超时是来源失败，不是"无突变/无数据"；空结果先确认基因符号与
  项目号拼写。报告注明 GDC 来源与查询日期，突变坐标为 GRCh38。

## 展示队列和变异

- 项目、病例或文件核查通常用表。需要比较队列构成时，先取得明确范围内的完整病例分类，再用计数条形图。`--diagnosis-contains` 在已返回的病例中筛选，项目总数仍为未筛选总数。
- 比较某项目中查询到的多个变异时，可用排序点图，轴注明是 `case_count` 还是 `occurrences_in_project`，保留检索和输出上限。只有核对转录本并映射到实际蛋白序列后，才用残基坐标画棒棒糖图。聚合基因突变病例数沿用按病例去重的结果。
- 画突变率或病例 × 基因的突变图需要同一项目中可判定的受测病例、明确的分母和完整的病例级变异记录。检查 `ssm_total_unique` 与 `ssm_returned`，脚本的逐变异病例列表最多返回 50 个。项目总病例数与列表缺项分别记录，未覆盖的病例保留未知。表达或生存图需先取得并核对对应测量、样本身份和分析结果，文件索引和 `vital_status` 可用于查找所需输入。
