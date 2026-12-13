# 字段注册表(idr-prediction)

本表与 `scripts/idr_parse.py` 的 `_FIELD_SPECS` 逐一对应(29 字段,名称/顺序一致)。字段名即 `--fields` 取值;`--list-fields` 输出同一清单。

**输入类型(kind)说明**:`mobidb_api`(MobiDB API 单条 JSON)、`mobidb_local`(本地 mobidb-lite 单条)、`mobidb_local_ndjson`(多记录 NDJSON,按 `--acc` 过滤)、`afdb_confidence`(AlphaFoldDB confidence JSON)、`afdb_metadata`(AlphaFoldDB 元数据列表)。

**缺失行为**:region 类字段缺失时返回 `{"regions": [], "content_count": 0, "content_fraction": null}` 并在 `warnings` 提示;标量类字段缺失返回 `null`(meta_acc/meta_length 除外,不 warn);均**不是错误**(`ok: true`)。缺失不抛异常。

| 字段 | 说明 | 来源键 | 适用 kind | 缺失行为 |
|---|---|---|---|---|
| meta_acc | 存取号(本地为 FASTA 头) | `acc` | api/local/ndjson | null |
| meta_gene | 基因名 | `gene` | api | null+warning |
| meta_name | 蛋白名 | `name` | api | null+warning |
| meta_organism | 物种 | `organism` | api | null+warning |
| meta_length | 序列长度 | `length` | api/local/ndjson | null |
| meta_reviewed | 是否 Swiss-Prot reviewed | `reviewed` | api | null+warning |
| sequence | 氨基酸序列 | `sequence` | api | null+warning |
| consensus_mobidb_lite | 本地锁定版完整共识:≥5/8 预测器+形态学平滑；在线版本另记 | `prediction-disorder-mobidb_lite` | api/local/ndjson | 空+warning |
| consensus_majority | 简单多数票(无平滑) | `prediction-disorder-th_50` | api/local/ndjson | 空+warning |
| predictor_disembl_hl | DisEMBL Hot Loop | `prediction-disorder-disHL` | api/local/ndjson | 空+warning |
| predictor_disembl_rem465 | DisEMBL REM465 | `prediction-disorder-dis465` | api/local/ndjson | 空+warning |
| predictor_espritz_d | ESpritz-DisProt | `prediction-disorder-espD` | api/local/ndjson | 空+warning |
| predictor_espritz_n | ESpritz-NMR | `prediction-disorder-espN` | api/local/ndjson | 空+warning |
| predictor_espritz_x | ESpritz-X-ray | `prediction-disorder-espX` | api/local/ndjson | 空+warning |
| predictor_globplot | GlobPlot | `prediction-disorder-glo` | api/local/ndjson | 空+warning |
| predictor_iupred_long | IUPred long | `prediction-disorder-iupl` | api/local/ndjson | 空+warning |
| predictor_iupred_short | IUPred short | `prediction-disorder-iups` | api/local/ndjson | 空+warning |
| low_complexity_seg | SEG 低复杂度(附属,非共识成员) | `prediction-low_complexity-seg` | api/local/ndjson | 空+warning |
| curated_disorder_disprot | DisProt 实验注释(含 source_id) | `curated-disorder-disprot` | api | 空+warning |
| curated_disorder_ideal | IDEAL 实验注释 | `curated-disorder-ideal` | api | 空+warning |
| curated_disorder_merge | curated 无序合并集 | `curated-disorder-merge` | api | 空+warning |
| curated_disorder_priority | curated 无序优先集 | `curated-disorder-priority` | api | 空+warning |
| curated_lip | 无序结合肽/线性相互作用 merge+priority | `curated-lip-merge` + `curated-lip-priority` | api | 两键皆缺 → 两者空+warning |
| curated_phase_separation | PhasePDB 相分离注释(相分离方向重点) | `curated-phase_separation-phasepdb` | api | 空+warning |
| plddt_scores | 逐残基 pLDDT(统一 0-1) | MobiDB 内嵌 `prediction-plddt-alphafold.scores` / AFDB `confidenceScore`(/100 归一) | api/afdb_confidence | `{"scores": [], "source": null}`+warning |
| plddt_disorder | AlphaFold 平滑无序倾向(0-1) | `prediction-disorder-alphafold` | api | `{"scores": [], "source": null}`+warning |
| plddt_regions | 低 pLDDT 区段（辅助提示） | 由 plddt_scores 计算 | api/afdb_confidence | `{"regions": [], ..., "source": null}`+warning |
| subregion_features | 共识子区组成特征(聚两性离子/聚电解质/富脯氨酸等) | glob `prediction-*-mobidb_lite_sub` | api/local/ndjson | `{"features": {}}`+warning |
| afdb_meta | AlphaFoldDB 模型元数据(canonical) | `uniprotAccession`/`entryId`/`latestVersion`/`globalMetricValue`/… | afdb_metadata | `{}`+warning |

## region 类字段返回结构

```
{"regions": [[start, end], ...],        # 1-based 闭区间
 "content_count": int,                    # 无序残基总数
 "content_fraction": float|null,          # 占比
 "scores": [...] 或 "source_id": "..." 或 "regions_params": [...]}   # 仅在来源存在时附带
```

## plddt 相关字段返回结构

- `plddt_scores`:`{"scores": [0-1...], "scale": "0-1", "source": "mobidb"|"afdb", "residue_numbers": [...], "confidence_category": [...]}`(后两项仅 AFDB)
- `plddt_regions`:`{"regions": [...], "cutoff": 50, "min_region_len": 1, "count": n, "fraction": f, "source": ...}`。二值化规则:`score*100 < cutoff` 标为低置信度,连续段合并为闭区间,过滤长度 < `min_region_len`

## 不在注册表的键(及原因)

- **`derived-*`**(约 1226 键,同源推导注释)、**`homology-*`**:体量巨大、非核心,`rest_request.py` 落盘的 raw 文件中完整保留,解析器不提取。如需可用 `--list-fields` 之外的原始键,直接读 raw 文件。
- **`prediction-lip-anchor`**(ANCHOR 线性相互作用肽):仅 mobidb-lite `--extra` 产出,而所锁定的源码资源未提供 ANCHOR 二进制，不能承诺 `--extra` 可用；默认不启用。

## 许可与引用

- MobiDB 数据 CC BY 4.0;AlphaFoldDB 数据 CC BY 4.0;mobidb-lite 工具 GPLv3(仅工具,本 skill 不分发其源码)。
- 引用:MobiDB-lite 4.0(Bioinformatics 2025,DOI 10.1093/bioinformatics/btaf297);MobiDB 数据库见 mobidb.org。
