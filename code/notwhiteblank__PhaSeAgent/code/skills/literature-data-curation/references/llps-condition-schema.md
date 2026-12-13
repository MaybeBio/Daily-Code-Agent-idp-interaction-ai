# 相分离湿实验条件与干实验数据集标准 Schema 参考

当用户希望从多篇文献整理**湿实验相分离条件对照表**或**结构化定量数据集**但未自定表头时，按以下推荐字段组织；所有字段均保留“主表规范值 + `provenance` 原文摘录”双轨。

## 1. 相分离湿实验条件标准模板（LLPS Wet-Lab Conditions）

| 列名 | 含义与标准化约定 | 缺失/不适用写法 |
|---|---|---|
| `record_id` | 唯一记录编号（如 `LLPS_001`） | 必填 |
| `paper_id` | PMID / DOI / 本地文献标识 | 必填 |
| `gene_symbol` | 现行官方基因符号（如 `FUS`、`WEE1`） | 必填 |
| `uniprot_accession` | 规范 UniProt 登录号（核实后填，勿猜） | `NA` |
| `species` | 物种（如 `Homo sapiens`、`Mus musculus`） | `NA` |
| `construct_label` | 原文构建体名称（如 `FL`、`IDR 1-186`、`Y->S 8A`） | 必填 |
| `construct_coords` | 归一化残基起止坐标（如 `1-186`、`FL (1-646)`） | `NA` |
| `tag_and_host` | 融合标签与表达体系（如 `His-MBP-GFP / E. coli`、`mCherry / HEK293T`） | `NA` |
| `assay_context` | 受控词：`in_vitro_purified` / `in_cell_overexpr` / `in_cell_endogenous` / `optogenetic` / `in_vivo` | 必填 |
| `partner_or_rna` | 共组装伙伴蛋白、RNA/DNA 种类及浓度/比例 | `none` / `NA` |
| `buffer_system` | 缓冲体系及浓度（如 `20 mM Tris-HCl`、`25 mM HEPES`） | `NA` |
| `salt_type_and_mM` | 盐种类与浓度，统一换算 `mM`（如 `150 mM NaCl`） | `NA` |
| `pH` | 数值型 pH（如 `7.4`） | `NA` |
| `temp_C` | 温度，统一摄氏度 `C`（如 `25`、`37`） | `NA` |
| `crowder` | 拥挤剂与百分比（如 `10% PEG-8000`、`5% Dextran T70`、`none`） | `NA` |
| `reducing_or_additive` | 还原剂/二价离子/ATP/去污剂（如 `1 mM DTT`、`2 mM MgCl2`、`5% 1,6-HD`） | `none` / `NA` |
| `protein_conc_uM` | 测试蛋白浓度或范围，统一 `uM`（如 `10`、`1-20`） | `NA` |
| `c_sat_uM` | 实测饱和/临界浓度，统一 `uM` | `NA` |
| `phase_behavior` | 实测现象（`liquid_droplet` / `gel_or_aging` / `aggregate_fibril` / `no_condensation`） | 必填 |
| `material_readouts` | 流动性与动力学实测（如 `FRAP t1/2=14s, 82% recovery; droplet fusion`） | `NA` |
| `perturbation_and_effect` | 突变/PTM/小分子/盐度/RNase 扰动及相行为变化方向 | `NA` |
| `disease_or_phenotype_link` | 是否含细胞或动物表型救援及结果（区分普通 KO 与相分离特异救援） | `NA` |
| `source_file` | 本地源文件名（须与拆包索引一致） | 必填 |
| `locator` | 页码/图号/附表定位（如 `p.6 / Fig. 2C`、`TableS2!row18`） | 必填 |
| `verbatim_quote` | 原文对应关键句或表格原字符串（逐字不改写） | 必填 |

## 2. 通用干实验数据策展模板（General Quantitative / Cohort Curation）

若用户收集的是队列统计、药物 IC50、突变频率、蛋白组丰度或基准测试集：
1. 先记录 `entity_id`（基因/化合物/样本队列标准主键）与 `measurement_type`（指标名称）；
2. 定量值拆为 `value_normalized`（纯数值）+ `unit_normalized`（统一单位）+ `uncertainty`（SD/SEM/95% CI）+ `sample_size_n`；
3. 背景条件拆为 `biological_context`（物种、细胞系/组织、处理条件）与 `control_condition`；
4. 强制保留 `paper_id`、`source_file`、`locator`、`row_anchor`、`verbatim_quote` 及 `provenance_status`。

## 3. 常见单位归一化提示

- 浓度：统一换算至 `uM`（`1 mM = 1000 uM`，`1 nM = 0.001 uM`）；盐浓度统一用 `mM`；原单位保留在 `provenance.fields.<col>.verbatim_quote` 中。
- 温度：`RT` / `room temperature` 在主表记 `RT`（不擅自编成 `25` 除非原文写明），原文写明 `22 °C` 时归一化为 `22`。
- 缺失值：原文未报告一律写 `NA`，不填 `0`（例如未加拥挤剂且原文明确写无拥挤剂时才填 `none`，未提及则填 `NA`）。
