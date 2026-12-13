# fixtures 来源与裁剪说明(PROVENANCE)

生成日期:2026-09-07(规划期实证采集,由监督者生成并随阶段0提交;各阶段测试只读这些文件,不重新联网生成)

| 文件 | 来源 | 裁剪 | 说明 |
|---|---|---|---|
| `p04637_api.raw.json` | MobiDB API `GET https://mobidb.org/api/download?acc=P04637&format=json`(HTTP 200,181,041 字节,1290 键) | 保留 29 个键:元数据(acc/reviewed/gene/name/length/organism/ncbi_taxon_id/sequence)+ 全部 `prediction-disorder-*` 单预测器与共识 + `prediction-low_complexity-seg` + `prediction-plddt-alphafold` + `prediction-disorder-alphafold` + `curated-disorder-{disprot,ideal,merge,priority}` + `curated-phase_separation-phasepdb` + 3 个 `*-mobidb_lite_sub`;**删除全部 `derived-*`(1226 键)与 `homology-*`** | 数组(regions/scores)未截断,保持真实长度(393 残基) |
| `p04637_local.ndjson` | 本地 mobidb-lite v4.0.0(commit 2b97a28)源码模式运行 P04637 真实输出(`--format mobidb`,Python 3.13.2 venv,0.20s) | 未裁剪(单行 NDJSON,16 键) | 已实证与 API fixture 中同名 `prediction-*` 键 **regions 逐一相等**(parity diff = 空) |
| `p04637_afdb_confidence.trim40.json` | AlphaFoldDB `GET https://alphafold.ebi.ac.uk/files/AF-P04637-F1-confidence_v6.json`(v6 模型,393 残基) | 三个数组均截取前 40 个残基 | 实测 confidenceCategory 取值 {D, L, M};二值化预期值(cutoff 50 → `[[1,11],[14,14],[29,40]]`;cutoff 70 → `[[1,19],[26,40]]`)由监督者预计算 |
| `p04637_afdb_metadata.synthetic.json` | 结构仿 AlphaFoldDB `GET /api/prediction/P04637` 真实响应(键名/数值取自真实首条与 P04637-9 isoform 条目) | sequence 截短为 10 残基(该 fixture 仅用于 canonical 筛选与 afdb_meta 提取测试) | 首条 = canonical(`uniprotAccession == "P04637"`),次条 = isoform(`"P04637-9"`),用于测试"按查询 acc 精确匹配选 canonical"规则 |

已知差异记录:MobiDB `prediction-plddt-alphafold.scores` 前 3 值 `0.409, 0.424, 0.373` vs AFDB v6 `confidenceScore/100` 前 3 值 `0.4272, 0.4359, 0.3778` —— **两来源 pLDDT 数值不完全相等**(MobiDB 内嵌模型版本可能旧于 AFDB 当前 v6)。测试不得断言两者相等,P4 阶段在 work-log 记录对照即可。

许可:MobiDB 数据 CC BY 4.0;AlphaFoldDB 数据 CC BY 4.0;mobidb-lite 工具 GPLv3(其输出不受工具许可传染,但分发工具本体需遵守 GPLv3——本仓库只记录获取方式,不 vendor 源码)。
