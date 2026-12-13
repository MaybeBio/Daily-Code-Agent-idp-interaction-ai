# AlphaFold 置信度辅助判断

## 用途

pLDDT 是结构预测的局部置信度，原始尺度为 0–100，越高表示模型对该位置越有把握。低 pLDDT 可提示无序或孤立状态下缺乏稳定结构，也可能涉及结合后才形成的结构。把它作为辅助线索，不作为实验无序注释。[AlphaFold 官方 FAQ](https://alphafold.ebi.ac.uk/faq)

## 获取与输入核对

已有 MobiDB 内嵌 pLDDT 时可直接解析；需要 AlphaFoldDB 原始记录时，先查询模型元数据：

```json
{
  "base_url": "https://alphafold.ebi.ac.uk",
  "path": "api/prediction/P04637",
  "response_format": "json",
  "save_raw": true,
  "raw_output_path": "/absolute/path/afdb-metadata.json"
}
```

按 accession 精确匹配元数据记录，并核对模型序列及覆盖坐标，不默认使用列表第一项。读取所选记录的 `plddtDocUrl`，用同一 HTTP 脚本保存其 JSON。使用实际返回的链接，不硬编码 `v4`/`v6` 或某个 fragment。若 `alphafold.ebi.ac.uk/files/*` 对象存储返回 `HTTP 403`，改走 RCSB 计算结构模型镜像：先向 `https://search.rcsb.org/rcsbsearch/v2/query`（`results_content_type: ["computational"]`）按 UniProt accession 查询对应 ID（如 `AF_AFP35637F1`），再下载 `https://models.rcsb.org/<CSM_ID>.bcif.gz`（勿拼 `.cif`），在 `bio-chem` 中用 `gemmi` 或 `biotite.structure.io.pdbx` 读取坐标与逐残基 pLDDT（存于 `B_iso_or_equiv`）。

模型只有部分覆盖时，说明覆盖范围和比例的分母。unknown accession 或自定义序列没有匹配记录时，返回未覆盖，不用相似或 canonical 模型直接替代。

## 解析

```bash
"$PYTHON" "$SKILL_DIR/scripts/idr_parse.py" /absolute/path/afdb-metadata.json \
  --acc P04637 --fields afdb_meta
"$PYTHON" "$SKILL_DIR/scripts/idr_parse.py" /absolute/path/afdb-confidence.json \
  --fields plddt_scores,plddt_regions --plddt-cutoff 50 --min-region-len 1
```

当前解析器将 AFDB `confidenceScore` 除以 100，返回 0–1 的 `plddt_scores`。`--plddt-cutoff` 仍使用 0–100 尺度；区段规则是 **归一化 score ×100 < cutoff**，默认 cutoff 为 50。`--min-region-len` 默认 1，仅控制这个辅助区段提取，不改变 MobiDB-lite 的长 IDR 规则。

解析器按输入数组的顺序产生 `plddt_regions` 区间。若 `residueNumber` 未从 1 开始或不连续，应先核对并映射回原蛋白编号；不能把数组位置直接当作天然蛋白坐标。

## 判读

原始 pLDDT <50 表示非常低的结构置信度，可作无序提示。50–70 是低置信度区间，不能因低于 70 就自动称为 IDR；较高置信度也不证明区段在所有条件下都保持同一种结构。[官方阈值说明](https://alphafold.ebi.ac.uk/faq)

报告中将解析器名为 `plddt_regions` 的输出称为“低 pLDDT 区段”，保留 cutoff、最短长度、模型版本及覆盖范围。与序列预测一致时说明其支持；不一致时保留各自结果。

MobiDB 内嵌 pLDDT 与 AFDB 模型可能不同步，不能断言数值相同。AlphaFoldDB 数据注明来源和 CC BY 4.0。
