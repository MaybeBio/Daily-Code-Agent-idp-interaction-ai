# MobiDB 查询

## 适用输入

用 accession 获取已有预测与实验注释。使用前核对返回记录的 `acc`、`sequence`、`length` 与实际分析对象。自定义构建体、截短或不同序列的异构体，不能直接使用 canonical 记录的区间。

MobiDB 聚合多种来源，同一条记录中的预测共识、单预测器、DisProt／IDEAL 实验注释和相分离注释分别提取。查询得到记录不等于所有字段都有覆盖。

## 调用

使用已安装 requests 的解释器。把下面的请求保存为 `request.json`，按输入集合替换 accession 与输出路径：

```json
{
  "base_url": "https://mobidb.org",
  "path": "api/download",
  "params": {"acc": "P04637,P0DP23", "format": "json"},
  "response_format": "text",
  "save_raw": true,
  "raw_output_path": "/absolute/path/mobidb.ndjson",
  "timeout_sec": 60
}
```

```bash
"$PYTHON" "$SKILL_DIR/scripts/rest_request.py" < request.json
"$PYTHON" "$SKILL_DIR/scripts/idr_parse.py" /absolute/path/mobidb.ndjson \
  --fields meta_acc,meta_length,sequence,consensus_mobidb_lite,curated_disorder_disprot,curated_disorder_ideal
```

多 accession 结果可为 NDJSON，按 `acc` 核对返回集合。只查看一条时加 `--acc P04637`。先检查保存的原始文件；HTTP 200 仍可能是空响应，按未覆盖处理，不能算零无序。

用户允许本地预测时，对未覆盖或序列不匹配的对象运行 [MobiDB-lite](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/mobidb-lite.md)。用户指定 database-only 时，只返回数据库可提供的结果和缺口。

## 读取结果

`consensus_mobidb_lite` 是预测共识；`curated_disorder_disprot` 和 `curated_disorder_ideal` 是各自来源的实验注释；`curated_disorder_merge` 是合并注释。保留原始来源与 `source_id`，不把合并集当成独立的一份实验。

核对原始字段、解析 `warnings` 和 `content_fraction`。缺键时，解析器可能返回空 `regions`、零 `content_count` 和 null 比例，这表示缺失，不表示预测为零。

数据库字段和在线模型版本按实际记录报告，不套用本地版本号。保留查询日期和可获得的数据库版本。MobiDB 数据使用 CC BY 4.0，交付时注明来源。

字段映射见 [field-registry.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/field-registry.md)。HTTP 200 的空响应、字段缺失及序列不匹配分别保留，不自动算零无序。

来源：[MobiDB](https://mobidb.org/)。
