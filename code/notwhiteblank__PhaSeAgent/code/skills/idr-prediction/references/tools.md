# 脚本与环境入口

按任务读取对应说明：数据库查询见 [mobidb.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/mobidb.md)，本地安装与调用见 [mobidb-lite.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/mobidb-lite.md)，单预测器及阈值见 [component-predictors.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/component-predictors.md)，结构置信度见 [alphafold.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/alphafold.md)，输出与缺失状态见 [interpretation.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/interpretation.md)。

辅助脚本随 skill 提供。`SKILL_DIR` 是当前加载的 skill 目录，`PYTHON` 是可用的解析／HTTP 解释器（HTTP 请求需要 requests），`IDR_PYTHON` 是包含 MobiDB-lite 依赖的解释器。

```bash
"$PYTHON" "$SKILL_DIR/scripts/rest_request.py" < request.json
"$PYTHON" "$SKILL_DIR/scripts/idr_parse.py" records.ndjson --fields consensus_mobidb_lite,curated_disorder_merge
"$IDR_PYTHON" "$SKILL_DIR/scripts/idr_local.py" proteins.fasta --source-dir "$MOBIDB_SRC" --threads 4 --out local.ndjson
```

MobiDB 请求 JSON 使用 base_url=https://mobidb.org、path=api/download、
params={acc:"A,B",format:"json"}、response_format=text、save_raw=true 和
raw_output_path。NDJSON 可以共同获取和解析；局部阅读用 --acc <record-id>。

本地脚本支持多记录 FASTA，--source-dir 显式选择已准备的锁定源码，不依赖
特定宿主安装。已有环境的源码位置按其实际部署确认。
需要独立准备来源时用本 skill 的 `scripts/setup_env.sh` 及 `env/source.lock`；具体要求与错误处理见 [MobiDB-lite](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/idr-prediction/references/mobidb-lite.md)。

零无序、缺共识与部分预测失败需要结合原始键和 stderr 核对。原解析器返回空
区域时不要直接当作零无序；原本地包装器遇到部分工具失败可能返回错误，此时
检查已保存 NDJSON 和实际记录覆盖，不宣称整批完成。
