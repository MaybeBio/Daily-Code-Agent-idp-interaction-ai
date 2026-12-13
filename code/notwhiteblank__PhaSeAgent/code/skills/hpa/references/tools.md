# 工具用法

使用当前 Skill 安装位置的 scripts/rest_request.py 和 scripts/hpa_parse.py，
在已安装 requests 的共享 env 中运行，不依赖其他 Skill 或总 Python 包。

```bash
"$PYTHON" "$SKILL_DIR/scripts/rest_request.py" < request.json
"$PYTHON" "$SKILL_DIR/scripts/hpa_parse.py" --list-fields
"$PYTHON" "$SKILL_DIR/scripts/hpa_parse.py" entry.json --fields subcellular --format json
```

HTTP 参数为 stdin JSON：base_url=https://www.proteinatlas.org；按需求选择
api/search_download.php（params 包含 search、format=json、columns=g,eg,gs,up）、
<ENSG>.json 或 <ENSG>.xml。save_raw=true、raw_output_path 指向本次响应文件。
先核对搜索候选再选择标识，不硬编码历史 ENSG。XML/JSON 字段用 --list-fields
和 [field-registry.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/hpa/docs/field-registry.md) 核对。查询成功没有字段与来源
失败分别处理；解析不触网，不决定 Agent 的下一步。
