# 工具用法

脚本随本 Skill 安装。下文 SKILL_DIR 指当前加载位置，PYTHON 是已安装 requests
的共享 env 解释器。路径和响应文件由 Agent 为当前任务选择。

```bash
"$PYTHON" "$SKILL_DIR/scripts/rest_request.py" < request.json
"$PYTHON" "$SKILL_DIR/scripts/uniprot_parse.py" --list-fields
"$PYTHON" "$SKILL_DIR/scripts/uniprot_parse.py" entry.raw.json --fields sequence,function --format json
```

rest_request 从 stdin 接收 JSON，支持 base_url、path、params、response_format、
save_raw、raw_output_path；完整响应保存到指定文件，stdout 是有界预览。请求示例：

```json
{"base_url":"https://rest.uniprot.org","path":"uniprotkb/stream","params":{"query":"accession:P35637 OR accession:P04637","format":"fasta"},"response_format":"text","save_raw":true,"raw_output_path":"data/proteins.fasta"}
```

同一 stream 查询可选择 format=json 获取整批条目。解析脚本接受单条原始记录，
整批响应由 Agent 按 accession 组织并按需解析；不重复请求每条记录。
异构体需要核对返回 header，必要时单独 GET uniprotkb/<ACC-N>.fasta，不能
假定 stream 自动返回目标异构体。搜索使用 uniprotkb/search，query 带物种限定。

功能字段见 [field-registry.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/uniprot/docs/field-registry.md)。GO 可从原记录的
uniProtKBCrossReferences 中解析，不能把脚本缺少独立 GO 字段理解为没有 GO 注释。
