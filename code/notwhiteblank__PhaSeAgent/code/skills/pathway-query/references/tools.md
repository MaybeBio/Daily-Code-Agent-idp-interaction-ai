# 工具用法

在共享 requests env 中使用本 Skill 的 scripts/rest_request.py（stdin JSON）
与 scripts/pathway_parse.py（本地解析），脚本路径从当前 Skill 位置解析。

```bash
"$PYTHON" "$SKILL_DIR/scripts/rest_request.py" < request.json
"$PYTHON" "$SKILL_DIR/scripts/pathway_parse.py" --help
"$PYTHON" "$SKILL_DIR/scripts/pathway_parse.py" --gene FUS --resolve-kegg find.tsv
```

HTTP 选择：base_url=https://rest.kegg.jp，path 为 find/genes/<SYMBOL>、
link/pathway/<gene_id> 或 list/pathway/hsa，response_format=text，save_raw=true
并指定 raw_output_path。Reactome base_url=https://reactome.org，path 为
ContentService/data/mapping/HGNC/<SYMBOL>/pathways，headers 含 Accept: application/json。

解析时按已有文件选择 --kegg-link、--kegg-names、--kegg-gene-id、
--reactome-pathways 和 --format json|md，不要求先获取所有来源。
具体参数以本脚本 --help 为准；选择什么来源和是否补查由 Agent 判断。
