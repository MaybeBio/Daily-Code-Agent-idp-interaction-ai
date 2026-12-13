# Research Tools MCP

Polymath 可复用的独立论文获取与文档阅读组件。解析、分页、文内定位和原 PDF 页图不依赖 embedding、Qdrant 或长期论文库。研究策略留在 deep-research Skill，宿主仍为 Polymath。

## 安装

在此目录运行（Python 3.12+、uv、Node/npm）：

```sh
uv venv .venv
uv pip install --python .venv/bin/python -e .
npm ci --ignore-scripts
PLAYWRIGHT_BROWSERS_PATH="$PWD/.cache/browsers" node node_modules/playwright/cli.js install chromium
```

浏览器安装不包含系统依赖；缺少共享库时按目标机器管理方式准备。Python 默认使用 PyMuPDF 提取 PDF 文本，MinerU 是可选远程 API，不随本组件启动 GPU。Node 依赖固定在 package-lock.json。

配置 `deep-research/config/polymath.example.jsonc` 中两个 MCP：research-tools 命令指向 `.venv/bin/research-tools-mcp`，research-browser 命令为 `node <组件目录>/browser.mjs`。浏览器使用内存隔离的 profile。导航响应中的快照文件链接需通过 browser_snapshot 获取内联内容；当前 click 参数为 target，schema 以 tools/list 为准。安装示例只含占位符；本机模板可用绝对路径。Faculty 白名单需同名键。

可选变量：

- `RESEARCH_TOOLS_DATA_DIR`：受管文档缓存，默认当前工作目录 `.research-tools`。
- `RESEARCH_TOOLS_RUN_ROOT`：允许登记研究事件的项目根目录，默认当前工作目录。
- `UNPAYWALL_EMAIL`：启用 Unpaywall DOI 开放位置查询；未配置会明确记录。
- `OPENALEX_API_KEY`：OpenAlex API key，服务拒绝匿名调用时记录状态，不循环重试。
- `RESEARCH_TOOLS_MINERU_API_URL`：已启动 MinerU `/file_parse` API，parser=mineru 时才调用；与 scholar-rag 的 embedding 无关。
- `PLAYWRIGHT_BROWSERS_PATH`：浏览器路径，launcher 默认本组件 `.cache/browsers`。

## 接口与证据状态

resolve_paper → fetch_paper → get_document_outline → read_document/search_document；关键 PDF 图表使用 render_document_page。真实 schema 通过 tools/list 获取；参数和恢复游标见 deep-research Skill 的 source-routing.md §6。

Polymath V2 的原生 `read` 已支持整份 PDF 附件（20 MiB 上限），在当前模型和通道已验证支持时，可直接阅读已授权本地 PDF 的正文与图表。本组件继续提供分页、搜索、游标和定位；受管缓存通过本组件接口访问，原生附件读取使用明确导出或下载的授权文件。原生 `read` 的 `offset`/`limit` 不代表 PDF 页码。已完成线上验收的通道及阅读路由见 source-routing.md §7。

接受 DOI、PMID、PMCID、arXiv ID 或用户/已授权搜索发现的 HTTP(S) URL。获取尝试顺序为 JATS、开放 PDF、HTML；HTML citation_pdf_url 可接续 PDF。记录每个候选入口的成功/失败，失败不当作无文献。当前获取阶段目标上限 150 秒、最多 12 个候选，单响应最多 25 MiB；更大资源交给原有论文工具或用户指定入口。

JATS 存在真实 article/body 且有正文时提供 full_text 内容状态。PDF/HTML 保持 unknown，需 Agent 实际读正文并记录状态依据。任何内容状态都不表示已通读。PyMuPDF 提取的表格可失序，扫描页可能无文本，均有警告；MinerU 输出用 Markdown 行定位，不冒充 PDF 页码。未核对的图表不能据正文缓存状态宣称已读。

缓存记录包括原始 bytes、提取 blocks、定位、来源标识、章节和 supplementary 链接。以内容及解析后端 hash 生成 document_id。没有入库、删除、更改用户论文库的工具。需长期保存时按原有 scholar-rag 流程另行入库。

给 MCP 调用传新研究的绝对 run_dir，服务在 tool-events.jsonl 写实际调用、读取范围和失败。只捕获本服务；其他宿主调用仍需日志或观察登记。研究目录外通过本服务自身接口读缓存，避免依赖宿主外部目录权限。

## 验证

```sh
uv pip install --python .venv/bin/python '.[test]'
.venv/bin/python -m pytest tests -q
```

测试使用合成论文、PDF 和 HTTP Mock，覆盖替代全文路径、标识匹配、摘要不能当全文、截断续读、图表页图、无文字扫描件、MinerU 独立调用及 MCP 接口/事件。真实来源和浏览器验证分别记录在 deep-research/docs/reviews/2026-10-13/，不以 Mock 成功声称外部服务可用。
