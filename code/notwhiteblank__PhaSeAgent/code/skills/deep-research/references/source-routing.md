# 来源路由与工具契约

本文件描述信息源选择、已核对的工具契约，以及外部直接阅读与按需入库的规则。工具契约以**已实测的固定版本**为准（arXiv `arxiv-mcp-server==0.7.3`、PubMed `@cyanheads/pubmed-mcp-server@2.10.19`、scholar-rag `0.4.0`/commit `7824476`）；若更换版本或使用未验证的 server，使用前必须先 `tools/list` 核对实际参数，不得照抄其他版本。

## 1. 信息源路由

| 能力 | 首选用途 | 约束 |
| --- | --- | --- |
| scholar-rag | 复用本地资料、跨论文语义检索、定位论文内部证据 | 查无结果只能说明本次本地检索未命中，不等于无文献 |
| PubMed | 生物医学检索、文章元数据、相关文献、可获得全文 | 记录 PMID/PMCID/DOI；区分摘要与正文 |
| arXiv | AI 等预印本检索与全文阅读 | 保留版本信息，区分预印本与期刊版本 |
| DeepSeek `websearch` / `webfetch` | 官网、指南、软件资料和跨来源补充发现与网页正文抓取 | 搜索摘要只用于发现；关键结论用 `webfetch` 打开来源核对 |

通用网页搜索与网页抓取使用 Polymath 内置 `websearch`（`POST https://api.deepseek.com/v1/tools/search`）与 `webfetch`（`POST https://api.deepseek.com/v1/tools/fetch`，通过 `DEEPSEEK_API_KEY` 鉴权）。网页服务不可用时记录覆盖限制，继续 PubMed/arXiv 或读取已知 URL；不能把失败当作没有相关资料。

## 2. scholar-rag 工具契约（已核对）

核对依据：scholar-rag-mcp `782447630cd3ae8626c54223ab945429e37e0277`，`src/scholar_rag/server/{tools,schemas}.py`、`core/jobs.py`、`services/citation.py`。MCP 工具名在 Polymath 中形如 `scholar-rag_<tool>`（server key 决定前缀）。

隔离轮次开放 PhaSeArticle 只读检索和阅读。段落库为 `phasearticle-paragraph`，省略 `kb` 时使用该库；语义分块库为 `phasearticle-semantic`。后续按 `doc_id` 阅读时，沿用检索命中的库名。

检索与阅读：

- `search_chunks(kb, query, top_k=10[1..50], min_score=None[0..1], metadata_filter=None)` → `{chunks:[{content, metadata, embed_score, rerank_score}], timings, warning}`。语义检索，`warning` 非空时说明本次检索降级（如 embedding 不可用）。
- `search_documents(kb, query?, title?, authors?, journal?, year_from?, year_to?, page=1, page_size=10[1..20])` → `{total, page, page_size, results:[{doc_id, title, year, journal, first_author, doi}]}`。目录/字段检索。
- `list_documents(kb, sort="added", page=1, page_size=20[1..20])` → 同 `search_documents` 结构。
- `get_document(kb, doc_id)` → `{doc_id, metadata, abstract, outline:[{section, char_count}], total_chars, usage_hint}`。先看 outline 再决定读哪节。
- `get_document_text(kb, doc_id, section=None, page=1, page_size=6000[1..8000])` → `{content, page, total_pages, total_chars, next_hint}`。**`page` 是按 `page_size` 的字符分页，不是原文 PDF 页码**；`section=None` 读 `full_text.md` 整体，给定 `section` 读该章节。`next_hint` 提示下一页。

库与任务：

- `list_kbs()` → `{kbs:[...]}`。先确认目标 `kb` 是否存在。
- `add_document(kb, pdf_path)` → `{job_id}`。`pdf_path` 必须在 scholar-rag 进程所在机器可读；远程工具返回的路径不能直接当本地路径。
- `add_document_by_citation(kb, citation, fetch_fulltext=True)` → `{job_id}`。`citation` 支持 DOI（可含 `doi.org/` 前缀）、arXiv 标识/URL、BibTeX（以 `@` 开头）、RIS。**不支持直接把 PMID/PMCID 当输入。**
- `import_citations(kb, source, fetch_fulltext=True)` → `{job_id}`。批量引文导入。
- `create_kb(kb_name, folder_path, chunk_min=300, chunk_max=1500, chunk_overlap=100, skip_existing=True)` → `{job_id}`。
- `get_job(job_id)` → `{job_id, type, kb, status, progress:{done,total}, current_doc, error, result_summary, timings:{elapsed_s}, created_at, updated_at}`。

破坏性工具（本 Faculty 已 `deny`，研究中不使用）：`remove_document`、`delete_kb`。

### job 状态与轮询

`get_job.status` 取值：`pending`、`running`（非终态）；`succeeded`、`failed`、`cancelled`、`interrupted`（终态）。

- `job_id` 只表示任务已提交，不代表完成。提交后用 `get_job` 跟踪到终态，再读取文档验证实际内容级别。
- 建议 2、5、10 秒后轮询，此后至少间隔 10 秒；轮询等待默认上限 5 分钟，适应宿主能力，禁止紧密空转。
- 等待上限不是任务取消。到上限仍非终态时记录 `job_id` 与 `pending`，继续其他研究；恢复时先查询原任务，不盲目重交。
- 任务失败/中断记录可用诊断（`error`）与原始输入。仅在确认原任务无法继续后重试，最多自动重试一次；不承诺断电自动恢复。

### 引文获取与去重

- `fetch_fulltext` 会尝试 arXiv PDF、Unpaywall、出版社 PDF；取不到 PDF 时可能仅成功导入元数据。没有通用 Markdown/LaTeX/PMC XML 导入工具。
- 重复导入时保留已有记录，确认身份后复用；无法确认时标记可能重复。**禁止自动删除旧记录来获取全文，禁止自行推导 `doc_id`。**
- 相同 DOI 经确认可归并来源；不同 DOI、arXiv 版本或期刊版本保留关联关系（写入 `related_source_ids` 与 notes），标题相似本身不足以归并。
- 当前已有文档不能原地升级为全文；不能假定单篇导入接受 `skip_existing`（该参数属于 `create_kb`）。

## 3. 外部 MCP（按来源标注验证范围）

2026-09-30 在目标环境实测连接（`polymath mcp list` 三者均 connected）。Polymath 中 MCP 工具名形如 `<serverKey>_<tool>`；serverKey 取自 Faculty `mcp` 白名单与本机配置，本项目为 `arxiv` / `pubmed` / `scholar-rag`。

### 3.1 百炼联网搜索 — 2026-10-08 真实连接与搜索已验证

2026-10-08 核对[阿里云外部调用文档](https://help.aliyun.com/zh/model-studio/mcp-external-calls)与本地 Polymath 远程 MCP Schema：

- server key：`bailian-websearch`，配置类型 `remote`；URL：`https://dashscope.aliyuncs.com/api/v1/mcps/WebSearch/mcp`；传输使用 Streamable HTTP。
- 鉴权：`Authorization: Bearer {env:DASHSCOPE_API_KEY}`，由宿主在读取配置时展开环境变量；`oauth: false`，不发起 OAuth 登录。需事先在百炼 MCP 广场开通联网搜索，并使用有效的百炼通用 API Key。
- 远程服务无本地固定包版本。先连接并由宿主执行 `tools/list`，使用实际暴露的 `bailian-websearch_<tool>` 和对应 schema；不硬编码未核验的查询字段、结果数量、站点或日期过滤参数。未暴露的筛选条件不能宣称服务已执行。
- 搜索返回的标题、URL 和片段用于筛选。用 `webfetch` 打开原始 URL 后再按实际阅读内容登记 `content_status`、`read_scope`、证据与 `access_tool`；不能把搜索片段自动标为论文摘要或全文。
- 记录查询、实际工具名、调用次数及失败诊断；搜索计入发现预算。鉴权/未开通/额度错误停止重复请求，临时超时最多自动重试一次，不自动切换到 Exa/Parallel。

2026-10-08 已实测：MCP `tools/list` 返回 `bailian_web_search`；Polymath 中实际工具名为 `bailian-websearch_bailian_web_search`。

- `bailian_web_search(query: string, count?: integer=5)`：`query` 必填，`count` 可选；当前 schema 未声明数量上下界。服务将来可能更新，以每次连接的 schema 为准。
- 本次返回 JSON 含 `pages`、`request_id`、`tools`、`status`；每个 page 含 `title`、`url`、`snippet`、`hostname`、`hostlogo`。本次 `count=3` 得到 3 条结果，不据此承诺所有查询都足量返回。
- 真实 deep-research Faculty 已加载 Skill、完成一次百炼搜索，并用 `webfetch` 读取结果中的阿里云官方原始网页；未调用内置 `websearch`。证据见项目 `docs/reviews/2026-10-08/bailian/`。首次未开通服务的失败记录作为历史保留，不代表当前状态。

历史三个本地 MCP 的实测范围仍以以下各节为准。

### arXiv — `arxiv-mcp-server==0.7.3`（PyPI，`uvx` 启动，无需凭据）

- `arxiv_search_papers(query, categories?, date_from?, date_to?, sort_by?, max_results=5[≤50], abstract_mode=snippet|full|none, start?)` → 含 `total_results/returned/has_more/next_start`；远程 arXiv API 约 3 秒间隔。
- `arxiv_get_abstract(paper_id)` → 元数据 + 摘要（不下载）。
- `arxiv_download_paper(paper_id, force?, max_chars?=12000, return_full_text?)` → 下载并转本地 Markdown，**默认有界 12000 字符**，返回 `content_length/returned_chars/next_start/is_truncated`。
- `arxiv_read_paper(paper_id, start?, max_chars?, return_full_text?)` → 分页读取已下载内容（用 `next_start` 续读）。
- `arxiv_get_paper_outline(paper_id)`、`arxiv_read_paper_section(paper_id, section_id|title, max_chars?)`、`arxiv_search_paper_text(...)` → 章节级大纲、单节读取、文内检索。
- `arxiv_get_paper_latex*`（LaTeX 分节）、`arxiv_export_citations`（BibTeX）、`arxiv_citation_graph`（Semantic Scholar，可选 `SEMANTIC_SCHOLAR_API_KEY`）。
- 版本/标识：`paper_id` 形如 `2404.19756`（可带 `vN`）；记录 arXiv 标识与版本，区分预印本与期刊版本。
- **关键**：下载论文存于 `--storage-path`（默认 `~/.arxiv-mcp-server/papers/`），在**项目目录之外**。读取内容一律用 `arxiv_read_paper` / `arxiv_read_paper_section` / `arxiv_search_paper_text`（工具直接返回内容），**不要用文件系统 `Read` 去读该路径**——它在工作目录外会触发 `external_directory` 权限询问，无人值守运行会被自动拒绝而中断。

### PubMed — `@cyanheads/pubmed-mcp-server@2.10.19`（npm，`npx` 启动；`NCBI_API_KEY` 可选，无 key 时 3 req/s）

serverKey `pubmed` 叠加工具自带 `pubmed_` 前缀，故实际工具名双前缀，如 `pubmed_pubmed_search_articles`。

- `pubmed_search_articles(query, 过滤器…, 日期区间…, maxResults?, summaryCount?)` → 返回 `totalCount/effectiveQuery/appliedFilters`。
- `pubmed_fetch_articles(pmids[≤200], includeGrants?, maxResponseCharacters?)` → 摘要、作者、期刊、MeSH、撤稿/更正通知。
- `pubmed_fetch_fulltext(pmids?|pmcids?|dois?[≤10], source?, sections?, maxCharacters?)` → PMC → Europe PMC → Unpaywall（需 `UNPAYWALL_EMAIL`）逐级回退，返回 `viaSource/triedTiers/truncation`；非开放获取会明确取不到全文。
- `pubmed_convert_ids(ids, idType=doi|pmid|pmcid)` → PMID/PMCID/DOI 互转（PMID/PMCID → DOI 供入库用）。
- `pubmed_europepmc_search/fetch`、`pubmed_find_related(similar|cited_by|references)`、`pubmed_lookup_mesh`、`pubmed_lookup_citation`、`pubmed_format_citations`、`pubmed_spell_check`。
- 记录 PMID/PMCID/DOI；区分摘要（`fetch_articles`）与正文（`fetch_fulltext`）。
- **全文抓取优先级与快速熔断**：需要批量获取开放获取全文时，按 **本地 `scholar-rag`（隔离轮次 `phasearticle-paragraph` / `phasearticle-semantic`）→ NCBI PMC（`pubmed_fetch_fulltext` 或 `eutils.ncbi.nlm.nih.gov` `db=pmc`）→ Europe PMC（`fullTextXML`）** 逐级回退。脚本直连外网抓取时采用短连接超时（如 `timeout=(10, 30)`，勿设 60–90 秒单次死等）；任一外网端点连续出现 3 次 `ConnectTimeout` 或 5xx/429 阻塞时，**立即熔断并切换下一备用源**，不在已阻塞域名上反复重连空耗。

### scholar-rag

契约见第 2 节（源码核对）。入库与语义检索需要外部模型服务：embedding（OpenAI 兼容 `/v1/embeddings`，经 `SCHOLAR_RAG_EMBED_BASE_URL`/`_MODEL`）与 PDF 解析（MinerU API，经 `SCHOLAR_RAG_MINERU_API_URL`）；chat/rerank 可选、默认禁用。服务未配置时 `create_kb`/`add_document*` 会因 `require_embedding()` 失败、`search_chunks` 返回错误；`warning` 回退只适用于 rerank 等已有明确回退的路径。历史验证曾使用 vLLM embed + MinerU；服务当时已停止，当前是否可用需检查。embedding 不可用时由 Agent 明确记录错误并改用目录检索与文本读取，不能假设语义检索自动降级（详见验证记录）。

PMID/PMCID 入库：先用 `pubmed_convert_ids` 或 `pubmed_fetch_articles` 取得 DOI/引文，再走 scholar-rag `add_document_by_citation`；无受支持输入时继续外部阅读并记录未入库原因。

## 4. 外部直接阅读 vs 按需入库

**外部直接阅读（默认）**：PubMed/arXiv/Web 返回的正文可直接用于证据核对。持久化来源标识、链接、工具、实际读过的章节、少量必要摘录或摘要；不要求保存完整正文，也不先排队入库。

**按需入库（仅在需要时）**：用户要求保留、预计反复查阅、或需要跨论文语义检索时才入库；候选论文不全部自动入库。

- DOI/arXiv/引文 → `add_document_by_citation`；本机可访问 PDF → `add_document`。
- 外部工具返回 Markdown/LaTeX/XML：可直接阅读，V1 不开发通用文本导入。
- scholar-rag 使用 stdio，一个数据目录只允许一个 writer；不要另起临时客户端与 Polymath 同时写同一目录。

## 5. 内容状态判定

在来源记录中分别保存：

- `content_status`：`full_text` / `abstract_only` / `metadata_only` / `unknown`，描述所指阅读来源的内容级别，**不表示已通读全文**。
- `read_scope`：实际读过的章节或范围（字符串数组）；只发现未阅读时为空。
- `library.status`：`not_requested` / `pending` / `indexed` / `failed`。
- `library.content_status`：该库记录的内容级别。外部有全文不代表本地也有全文。

可信的工具显式状态优先。缺少状态时可根据实际正文和章节内容判断并记录依据（写入 `content_status_basis`）；不能仅根据任务成功、字符数、`full_text.md` 文件名或目录中出现某个标题判为全文；没有可靠依据一律 `unknown`。旧库原始 `parse_status=done` 不足以证明全文。未知正文级别不能创建 `full_text` 证据。

## 6. 独立论文获取与阅读组件（2026-10-13）

新增独立 `research-tools` MCP（组件位于项目 `services/research-tools/`），与 scholar-rag 的长期论文库分离，不依赖 embedding/Qdrant，也不写既有库。它补全文定位、获取与有界阅读；现有 PubMed/arXiv 继续用于领域发现和阅读。新增 `research-browser` 是固定版本 Playwright MCP，补动态网页与 HTML 抓取失败的入口。两者须出现在当前 Faculty 白名单并实际配置；未连接时按现有工具继续，不能声称已完成替代尝试。

工具以 MCP tools/list 为准。本组件提供：

- `research-tools_resolve_paper(identifier, run_dir?)`：DOI/PMID/PMCID/arXiv/HTTP URL → 标识、候选全文版本、诊断；不表示阅读。Europe PMC 元数据、OpenAlex 开放位置、配置过的 Unpaywall 与出版社入口。
- `research-tools_fetch_paper(identifier, parser="native"|"mineru", run_dir?)`：尝试候选 JATS/XML、PDF、HTML；返回 document_id、大纲、尝试与失败原因。HTML 降级入口保持 unknown；PDF 保持 unknown，读到真实论文正文再登记来源状态。不是通用搜索，不计发现调用，也不表示深读完成。
- `research-tools_get_document_outline(document_id, run_dir?)`：章节、起始 block、警告和补充资源链接；不算正文阅读。
- `research-tools_read_document(document_id, start_block=0, start_char=0, max_chars=6000[1..20000], section?, page?, run_dir?)`：有界正文与 read_scope；block 从 0 起，原 PDF page 从 1 起。截断时使用 next_cursor 的两个字段，保持 section/page 筛选，避免漏掉大段落后半部分。
- `research-tools_search_document(document_id, query, max_hits=10[1..30], context_chars=300[0..1000], run_dir?)`：大小写不敏感的字面匹配，非语义检索；命中后用正文读取核对上下文。
- `research-tools_render_document_page(document_id, page, dpi=120[72..180], run_dir?)`：原 PDF 页图；需宿主/模型支持图像输入。纯文本模型不能据此宣称核对了图表。MinerU 的 Markdown 行号不是 PDF 页码。

给新工具传研究目录的绝对 run_dir，将实际工具调用与 read_scope 记入 tool-events.jsonl；只自动捕获此 MCP，其他工具用宿主日志或 research-control.py event 逐次登记。旧研究无新状态时省略 run_dir；服务级日志不自动并入研究预算。

优先读结构化 JATS 正文；PyMuPDF 文本提取用于可读文本，表格可能失序。关键表图核对原页；扫描页可通过已验证支持的原生 PDF 附件、具备视觉输入的页图读取或已配置的 MinerU 阅读，不能把空提取当成读完。MinerU API 直接解析，不必先入库。配置只复用用户已启动的服务，本组件不会启动 GPU。

Web 阅读：普通静态页面用 webfetch；动态内容/链接展开用 research-browser 当前 schema 下的 navigate/snapshot/click 工具。只访问当前任务需要的页面；搜索仍由已授权百炼/PubMed/arXiv 完成。浏览器不得作为启用被禁用搜索服务的绕行入口，不自动继承用户登录资料。

引文追踪先复用 `pubmed_find_related(references|cited_by|similar)`；arXiv 相关图接口按其实际 schema。OpenAlex 当前组件提供开放版本定位；跨领域引文查询可由已有授权工具访问 OpenAlex，新增专用追踪接口不是本组件 0.1 的已实现功能。

相关参考（实现思路，非额外执行授权）：[Open Deep Research](https://github.com/langchain-ai/open_deep_research/blob/main/src/open_deep_research/deep_researcher.py) 的问题展开/研究监督/压缩，[PaperQA2](https://github.com/Future-House/paper-qa) 的证据收集与设置保留，[GPT Researcher](https://docs.gptr.dev/docs/gpt-researcher/gptr/deep_research) 的递归探索。本 Skill 用 Polymath 执行，不启动这些项目的独立 runner。

Playwright MCP 本轮固定 0.0.83 并实测 schema：导航的响应可能只给 snapshot 文件链接；继续调用 `browser_snapshot`（省略 filename）取得内联快照。click/evaluate 等使用当前 `target`（不是旧版 ref 参数），可填快照中的 ref 或唯一 selector。正文可用 `browser_evaluate` 读取 DOM innerText/必要链接，返回有界片段；不要用浏览器的 unsafe code 工具读取宿主文件。快照或截图入口不表示已读页面或图表。该浏览器不自动向 tool-events.jsonl 记事件，需观察登记。

## 7. 宿主原生 PDF 附件（2026-10-15）

V2 `read` 按文件头识别 PDF，将不超过 20 MiB 的整份本地文件作为附件返回。模型和实际 provider 通道须支持 PDF 输入；工具返回附件不能单独证明模型已读懂。`offset`/`limit` 不用于 PDF 分页。

| 阅读需求 | 使用入口 |
| --- | --- |
| 已授权本地 PDF 的正文、图片和图表，当前通道已验证支持 | 原生 `read` |
| 按页/章节有界读取、文内搜索、恢复游标和证据定位 | `research-tools_read_document` / `search_document` |
| 单页图表核对，模型支持图像输入 | `research-tools_render_document_page` |
| 无附件支持或无视觉输入 | 可提取正文；扫描件使用已配置的 MinerU，未能核对的图表保留缺口 |

工具管理的文档继续使用其读取接口。只有明确导出或下载到已授权路径的 PDF 才交给原生 `read`，不要猜测缓存路径或绕过外部目录权限。超过原生附件上限时使用可行的分页文本/页图入口，不把 `offset`/`limit` 当作附件分片。

原生读取需从宿主实际调用日志或观察登记来源、读取范围和核对位置；research-tools 不会自动记录原生 `read`。只记录实际核对的页、节或图号；附件成功返回不等于全篇深读，不能补造页码。

目前线上验收覆盖百炼 Chat Completions 的 `qwen3.8-max`：两页合成 PDF 的文字码、纯图片码和柱状图等七项检查通过。其他 provider 的适配与离线测试不等于线上验收；该结果也不证明长论文阅读质量。本路由不自动更改 Faculty 的模型配置，运行时仍须核对当前模型和通道能力。
