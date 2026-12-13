# 复用 deep-research 的工具组件

来源路由与具体参数以本项目 `deep-research/references/source-routing.md` 为准。
不要复制一套相分离专用检索流水线。Faculty 同时开放 deep-research Skill 和
`pubmed`、`scholar-rag`、`bailian-websearch`、`arxiv` MCP 引用，宿主内置
`webfetch` 用于阅读网页。MCP 的可见范围与服务配置是两件事，声明不代表就绪。

| 能力 | 可用于当前调查 |
| --- | --- |
| PubMed 检索、元数据和可得正文 | 查找原始研究、核对 PMID/DOI/PMCID、选择相关资料 |
| scholar-rag 目录/语义检索、分节阅读 | 复用已有资料、定位证据；确需长期复用或跨论文检索时再入库 |
| 百炼搜索与 webfetch | 发现并打开出版社、补充材料及其他原始页面 |
| arXiv | 问题涉及相应预印本或方法研究时使用 |

Agent 根据当前证据缺口选择能力与查询，不要求依次遍历这些来源，也不把 PubMed
或别名×LLPS 的固定查询当作全部文献范围。工具参数使用当前 schema，不照抄
其他 server 版本。外部服务管理的论文用该服务的分页/章节工具阅读。

直接阅读不依赖入库；入库 job_id 不是成功标志，按原任务查询和核实内容级别。
来源不可用时记录真实错误，继续其他合适能力；未配置的服务不能宣称已检索。
内置 websearch 的禁用与百炼路由沿用 deep-research，不自动回退旧搜索服务。

研究软预算在共享 research.md 中记录。宿主模型负责阅读和推理，不要求另配
ModelGateway；MCP 调用也不受旧执行器 budget.json 控制。若需要复现旧检索产物，
可读取旧文件或独立使用现有 HTTP 函数，但不由它决定研究方向。
