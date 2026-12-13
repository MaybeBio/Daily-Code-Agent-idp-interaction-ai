# deep-research 共享 Skill

本组件提供研究问题展开、证据驱动调查、来源路由、产物契约、离线结构校验与研究结束检查。Deep Research、PS Analysis 等 Faculty 可在 `skills` 白名单中引用同一个 `deep-research`，各自声明角色、MCP 白名单与权限。此目录不包含 Agent runner、调度器或 MCP 服务实现。

## 安装与依赖

将本目录置于 `phaseagent/phaseagent.jsonc` 配置的 `skill_dirs`（默认 `skills/deep-research/`）下，保留 `SKILL.md` 的 `name: deep-research`。若已安装同名组件，先比较版本，再决定是否更新；不要为每个 Faculty 复制一份。Skill 工具返回的目录是 references、templates 和 scripts 的路径基准。

- 研究执行依赖宿主 Polymath 已配置会话（本项目为 V2）及已配置的模型；Skill 不指定运行模型。
- 校验器使用 Python 3.10+ 标准库，无需 pip 包或专用共享环境。宿主可直接调用 `python3`；缺失时由目标机器的环境管理流程安装，Faculty 只在确有需要时引用现有环境名。
- 文献/网页服务由目标实例独立配置，`mcp: true` 不会安装服务。现有路由支持 `pubmed`、`arxiv`、`scholar-rag`、`bailian-websearch`、独立 `research-tools` 和 `research-browser`，可用工具名、参数、分页与降级行为见 [source-routing.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/deep-research/references/source-routing.md)。
- PubMed 来源为 `@cyanheads/pubmed-mcp-server@2.10.19`，由 `npx -y @cyanheads/pubmed-mcp-server@2.10.19` 启动；arXiv 来源为 `arxiv-mcp-server==0.7.3`，由 `uvx --from arxiv-mcp-server==0.7.3 arxiv-mcp-server` 启动。目标实例需有 Node/npx 或 uv/uvx，并按各 MCP 说明准备存储目录。
- scholar-rag 来源为独立 `scholar-rag-mcp` 组件（此前验证版本 0.4.0），由其安装文档维护依赖；入库/语义检索另需 OpenAI 兼容 embedding 与 MinerU 解析服务，chat/rerank 可选。一个数据目录只允许一个 writer。未配置这些服务时按 Skill 降级，不用私有实现替代。
- 百炼联网搜索是远程托管 MCP，需在百炼开通服务并向宿主提供 `DASHSCOPE_API_KEY`。连接成功与实际搜索成功分别验证。

只记录变量名，不提交值：`DASHSCOPE_API_KEY`、可选 `NCBI_API_KEY` / `UNPAYWALL_EMAIL`、`SCHOLAR_RAG_DATA_DIR`、`SCHOLAR_RAG_EMBED_BASE_URL` / `SCHOLAR_RAG_EMBED_MODEL` / `SCHOLAR_RAG_EMBED_API_KEY`、`SCHOLAR_RAG_MINERU_PROVIDER` / `SCHOLAR_RAG_MINERU_BACKEND` / `SCHOLAR_RAG_MINERU_API_URL`。其余可选开关以 MCP 自身文档为准。

## 调用与验证

校验器输入为已存在的研究目录，包含 `research.md`、`sources.jsonl`、`report.md`；字段见 [report-contract.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/deep-research/references/report-contract.md)。脚本只读输入，不访问网络、不写论文库、不改报告、不调用模型。退出码：0 通过，1 结构/引用错误，2 参数错误或研究目录不存在。

在仓库根或任意课题目录调用时，使用 `<skill-dir>`（即 `skills/deep-research`）：

```sh
python3 <skill-dir>/scripts/validate-research.py research/<run-id>
python3 -m unittest discover -s <skill-dir>/scripts -p 'test_*.py'
```

安装在其他可发现目录时，将脚本路径替换为当前加载的 Skill 目录绝对路径，并传入研究目录绝对路径。无需向目标项目顶层复制脚本。测试包含复制整个 Skill 到新项目后的独立调用，覆盖组件迁移；通过仅证明产物结构与引用关联，不证明原文支持科学结论。

Faculty 集成需另外验证：原生 `v2.faculty.list` 检查声明，再用 V2 会话执行代表性任务，确认实际加载此 Skill 和允许的工具。MCP 连接、凭据及业务结果按各组件边界验证，离线测试不能替代它们。

## 新任务研究控制

按 SKILL.md 维护研究记录，research-state.json 保存分支、关键结论和原文审查，tool-events.jsonl 保存实际可观察调用。下面的脚本可辅助创建、统计和校验记录；研究动作由模型依据 Skill 中的约束和真实证据自主选择。

```sh
python3 <skill-dir>/scripts/research-control.py init research/<new-run-id> --question "<研究问题>"
python3 <skill-dir>/scripts/research-control.py stats research/<run-id>
python3 <skill-dir>/scripts/research-control.py check research/<run-id>
```

字段、预算捕获范围及停止依据见 references/research-control.md。旧研究仍可用原结构校验，继续研究时按实际已知记录补状态，不伪造历史调用。research-tools/browser 安装见项目 services/research-tools/README.md；代码归属独立 MCP，Skill 不复制其实现。

## 研究指令

研究约束集中在 SKILL.md，直接约束问题范围、检索目的、阅读深度、证据边界、综合、结论核查和交付条件。模型根据证据缺口选择行动，不使用阶段准备器或固定阶段入口。

references 保留来源路由与记录格式；scripts 仅提供初始化、统计和结构一致性检查。辅助脚本成功不等于研究完成，也不代表科学结论已得到原文支持。
