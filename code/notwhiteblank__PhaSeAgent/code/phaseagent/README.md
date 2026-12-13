# PhaSeAgent 配置与资源本体

本目录存放 **PhaSeAgent 上层声明式配置**，与底层运行引擎（`polymath/`）解耦：

- `phaseagent.jsonc`：主配置（默认主智能体、Skill 搜索目录、MCP 服务清单、默认权限策略与文献库指针）。
- `faculties/`：16 个官方基准 Faculty 声明（1 个主协调者 `research-coordinator` + 15 个专业领域子智能体），作为唯一真实定义源。
- `environments/`：10 个官方标准环境池配方（`recipes/`）、探针（`probes/`）与环境目录清单（`catalog.json`）。
- `libraries/`：共享文献库与科研数据源配置（`phasearticle.json`）。
- `cli/` 与 `forge/`：`phaseagent` 统一命令行入口、三级环境管理器、本地服务管理、配置校验、轨迹导出与技能构建工坊。

在包含 `.phaseagent/` 的项目或其子目录运行 `phaseagent` 即可打开交互终端。系统采用**纯 CLI 进程内本地直连模式**（无常驻后台守护进程与本地 TCP 端口）：每个课题的会话状态库（`.phaseagent/state/polymath.db`）、运行错误日志（`.phaseagent/logs/runtime.log`）与轨迹归档（`.phaseagent/traces/`）均在项目内独立隔离，支持多终端同时并行推进多个课题而互不干扰。多个进程连接同一本地文献向量库时，通过 `SCHOLAR_RAG_QDRANT_URL` 指向已运行的 Qdrant 服务。

`phaseagent --auto` 自动审核灰区操作，`phaseagent --full-auto` 以无人值守方式处理。两种模式都自动放行公共只读资源读取，直接拦截跨课题文件访问。审批配置见[重构与环境设计规范](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/docs/PhaSeAgent-%E9%87%8D%E6%9E%84%E4%B8%8E%E7%8E%AF%E5%A2%83%E8%AE%BE%E8%AE%A1%E8%A7%84%E8%8C%83.md#6-内置安全沙箱与自动审批收编-task-shell-与-permission-reviewer)。
