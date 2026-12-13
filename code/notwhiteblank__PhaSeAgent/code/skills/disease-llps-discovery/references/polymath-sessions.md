# Polymath 会话调度与产物协议

本文件只在 PhaSeAgent 工作区通过 Polymath 独立专业会话执行时使用。
科学流程来自 `disease-llps-discovery` Skill；顶层使用 `research-coordinator` Faculty。
旧 `disease-discovery` Faculty 是隐藏兼容入口，已有会话继续使用同一 Skill。

## 选择实际装配的专业实例

先用 `faculty_list` 确认当前实例实际加载的角色及 Skill/MCP 摘要，具体方法环境交专业角色核验。
没有该工具时使用宿主已有的安全能力目录，不读取凭据或模型配置查找能力。
各专业 Faculty 定义（`phaseagent/faculties/`）描述领域边界，不能据此假定
任一实例已加载全部 Faculty，或全部工作流都已通过实际方法验证。
下面是已有能力的可选映射，按本次问题选择，不要求同时运行所有角色。
不同疾病的实例名称使用本次启动说明提供的映射，不回到其他疾病的旧实例。

| 已有 Faculty | 可分派职责 | 常见产物 |
| --- | --- | --- |
| data-query | 比较数据源/可及性/临床对照/患者结构，取数，IDR 资源及身份映射 | data_plan.json、dataset_candidates.tsv、manifest.json、identity_map.tsv、disease_evidence.tsv、idr_catalog.tsv |
| single-cell | 审核设计，QC/注释/患者级对比与细胞背景 | gene_evidence.tsv、cell_annotations.tsv、sample_qc.tsv、pseudobulk counts/metadata、report.md |
| condensate-research | 独立 IDR/相分离领域：IDR 注释/预测、PhaSePred、序列模式、LLPS 证据/机制与验证建议；区分全长和片段 | llps_predictions.tsv、idr_panel.tsv、analysis_report.md |
| protein-research | 共享蛋白身份、功能、定位、通路和一般序列背景；把 IDR/LLPS 专题交给 condensate-research | identity_map.tsv、FASTA、protein_background.tsv、report.md |
| idr-prediction | 保留的轻量 IDR 兼容入口；按实际装配执行单项无序区分析，新领域划分中属于 condensate-research 的无序区模式 | idr_annotations.tsv、report.md |
| deep-research | 首轮检索疾病关键蛋白依据；评分后逐候选阅读 LLPS/疾病机制文献、整理进展与查新范围 | novelty.tsv、literature_evidence.tsv、sources.jsonl、research_report.md |
| genetic-analysis | 审核遗传证据资格；Catalog 查询与真实关联/精细定位/共定位分开；旧 gwas-analysis 仅在实际加载时使用 | genetic-evidence.tsv、data-audit.json、report.md、日志 |

数据来源按问题选择；数据查询/方案不能冒充完成的差异或遗传分析。
需要尚未装配的专业能力时记录具体缺口，继续可独立推进的任务。

## 宿主边界

默认保持协调 Faculty，通过 `task` 分派固定各自主责 Faculty 的独立 Polymath 子会话，
记录真实 task/session ID、parentID、历史与产物。专业角色以正常答复交回，
不通过 `faculty_switch` 切回，也不默认递归分派。不要把串行切换 Faculty 或 Codex
子 Agent 当成 Polymath 多 Agent。不要修改 Polymath/RAG 核心实现。

当前实例是否开放 `task` 以实际工具列表为准；没有时明确记录独立会话调度能力缺口，
未经用户要求不自动改为串行 `faculty_switch`，也不寻找认证文件拼接本机 API。
顶层不挂科研 MCP，专业子会话使用自己的 Skill、环境与 MCP。Skill 声明和
workflow 的 `depends_on` 不会自动安装工具、创建会话或放开专业 Skill 白名单。

用户只需提出科学问题，协调者自行安排任务卡、角色和调用，不要求用户补写内部调度指令。

对子会话授予本次已授权公开下载、成果写入和预算内计算所需的权限，并将用途
写入 manifest。bash allow 不提供 OS 目录隔离，也不代替文件工具的目录授权。
受控资源、外部发布等超出当前授权的动作按实际权限处理。

## 共享任务目录与输出协议

使用宿主提供的工作区。每次研究创建唯一的任务目录，向子任务传实际绝对路径：

```text
<workspace>/<task-directory>/<run-id>/
  manifest.json                 # 顶层唯一写入：疾病、角色、session ID、依赖、参数与最终状态
  decisions.md                 # 顶层数据方案、阈值/排序与取舍的理由
  jobs/<role>/<job-id>/
    prompt.txt                 # 发送给该 session 的原文
    task.json                  # task 的原始返回及真实父子会话标识
    history-<round>.json        # 原生 history 响应，可分页保存
    status.json
    result.json
    provenance.jsonl
    artifacts/                 # 专业角色独占的输出，包含表格、报告、日志
  candidates.tsv               # 顶层汇合的候选表
  panel.tsv                    # 顶层汇合的 IDR 实验建议面板
  report.md                    # 发现、证据限制与下一步
  status.json
```

`run-id` 使用唯一时间戳或显式研究标识；时间写出时区，用户可见时间遵循当前会话约定。每个角色只写自己的 `jobs/<role>/<job-id>/`；共享输入通过绝对路径只读引用。不要让多个角色共同写候选表、manifest 或同一结果文件。源数据存储可由 data-query 在任务目录内选择，并把绝对路径与复用规则写进 data_plan；既有缓存可只读复用，不覆盖已有研究结果。

每个任务的 `status.json` 至少包含：

```json
{
  "run_id": "<run-id>",
  "job_id": "<job-id>",
  "role": "<role>",
  "instance": "<instance>",
  "faculty": "<faculty>",
  "session_id": "ses...",
  "status": "queued|running|completed|partial|blocked|failed|needs_input",
  "started_at": "<ISO8601 with timezone>",
  "updated_at": "<ISO8601 with timezone>",
  "artifacts": ["<absolute path>"],
  "executed_steps": [],
  "missing_evidence": [],
  "reason": null,
  "next_action": null
}
```

`result.json` 记录科学问题、实际输入、实际方法与版本、处理数量、主要结果、限制及产物。`provenance.jsonl` 为每条可用证据记录来源、URL/数据库 accession、数据 release、获取日期、原始文件/查询命令、对象标识和证据定位；下载文件可记录 checksum。不能把命令模板、示意数据、计划或模型回复当作实际执行结果。

专业 Faculty 的既有结果结构优先保留。任务卡明确上述文件的实际路径和字段映射，
协调层补 status/result/provenance 摘要，不要求改写底层组件实现以适配文件名。

用户要求冻结交付时，候选全集、排序及推荐标记就绪后，再发布最终完成标记。
宿主使用 `completion.json` 时，记录 completed/partial、结果路径、计数、未解决
缺口和候选文件校验值；先写临时文件再原子替换完成标记。工作区及文件名由
本次任务记录给出，不把具体研究编号或旧任务路径写成通用约定。

状态判定：`completed` 表示该角色已完成明确分派的任务且产物可核查，不表示候选已经证明致病；`partial` 表示已取得真实结果但约定内容仍缺失；`blocked` 表示明确的技术/数据阻碍；`needs_input` 表示实际需要用户作答或处理权限；`failed` 必须给失败原因与日志。空结果在查询范围完整且无来源错误时可以是完成，来源失败、截断结果或未运行必须单独标记。顶层不得把 blocked/failed 角色汇总成 completed。

## 原生 V2 调度方法

默认使用当前会话的 `task` 工具，不由模型通过 CLI 装配实例或自行创建认证客户端。
起步先检查本次已有 research_plan、manifest、任务状态和 results，核对已验收产物的输入版本，
从未完成处续接。迁移为独立子会话不重复取数、预测或文献调查。

新任务的结构化输入为：

```json
{
  "description": "本次专业任务的简短说明",
  "faculty": "data-query",
  "prompt": "完整科学问题、真实任务卡路径、输入及版本、独占输出目录、交付要求、预算、停止条件和验收"
}
```

`faculty` 必须来自实际能力目录。`task` 前台等待独立专业会话交回，返回
`task_id`、`parentID`、`faculty`、`status` 和 `output`；`status` 为 `returned`、`failed`
或 `incomplete`。`returned` 表示执行交回，不表示研究验收通过。保存原始返回及真实标识，
在任务记录中以 `task_id` 关联专业 session。子会话默认不可递归分派，不传 `background` 参数。

输入就绪且互不依赖的 `task` 调用可并行，各任务独占自己的 job 目录。
不要等待一个长任务结束才安排其他独立证据线；依赖任务须先验收上游输入。
同一数据、输入版本与分析设计的共享步骤只安排一次，其余领域只读引用结果。

评分任务卡写明全部合格对象的名单和版本、当前批次、已完成覆盖以及剩余对象的续算安排。单批资源估算用于安排批次，候选池包含所有合格对象。只在用户明确总预算或实际资源确实受限时标记 `partial`，并列明待评分对象和限制来源。

返工或追加批次时，在 `task` 输入中提供已有的 `task_id`，追问本协调者的直接子会话，
并保持原 Faculty；不能续接历史根会话、别的父会话的任务或更深层后代。
迁移前的旧会话不符合这一归属条件时，先读取可信产物，再为剩余工作创建新子任务，
不因无法复用会话 ID 而重复已经验收的计算。

每次返回后检查真实文件、方法日志、数量、来源和未决请求；不能只看最后一句助手文本。
专业角色保持主责，完成、部分完成或受阻时保存产物与恢复入口，以正常答复返回协调者。
协调者验收结果后安排后续任务，执行返回和科学验收分别记录。

已有宿主集成需要核查时，可通过已授权客户端查询 `v2.session.get/list/history/active/wait`
及 `v2.session.permission.list/question.list`。这些是集成与运维接口，不是缺少 `task` 时的模型补救入口。
清单按游标分页；history 的 `after` 是最后已读事件的 `durable.seq`，不是事件 ID，
单页 `limit` 不超过 100。`wait` 只表示 agent loop 进入空闲，未决权限或问题须单独核查。
不读取宿主认证文件，不打印完整实例生成配置；字段和授权范围以当前 schema 与宿主权限为准。

子会话沿用本次已授权的输入访问、公开数据获取、成果写入和预算内计算范围，
只写各自独占目录。共享数据和 Skill 不代表可以共用可写结果目录或 RAG writer；
已有独立实例仍保持各自状态和资源隔离，不为本次研究修改 RAG 或 Polymath 实现。

## 分派与验收

每次分派包含完整研究问题、Faculty/实例、run/job/session 标识、实际输入绝对路径、
独占输出目录、数据资格/方法/版本、预算、provenance、状态与验收条件；不假设
专业会话看得到顶层历史。初轮没有文件时安排按职责获得数据，不虚构路径。

检查实际文件存在且结构可解析、处理数量一致、来源可追溯、对象/方向/序列坐标
一致，方法日志与结论一致，再回派必要修正。顶层只报告已核查的结果和真实缺口。
候选只称潜在疾病关联/待验证，不能以提交任务、idle 或片段预测代替科学验收。
