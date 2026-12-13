# 研究记录与报告契约

本文件是 `research/<run-id>/` 三件产物的字段与校验契约，Skill 内的 `scripts/validate-research.py` 按此实现。核心字段不可改名；来源对象允许额外字段。

## 1. research.md

保存：研究问题、假设、范围、预算与已用量、调查方向、简要检索日志（查询/来源/日期/结果用途）、当前结论、缺口、待完成 job、下一步。

- 初始化后在文件顶部写入**研究目录绝对路径**；后续工具使用该路径。
- 切换 Faculty 时交接其绝对路径；返回后先读文件并检查任务状态。
- 预算与已用量在检查点更新；无法可靠获得用时记 `unknown`，不编造。
- 记录停止原因：`sufficient_evidence` / `budget_reached` / `source_blocked` / `user_stopped`。

## 2. sources.jsonl

UTF-8 JSONL，每行一个来源对象。稳定 `source_id` 任务内唯一；更新已有行，不追加冲突的同 ID 行（写临时文件校验后替换，无多写者设计）。

最小字段：

| 字段 | 类型与约束 |
| --- | --- |
| `schema_version` | 整数 `1` |
| `source_id` | `S001` 等；任务内唯一 |
| `title` | 非空字符串，用核实后的标题；未知则明确写“待核实” |
| `identifiers` | 对象；可含 `doi`、`pmid`、`pmcid`、`arxiv`，未知字段省略；值为字符串 |
| `url` | 原始来源 URL 或 `null`；不得编造链接 |
| `source_type` | `primary_study` / `review` / `guideline` / `documentation` / `other` / `unknown` |
| `publication_status` | `preprint` / `published` / `other` / `unknown` |
| `retrieved_at` | 带时区的 ISO 8601 字符串 |
| `access_tool` | 实际使用的工具名字符串 |
| `content_status` | `full_text` / `abstract_only` / `metadata_only` / `unknown` |
| `content_status_basis` | 状态判断依据字符串；不能空填“已验证” |
| `read_scope` | 字符串数组，表示实际读过的范围；只发现未阅读时为空数组 |
| `related_source_ids` | 来源 ID 数组；默认空，关系说明写 `notes` |
| `library` | 对象，含 `status`、`content_status`；可含 `kb`、`doc_id`、`job_id`、`reason` |
| `evidence` | 证据对象数组；未读来源为空数组 |
| `notes` | 字符串，保留限制、冲突、版本关联等 |

`library.status`：`not_requested` / `pending` / `indexed` / `failed`。`library.content_status` 用与 `content_status` 相同的枚举。

### 证据对象

每个证据对象包含：

| 字段 | 约束 |
| --- | --- |
| `evidence_id` | 任务内唯一，如 `E001` |
| `statement` | 原文信息的忠实摘要 |
| `locator` | 章节/表图标签/工具文本分页等**实际定位**；必须区分工具文本分页与原文页码；不能编造图表标签 |
| `basis` | `full_text` 或 `abstract_only` |
| `interpretation` | 你的推断，可为空字符串 |
| `limitations` | 限制，可为空字符串 |

未知正文级别不能创建 `basis: full_text` 的证据（即来源 `content_status` 非 `full_text` 时，其证据 `basis` 不得为 `full_text`）。

这是可复核记录，不是知识图谱：无需逐句建 claim，也不要求保存大量原文。

`evidence_id` 必须在**整个任务内跨所有来源全局唯一**（如 `E001`、`E002`… 跨来源连续编号），不要按来源各自从 `E001` 重新编号；否则 `[Sxxx:Exxx]` 引用会产生歧义，校验器会以“evidence 属于其他来源/重复 evidence_id”拒绝。

## 3. report.md

至少包含：研究问题与范围、主要结论、证据综合、分歧与不确定性、未解决问题、研究限制与停止原因、参考来源。格式可随任务调整。

- 关键事实性结论就近附稳定引用，如 `[S001:E001]`；概括多个证据时分别列出引用。
- 参考来源保留 `S001`、标题与可获得的 DOI/PMID/链接；本地独有文档保留 `kb/doc_id`。
- 推断明确标注，并引用其证据前提。
- 不能声称阅读了未读正文；仅摘要来源显式标注；重复引用同一研究不描述为多项独立证据。
- 新提出、尚无直接证据的假设标为“待检验”，不强行添加不相干引用。

## 4. 校验（scripts/validate-research.py）

`python3 "<deep-research-skill-dir>/scripts/validate-research.py" "<absolute-research-run-dir>"` 检查；两个占位符分别替换为当前加载的 Skill 目录和研究目录的绝对路径：

- 三个文件存在（`research.md`、`sources.jsonl`、`report.md`）。
- `sources.jsonl` 每行是合法 JSON 对象；结构与枚举合法；`schema_version == 1`。
- `source_id` 唯一；`evidence_id` 全局唯一；`related_source_ids` 指向存在的 `source_id`。
- `report.md` 中 `[Sxxx:Exxx]` 引用有效：`Sxxx` 存在、`Exxx` 存在且**属于该来源**。
- `library.status == indexed` 必须有 `kb` 与 `doc_id`；`library.status == pending` 必须有 `job_id`。
- 全文证据与内容级别一致：`content_status` 非 `full_text` 的来源不得含 `basis: full_text` 的证据。
- `retrieved_at` 为带时区的 ISO 8601 字符串。

发现结构错误以非零退出码和可定位信息（文件、行/对象、字段、原因）报告；全部通过返回 0。脚本不访问网络、不写入论文库、不自动改写报告、不调用模型。**校验通过仅表示结构与引用关联有效，不证明原文支持结论**；语义核对仍需阅读证据。

## 2026-10-05 校验契约补充

- `metadata_only` 或 `unknown` 来源的 `evidence` 必须为空；取得摘要后才可升级为 `abstract_only` 并记录摘要证据。工具执行结果、job 状态和导入诊断放在 `research.md` 操作日志，不伪装成论文证据。
- 有证据的来源必须填写非空 `read_scope`；证据 `statement` 与 `locator` 必须为非空字符串。
- `research.md` 和 `report.md` 中的 `[Sxxx:Exxx]` 都须指向正确来源。调整证据编号时同步更新两份文件，不只修改最终报告。
- 枚举的值必须是字符串，`schema_version` 必须是整数 1（布尔值不接受）。校验失败返回文件/行/字段诊断，不能因输入类型错误抛出未处理异常。

## 新任务的证据与审查扩展（2026-10-13）

继续使用来源 schema_version=1，不强制迁移历史记录。新任务的核心证据增加 `context` 对象：`object`、`design`、`task_or_intervention`、`comparator`、`outcome`、`scope`，值为实际原文提供的信息字符串；未提供写 unknown，并在结论审查中说明该缺失的影响。例如 object 是 human GRB7 还是 paralog GRB2；task 是跨物种注释还是扰动迁移。context 保留对象与设置，不把自由文本中相似关键词当成同一实验。

有工具管理的正文可添加 `document_id`、`read_event_ids`，证据定位包含章节、工具 block/char 或实际 PDF 页码。原文 PDF 页码与解析 Markdown 行号分开；关键图表用原图/原页核对。工具返回 unknown 的 PDF/HTML 在读过真实正文后，可以按实际内容登记 full_text 并写 content_status_basis；不能因下载成功或文本长度升级。

新任务的结束条件和核心结论审查保存在 `research-state.json`，字段见 [研究控制](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/deep-research/references/research-control.md)。claims.text 对应报告中的核心结论原句；不需要给每句话编号。审查应具体核对对象、条件、任务、方向、数值、引用前提与反证，不能仅检查 sources 中的模型生成摘要。

研究未命中属于 `tool-events.jsonl` 的检索观察，而非论文 evidence。负向查新结论引用检索范围和事件记录；不向一篇无关论文添加“未报道”的 evidence。版本关联使用 related_source_ids；可另加 study_id 表示经核实的同一研究。

新报告应包含：直接回答与适用条件、围绕子问题的证据综合、反证/冲突及其解释、建议与能改变判断的下一步、剩余缺口、覆盖/实际阅读限制及停止依据。无需为每个任务套固定篇幅。表图与正文由同一证据记录派生。

结构校验仍是 validate-research.py。research-control.py check 另外验证填写的研究覆盖、引用、审查和停止记录的一致性，不自动证明语义支持，也不代替宿主对工具调用的完整审计。
