# 对象关系与证据边界

使用 deep-research 的 `sources.jsonl`：证据保存在来源对象的 `evidence` 数组内，
字段及 `[Sxxx:Exxx]` 引用按 `skill({ name: "deep-research", resource: "references/report-contract.md" })`。
不要把旧执行器独立的 evidence.jsonl、模型提取缓存或 evidence/v3 当作当前
Agent 的必需产物。来源结构允许扩展字段。

每条与目标蛋白有关的证据，补充 `target_keys`（规范对象键数组）和
`studied_object`（实际研究分子、物种、构建体）。例如证据只研究一个人源 FUS
片段，需说明片段与人源 canonical 对象的关系，不能写成整个蛋白在所有条件下
都已验证。确实同时支持多个对象时可列多个 key；仅为候选时不提前建立确认关系。

需要时记录 role、实验体系、条件、区域或调控因素，未知就明确说明，不强制
为每篇论文填满同一套提取表。statement 保留原始观察，interpretation 表达
助手推断，limitations 记录适用边界；作者解释可单独记录，不能冒充观察。
定位须来自实际阅读的章节/图表/文本分页。短引文可用于核对，不要求复制大量原文。

报告引用必须回到共享来源中正确的 evidence，并核对目标关系：

- A 蛋白的观察不能因为同篇论文也出现 B 而归给 B。
- 不明物种的关系保留暂定状态；表达宿主不能作为分子来源物种。
- 预印本与正式版本相关联，同一研究的多个页面不算独立验证。
- content_status 与 read_scope 分别记录；拥有全文不能升级仅摘要支持的结论。
- 不可得、截断和未读资料是覆盖限制，不是负面科学证据。

`python3 <deep-research-skill-dir>/scripts/validate-research.py <research-dir>` 复用 deep-research 原校验器，
检查结构、来源与引用、阅读状态；它不检查扩展的 target_keys/studied_object，
不验证实验解释。交付前由 Agent 核对对象归属及关键主张的原文支持。
