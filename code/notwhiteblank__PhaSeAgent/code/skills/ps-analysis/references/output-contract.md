# 交付与可追溯性

产物服务于用户问题，不要求 Agent 仿造旧执行器的 SQLite、任务哈希或预算账本。
相分离专题通常交付中文报告、结构化结果；批量增加对象总览和覆盖缺口。
单项查询可简化，以能复核实际结论为准。

建议组织：

```text
results/<task-id>/
  task.md                # 问题、研究目录、当前计划、判断、进度与待办
  targets.json           # 输入行、候选、规范身份、序列哈希和映射
  data/                  # 原始响应、FASTA、计算输出与来源/参数记录
  summary.tsv            # 批量概览及每对象完成情况
  proteins/<key>/
    result.json          # 身份、实际运行模块、数据、来源、限制与完成状态
    report.md            # Agent 对研究发现的综合解读，关联文献证据
research/<research-id>/
  research.md            # deep-research 研究记录，反向关联任务
  sources.jsonl          # 共享来源，证据嵌入各来源；不是旧 evidence.jsonl schema
  report.md              # Agent 撰写的文献综合报告
```

具体文件名可调整，引用路径必须准确。结果至少保留原始输入到对象映射、物种、
accession/异构体或 custom 身份、实际分析序列、工具参数与版本、来源日期和
缺失原因。坐标使用 1-based 闭区间，并记录来源坐标规则。

需要分析图时，在报告中关联实际图文件、可复算源表、对象范围和关键设置。批量图注明有效数与缺失原因，区段图保留各轨坐标映射和来源。已有图能回答同一问题时直接引用。图的解释与源表一并交接，便于用户另行委托论文排版或重绘。

文献使用 deep-research 的来源和引用契约 `[Sxxx:Exxx]`；逐蛋白报告指明所属
研究目录，跨研究引用不能只给一个裸编号。`llps-literature` 的
`skill({ name: "llps-literature", resource: "references/evidence-contract.md" })`
补充对象关系与科学判断边界。

文献结构检查使用 `python3 <deep-research-skill-dir>/scripts/validate-research.py <research-dir>`。
它仅检查 deep-research 文件结构、阅读状态与引用关联；对象归属和结论支持度
还需 Agent 核对。不能用旧 `ps-analysis validate` 检查上述新任务目录；旧校验器
只适用于旧 `ps-analysis run` 产物。
