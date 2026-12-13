# 研究控制契约（新任务 v2）

既有 sources schema_version=1 保持兼容。新任务追加 `research-state.json`、`tool-events.jsonl`；不回写旧研究，不从摘要数量推断深读。

## 脚本

- `research-control.py init <run-dir> --question <text>`：创建唯一新目录和五件产物，默认预算 20/10/45，可用 `--searches`、`--deep-reads`、`--minutes` 覆盖。目录存在时拒绝覆盖。
- `event <run-dir> --kind discovery|read|metadata|fetch|other --tool <name> --detail '<json>' [--event-id <host-call-id>]`：登记已观察调用；同 event_id 重放不重计。origin 默认 observed，服务自动记录使用 service。
- `stats <run-dir>`：已记录调用、合格深读、实际经过墙钟；不包括未捕获调用。
- `check <run-dir>`：检查状态、来源引用、反证、审查及停止理由一致性，非语义证明。

Agent 直接更新 JSON。模板中的空 branches/claims 必须按任务填写，不能靠空状态通过最终检查。

## 状态示例

```json
{
  "schema_version": 2,
  "question": "研究问题",
  "started_at": "2026-10-13T10:00:00+08:00",
  "budgets": {"discovery_searches": 20, "deep_reads": 10, "wall_minutes": 45},
  "event_capture": "partial",
  "branches": [{
    "branch_id": "B001", "question": "核心子问题", "required": true,
    "status": "answered", "answer": "有范围限定的回答",
    "evidence_refs": ["S001:E001"], "negative_search_event_ids": [],
    "alternatives_tried": [], "remaining_gap": "",
    "counterevidence": {"status": "searched", "summary": "具体查询和所得反证或限定", "event_ids": ["call-2"]}
  }],
  "claims": [{
    "claim_id": "C001", "text": "报告核心结论", "branch_ids": ["B001"],
    "evidence_refs": ["S001:E001"], "support_level": "full_text", "disposition": "asserted",
    "audit": {"verdict": "supported", "checked_refs": ["S001:E001"], "rationale": "对象、任务、条件、方向和阅读范围相符的核对依据"}
  }],
  "deep_reads": [{"source_id": "S001", "evidence_refs": ["S001:E001"], "sections": ["Methods", "Results"]}],
  "stop_reason": "sufficient_evidence", "stop_explanation": "逐分支完成依据"
}
```

分支：pending / active / answered / blocked。answered 必须有证据引用，或有 `negative_search_event_ids` 支持有边界的未命中回答；只引用实际 discovery 事件，不能用“论文没提到”证明不存在。blocked 记录具体替代尝试和 remaining_gap。

反证状态：pending / searched / not_applicable。searched 关联实际检索事件；not_applicable 说明任务相关理由，例如纯标识核实，不能泛填“无反证”。

核心结论均进 claims，无需逐句建图。support_level：full_text / abstract_only / inference / search_scope；disposition：asserted / hypothesis / omitted。推断要有前提；search_scope 结论关联有边界的负向检索分支。audit.verdict：pending / supported / qualified / unsupported；asserted 只接受 supported/qualified，并核对所有引用。

deep_reads 是已完成关键正文核对的来源版本，列出实际章节和全文证据；按 source_id 去重。同源版本关联，不夸大独立研究数。

event_capture 默认 partial：本 MCP 仅自动捕获自身调用，其他工具需宿主日志或观察登记；complete 前须取得完整宿主历史。脚本报告已记录量，不声称完整总量。失败、重试也记录，发现型调用失败仍计预算。

墙钟为 started_at 到检查时的实际经过时间，包含暂停和空闲。续作新预算需明确记录新阶段，不能改历史用量来声明耗尽。

sufficient_evidence 要求必需分支全部 answered、反证处理完成、每个必需分支有经审查的核心结论。source_blocked 要求必需 blocked 分支及替代尝试。budget_reached 要求记录的检索、合格深读或墙钟确实达到预算。阶段交付仍要求报告核心结论的审查和引用一致；未知或不支持的判断只列问题/假设，不断言。
