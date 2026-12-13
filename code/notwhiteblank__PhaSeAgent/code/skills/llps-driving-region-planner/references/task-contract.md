# 任务交接与恢复

使用当前宿主提供的能力目录。Polymath 中先通过 `faculty_list` 核对实际加载的 Faculty、Skill 和可见能力，再用 `task` 派发给实际主责。`protein-research` 提供蛋白背景、组装和界面信息，`deep-research` 核查原始实验依据。

| 阶段 | 主责 Faculty 与 Skill | 交回给协调者的结果 |
| --- | --- | --- |
| 区段定位 | `condensate-research` → `phase-separation-region` | 参考序列版本、候选 ID 和坐标、区段类型、构建体映射、定位结果和来源。 |
| 驱动力初探 | `condensate-research` → `skill({ name: "phase-separation-predict", resource: "references/driver-evidence.md" })` | 按候选 ID 交回 `driver_status`、`driver_hypothesis`、`driver_evidence_refs`，附组分、条件、竞争解释及可区分的比较。 |
| 新模拟设计与执行 | `molecular-design` → `md-plan-study` 组织方案，由执行者选用适用的模型、工具和分析入口 | 模型适用性、参考与对照、观测量、采样和验收标准。执行任务还需交回真实轨迹或其可复核路径及对照结果。 |
| 既有模拟核查 | `molecular-design` → `md-audit-study` | 逐观测量核查输入、模型、轨迹和采样。确认与当前参考、对照和条件的匹配情况，并指出可复用的结论和待补的比较。可直接利用已按同一标准验收的结果。 |

区段定位与驱动力初探可以同一任务交回。驱动力摘要尽量指向已核对的区段和相互作用对象，若仍未决，写明目前最可解释的探索性比较。规划新模拟时传入该摘要，核查已有模拟时也传同一摘要，以确认真正覆盖的假设和终点。模拟工具、模型参数或运行资源缺失时记录具体阻塞，继续独立证据分支。

PTM 相关任务按 [修饰依赖的驱动力](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/llps-driving-region-planner/references/ptm.md) 交接位点、修饰状态、来源与构建体映射。轨迹复用同时核对实际拓扑中的修饰残基和两侧匹配条件。磷酸化任务附电荷图及源表、pH 与位点电荷假定、候选接触和最小对照。驱动力摘要注明比较要区分链内变化、同类链间作用还是伙伴作用，并给出对应读出。

每次派发保存任务卡，写清原问题、本任务要判别的问题、引用的序列和构建体版本、条件、输入及依赖、独占输出目录、最小交付、验收标准、预算和停止条件。调用 `task` 时传 `description`、`faculty` 和含真实任务卡路径的 `prompt`。以宿主 schema 为准。记录真实 `task_id`、`parentID`、`faculty`、`status` 和返回结果。续接允许恢复的直接子会话时保留原 Faculty。用有效输入、真实产物及科学判据验收任务。

## 内部计划和返回格式

需要交给执行引擎或支持断点恢复时，保存结构化 DAG。任务 `depends_on` 引用真实上游任务 ID，已通过验收的产物可以直接作为输入。门控决策记录实际依据、开放的任务和待解决问题。重规划时更新受影响的任务与依赖。简单任务用短计划和现有任务卡即可。下列 JSON 是内部计划示例，用于说明依赖和门控。执行调用使用宿主原生字段。

```json
{
  "analysis_plan_id": "example-region-screen",
  "question": "给定体系中，候选区段是否改变链间接触？",
  "target_profile_ref": "inputs/target-profile.json",
  "depth_level": "L1",
  "mode": "plan_only",
  "status": "planned",
  "tasks": [
    {
      "task_id": "region",
      "owner": "condensate-research",
      "depends_on": [],
      "required": true,
      "status": "planned",
      "objective": "核对该连续 IDR 的候选区间和构建体边界",
      "inputs": ["inputs/target-profile.json"],
      "expected_outputs": ["results/region/summary.json"],
      "success_criteria": "候选区间映射到核验后的序列并标明证据和分辨率"
    },
    {
      "task_id": "driver",
      "owner": "condensate-research",
      "depends_on": ["region"],
      "required": true,
      "status": "planned",
      "objective": "用 phase-separation-predict 的驱动线索评估提出链间接触假设及可区分的比较",
      "inputs": ["inputs/target-profile.json", "results/region/summary.json"],
      "expected_outputs": ["results/driver/summary.json"],
      "success_criteria": "指出具体区段、相互作用对象、条件、支持证据和仍待区分的解释"
    },
    {
      "task_id": "md",
      "owner": "molecular-design",
      "depends_on": ["region", "driver"],
      "required": true,
      "status": "planned",
      "objective": "用 md-plan-study 为驱动假设设计对照 MD，下游执行比较参考体系和区段对照的链间接触",
      "inputs": ["inputs/target-profile.json", "results/region/summary.json", "results/driver/summary.json"],
      "expected_outputs": ["results/md/summary.json"],
      "success_criteria": "两侧条件可比，接触统计与不确定性可追溯，实际轨迹通过预定质控"
    }
  ],
  "decision_gates": [
    {
      "gate_id": "md-readiness",
      "after_tasks": ["region", "driver"],
      "before_tasks": ["md"],
      "criteria": "写清驱动假设或探索性问题及比较范围，确认可比较构建体、模型、执行资源和终点验收标准"
    }
  ]
}
```

示例列出后续执行的依赖。当前 `plan_only` 的交付是模拟方案，真实执行时才按示例中的轨迹判据验收。任务返回摘要保留 `task_id`、实际状态、输入版本、候选区间或比较对象、观测值与单位、质控、证据路径、局限和恢复条件。模拟摘要附实际模型、采样范围、对照结果以及它对主假设和替代解释的支持范围。轨迹及逐残基大表从产物路径按需读取。

计划、真实执行和科学验收各自记状态。报告复用有效输入与结果，记录区域、实验和模拟之间尚未闭合的问题。任务受阻时，可继续复核候选或整理已有证据。完成判定以必做模拟以及原科学问题的实际覆盖为准。
