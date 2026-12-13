---
name: phaseagent-customizer
description: 通过对话创建或修改科学分析 Skill（支持从零构建或从当前已跑通的科研会话沉淀）、微调 Faculty 提示词/权限与环境绑定，并维护项目级（.phaseagent/project.json）或用户全局级（$PHASEAGENT_HOME/config.json）配置。仅在用户明确提出定制 Skill、沉淀工作流、增改 Faculty 或调整挂载配置时使用；不用于直接执行常规科研分析任务。
---

# PhaSeAgent 科学分析定制与 Skill 构建指南

本技能用于在会话中安全地新增或修改科学分析 Skill、自定义 Faculty，以及调整 `faculty_overrides` 绑定关系。整合了开源 `skill-creator` 的“创作—实测—触发调优”闭环与科学分析 Skill 工程规范，所有定制修改必须遵守以下流程。

## 1. 选择入口与作用域

### 两条构建入口
- **从零构建（New Skill）**：先对齐输入形态、科学问题、输出交付与所需官方环境池，再生成结构。
- **从会话沉淀（Distill from Session）**：从当前或刚跑通的科研会话中提炼可复用步骤——将确定性计算抽进 `scripts/`，将参数依据与排障经验抽进 `references/`，并将交互假设收束为标准输入参数。

### 作用域落点
默认落入**项目层**，仅在用户明确要求跨课题复用时写入**用户全局层**；禁止直接修改仓库内置只读基准（除非处于开发维护模式）。

| 层级 | Skill 目录 | Faculty 目录 | 绑定配置文件 |
| --- | --- | --- | --- |
| 临时层（单次试探） | 会话临时目录 | — | 运行时临时覆盖 |
| 项目层（默认） | `<project_root>/.phaseagent/skills/<skill-name>/` | `<project_root>/.phaseagent/faculties/<faculty>.md` | `<project_root>/.phaseagent/project.json` |
| 用户全局层 | `$PHASEAGENT_HOME/skills/<skill-name>/` | `$PHASEAGENT_HOME/faculties/<faculty>.md` | `$PHASEAGENT_HOME/config.json` |

## 2. 按需阅读内部规范（完全自洽）

- **新建或修改 Skill 前**，必须先读取 [references/skill-authoring.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phaseagent-customizer/references/skill-authoring.md)（含科学分析 6 项硬准则、渐进披露结构、触发调优、`evals/` 冒烟自测与标准模板）。
- **新建或覆写 Faculty 前**，必须先读取 [references/faculty-authoring.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/phaseagent-customizer/references/faculty-authoring.md)（含增量绑定优先原则、合法 frontmatter 字段与模板）。

通用硬约束：
1. **纯净标准头部**：`SKILL.md` 的 YAML frontmatter 仅保留 `name`、`description`（以及可选 `metadata`）。**严禁在 `SKILL.md` 中硬编码归属 Faculty（禁止出现 `faculties:` 字段）**。
2. **无个人路径与环境硬编码**：禁止写入本机个人绝对路径，禁止手写 `conda activate` 或往官方池静默 `pip install`。
3. **脚本可自检**：`scripts/` 下脚本须支持 `--help` 与显式输入/输出参数，失败返回非零退出码并在 `stderr` 报错。

## 3. 科学 Skill 实测闭环（先验效果，再挂载）

写入正式挂载前，必须完成三项检查：

1. **静态确定性校验**：运行 `phaseagent validate` 校验目标 Skill、Faculty 与配置：
   - YAML frontmatter 语法及必填字段（无 `faculties:`）；
   - `references/`、`scripts/` 内部链接无断链，无宿主绝对路径；
   - 脚本通过语法检查（`py_compile` / `bash -n`）及 `--help` 自检。
2. **迷你阳性样例端到端自测（`evals/`）**：
   - 若 Skill 含计算脚本或分析流程，用极小阳性对照样例（如 1 条已知序列或迷你测试表）跑通一次，核验输出列名、数值尺度范围且无意外 `NaN`；
   - 可将“带 Skill vs 不带 Skill/旧版”的关键行为差异记录在 `evals/` 用例中，确保新增 Skill 确实提升了准确性或稳定性。
3. **`description` 触发核查（正例 + 负例）**：
   - 检查 2～3 条**应当触发**的真实研究者提问与 2～3 条**容易混淆但不应触发**的邻近提问，确保 `description` 覆盖输入形态、核心能力及“何时不用（When NOT to use）”边界。

**任一项失败必须先修复，未通过前不得正式挂载。**

## 4. 显式增量绑定（`add_skills` / `remove_skills`）

新增 Skill 后不会自动对所有角色可见，必须在 `.phaseagent/project.json` 或 `$PHASEAGENT_HOME/config.json` 的 `faculty_overrides` 中**显式增量挂载**到目标角色：

```json
{
  "faculty_overrides": {
    "<target-faculty-name>": {
      "add_skills": ["<new-skill-name>"],
      "remove_skills": [],
      "add_environments": [],
      "remove_environments": []
    }
  }
}
```

## 5. 向用户确认与热生效

1. 正式落盘前，向用户列出拟写入的文件路径、增量 `faculty_overrides` 绑定、`phaseagent validate` 及迷你样例自测结果，经用户明确确认后再写入正式目录。
2. 写入完成后触发配置刷新，使新 Skill 或 Faculty 在当前会话内即时生效。
