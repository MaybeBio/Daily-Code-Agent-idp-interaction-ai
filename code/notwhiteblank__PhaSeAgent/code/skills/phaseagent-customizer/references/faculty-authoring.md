# Faculty 定制与覆写指南

修改已有角色的技能/环境挂载时，**优先在项目或全局配置文件里做增量绑定**（`faculty_overrides`），只有需要新增全新角色或修改角色系统提示词、权限与工作区策略时，才新建或覆写 Faculty Markdown 文件。

## 一、优先使用增量配置（不覆写整个 `.md`）

在 `<project_root>/.phaseagent/project.json` 或 `$PHASEAGENT_HOME/config.json` 中使用 `faculty_overrides`：
- `add_skills` / `remove_skills`：在全局基准技能列表上增减，不冲掉原有能力。
- `add_environments` / `remove_environments`：在全局基准环境池上增减。

## 二、新建或覆写 Faculty Markdown 规范

文件位置：`<project_root>/.phaseagent/faculties/<faculty-name>.md`（或全局 `$PHASEAGENT_HOME/faculties/<faculty-name>.md`）。

合法 YAML frontmatter 字段：
- `description`（必填）：角色一句话定位。
- `base`：`replace`（完全自定义）或 `inherit`（基于同名内置角色继承）。
- `context`：通常为 `summarize`；`context_needs` 说明上下文摘要需保留的关键要素。
- `skills`：该角色可见的 Skill 名称列表。
- `environments`：授权使用的环境池名称列表（须存在于官方/项目/全局环境清单中）。
- `workdir`：`{ policy: inherit | scratch }`。
- `exports`：标准产物路径 glob 列表。
- `mcp`：额外 MCP 配置（通常留 `{}`）。
- `permission`：工具权限映射（如 `bash: allow | ask | deny`、`task: deny`、`webfetch: allow | deny`）。

## 三、最小 Faculty 模板

```markdown
---
description: <一句话说明该领域专家的职责边界>
base: inherit
context: summarize
skills:
- <skill-name>
environments:
- <env-pool-name>
workdir:
  policy: inherit
exports: []
mcp: {}
permission:
  bash: allow
  task: deny
---

# <角色名称>

## 职责与边界
- 说明该角色负责哪类科学问题、不越权处理哪些跨领域任务。

## 执行规范
- 明确输入核对、工具调用与交付产物要求。
```
