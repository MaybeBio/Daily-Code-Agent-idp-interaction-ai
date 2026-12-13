import { afterEach, describe, expect } from "bun:test"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Effect } from "effect"
import path from "path"
import { disposeAllInstances, TestInstance } from "../fixture/fixture"
import { testEffect } from "../lib/effect"
import { Faculty } from "../../src/faculty"
import { Permission } from "../../src/permission"

const it = testEffect(LayerNode.compile(Faculty.node))

const rulesOf = (faculty: Faculty.Info, sessionID?: string) =>
  Faculty.Service.use((svc) => svc.rules(faculty, sessionID))
const workdirOf = (faculty: Faculty.Info | undefined, sessionID: string) =>
  Faculty.Service.use((svc) => svc.workdir(faculty, sessionID))

const base: Faculty.Info = { name: "reviewer", options: {} }

afterEach(async () => {
  await disposeAllInstances()
})

describe("faculty skill gating rules", () => {
  it.instance(
    "undefined skills produces no skill rules",
    () =>
      Effect.gen(function* () {
        const rules = yield* rulesOf(base)
        expect(rules.filter((rule) => rule.permission === "skill")).toEqual([])
      }),
    { git: true },
  )

  it.instance(
    "empty skills denies the skill permission globally",
    () =>
      Effect.gen(function* () {
        const rules = yield* rulesOf({ ...base, skills: [] })
        expect(rules).toContainEqual({ permission: "skill", pattern: "*", action: "deny" })
        expect(Permission.evaluate("skill", "anything", rules).action).toBe("deny")
        expect(Permission.disabled(["skill"], rules).has("skill")).toBe(true)
      }),
    { git: true },
  )

  it.instance(
    "whitelist denies skills outside the list and keeps listed skills",
    () =>
      Effect.gen(function* () {
        const rules = yield* rulesOf({ ...base, skills: ["customize-polymath"] })
        expect(rules).not.toContainEqual({ permission: "skill", pattern: "*", action: "deny" })
        expect(Permission.evaluate("skill", "customize-polymath", rules).action).not.toBe("deny")
      }),
    { git: true },
  )

  it.instance(
    "whitelist generates a deny rule per non-whitelisted skill",
    () =>
      Effect.gen(function* () {
        const rules = yield* rulesOf({ ...base, skills: ["some-other-skill"] })
        expect(rules).toContainEqual({ permission: "skill", pattern: "customize-polymath", action: "deny" })
        expect(Permission.evaluate("skill", "customize-polymath", rules).action).toBe("deny")
        expect(Permission.evaluate("skill", "some-other-skill", rules).action).toBe("ask")
        expect(Permission.disabled(["skill"], rules).has("skill")).toBe(false)
      }),
    { git: true },
  )
})

describe("faculty MCP gating rules", () => {
  it.instance(
    "undefined mcp produces no mcp rules",
    () =>
      Effect.gen(function* () {
        const rules = yield* rulesOf(base)
        expect(rules).toEqual([])
      }),
    { git: true },
  )

  it.instance(
    "whitelist denies configured servers outside the list with wildcard permission",
    () =>
      Effect.gen(function* () {
        const rules = yield* rulesOf({ ...base, mcp: { allowed: true } })
        expect(rules).toContainEqual({ permission: "blocked_*", pattern: "*", action: "deny" })
        expect(rules).not.toContainEqual({ permission: "allowed_*", pattern: "*", action: "deny" })
      }),
    {
      git: true,
      config: {
        mcp: {
          blocked: { type: "local", command: ["true"], enabled: false },
          allowed: { type: "local", command: ["true"], enabled: false },
        },
      },
    },
  )

  it.instance(
    "wildcard deny evaluates through Permission.evaluate",
    () =>
      Effect.gen(function* () {
        const rules = yield* rulesOf({ ...base, mcp: { allowed: true } })
        expect(Permission.evaluate("blocked_search", "*", rules).action).toBe("deny")
        expect(Permission.evaluate("allowed_search", "*", rules).action).toBe("ask")
      }),
    {
      git: true,
      config: {
        mcp: {
          blocked: { type: "local", command: ["true"], enabled: false },
          allowed: { type: "local", command: ["true"], enabled: false },
        },
      },
    },
  )

  it.instance(
    "wildcard deny hides tools through Permission.disabled and visibleTools",
    () =>
      Effect.gen(function* () {
        const rules = yield* rulesOf({ ...base, mcp: { allowed: true } })
        const tools = {
          blocked_search: {},
          blocked_update: {},
          allowed_search: {},
          bash: {},
        }
        const disabled = Permission.disabled(Object.keys(tools), rules)
        expect(disabled.has("blocked_search")).toBe(true)
        expect(disabled.has("blocked_update")).toBe(true)
        expect(disabled.has("allowed_search")).toBe(false)
        expect(disabled.has("bash")).toBe(false)
        expect(Object.keys(Permission.visibleTools(tools, rules))).toEqual(["allowed_search", "bash"])
      }),
    {
      git: true,
      config: {
        mcp: {
          blocked: { type: "local", command: ["true"], enabled: false },
          allowed: { type: "local", command: ["true"], enabled: false },
        },
      },
    },
  )

  it.instance(
    "server names are sanitized in deny rules",
    () =>
      Effect.gen(function* () {
        const rules = yield* rulesOf({ ...base, mcp: {} })
        expect(rules).toContainEqual({ permission: "my-server_*", pattern: "*", action: "deny" })
        expect(Permission.evaluate("my-server_tool", "*", rules).action).toBe("deny")
      }),
    {
      git: true,
      config: {
        mcp: {
          "my-server": { type: "local", command: ["true"], enabled: false },
        },
      },
    },
  )

  it.instance(
    "faculty permission rules precede gating rules",
    () =>
      Effect.gen(function* () {
        const rules = yield* rulesOf({
          ...base,
          permission: [{ permission: "edit", pattern: "*.h5ad", action: "deny" }],
          skills: [],
        })
        expect(rules[0]).toEqual({ permission: "edit", pattern: "*.h5ad", action: "deny" })
        expect(rules).toContainEqual({ permission: "skill", pattern: "*", action: "deny" })
      }),
    { git: true },
  )
})

describe("faculty workdir resolution", () => {
  it.instance(
    "inherit resolves to the instance directory",
    () =>
      Effect.gen(function* () {
        const test = yield* TestInstance
        const cwd = yield* workdirOf(base, "ses_test")
        expect(cwd).toBe(test.directory)
        const bare = yield* workdirOf(undefined, "ses_test")
        expect(bare).toBe(test.directory)
      }),
    { git: true },
  )

  it.instance(
    "scratch resolves under .polymath/faculty-work and creates the directory",
    () =>
      Effect.gen(function* () {
        const test = yield* TestInstance
        const cwd = yield* workdirOf({ ...base, workdir: { policy: "scratch" } }, "ses_test")
        expect(cwd).toBe(path.join(test.directory, ".polymath", "faculty-work", "ses_test", "reviewer"))
        const stat = yield* Effect.promise(() => import("fs/promises").then((fs) => fs.stat(cwd)))
        expect(stat.isDirectory()).toBe(true)
      }),
    { git: true },
  )

  it.instance(
    "scratch workdir adds an external_directory allow rule",
    () =>
      Effect.gen(function* () {
        const test = yield* TestInstance
        const rules = yield* rulesOf({ ...base, workdir: { policy: "scratch" } }, "ses_test")
        const expected = path.join(test.directory, ".polymath", "faculty-work", "ses_test", "reviewer", "*")
        expect(rules).toContainEqual({ permission: "external_directory", pattern: expected, action: "allow" })
      }),
    { git: true },
  )

  it.instance(
    "path resolves absolute paths and expands ~",
    () =>
      Effect.gen(function* () {
        const absolute = yield* workdirOf({ ...base, workdir: { policy: "path", path: "/tmp/faculty-path" } }, "s")
        expect(absolute).toBe("/tmp/faculty-path")
        const home = yield* workdirOf({ ...base, workdir: { policy: "path", path: "~/work" } }, "s")
        expect(home).toBe(path.join(process.env.HOME ?? "", "work"))
      }),
    { git: true },
  )

  it.instance(
    "path resolves relative paths against the worktree",
    () =>
      Effect.gen(function* () {
        const test = yield* TestInstance
        const cwd = yield* workdirOf({ ...base, workdir: { policy: "path", path: "data/work" } }, "s")
        expect(cwd).toBe(path.join(test.directory, "data/work"))
      }),
    { git: true },
  )
})
