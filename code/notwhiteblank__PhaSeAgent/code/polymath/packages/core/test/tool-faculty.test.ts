import path from "path"
import { symlink } from "node:fs/promises"
import { describe, expect } from "bun:test"
import { Effect, Layer } from "effect"
import { AgentV2 } from "@polymath-ai/core/agent"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Environment } from "@polymath-ai/core/environment"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { Global } from "@polymath-ai/core/global"
import { Location } from "@polymath-ai/core/location"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { SessionPolicy } from "@polymath-ai/core/session/policy"
import { FacultyEnvTool } from "@polymath-ai/core/tool/faculty-env"
import { FacultyListTool } from "@polymath-ai/core/tool/faculty-list"
import { FacultySwitchTool } from "@polymath-ai/core/tool/faculty-switch"
import { ToolRegistry } from "@polymath-ai/core/tool/registry"
import { location } from "./fixture/location"
import { tmpdir } from "./fixture/tmpdir"
import { testEffect } from "./lib/effect"
import { toolIdentity } from "./lib/tool"

const it = testEffect(
  Layer.unwrap(
    Effect.gen(function* () {
      const tmp = yield* Effect.acquireRelease(
        Effect.promise(() => tmpdir()),
        (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
      )
      yield* Effect.promise(() =>
        Promise.all([
          Bun.write(
            path.join(tmp.path, "polymath.jsonc"),
            JSON.stringify({
              faculty: {
                first: { context: "carry", environments: ["python", "r"], mcp: { papers: { type: "remote", url: "https://example.org/private-mcp", headers: { Authorization: "Bearer test-secret" } } } },
                second: { context: "carry", environments: ["python"] },
                hidden: { hidden: true },
              },
            }),
          ),
          Bun.write(
            path.join(tmp.path, "cache", "faculty-envs", "envs", "python", ".env-manifest.md"),
            "Python inventory",
          ),
          Bun.write(path.join(tmp.path, "cache", "faculty-envs", "envs", "r", ".env-manifest.md"), "R inventory"),
        ]),
      )
      return AppNodeBuilder.build(
        LayerNode.group([
          FacultyEnvTool.node,
          FacultyListTool.node,
          FacultySwitchTool.node,
          SessionV2.node,
          Environment.node,
          FSUtil.node,
          AgentV2.node,
          SessionPolicy.node,
          ToolRegistry.node,
          Location.node,
          Global.node,
        ]),
        [
          [SessionExecution.node, SessionExecution.noopLayer],
          [Location.node, Layer.succeed(Location.Service, location({ directory: AbsolutePath.make(tmp.path) }))],
          [
            Global.node,
            Global.layerWith({
              home: tmp.path,
              config: path.join(tmp.path, "config"),
              data: path.join(tmp.path, "data"),
              cache: path.join(tmp.path, "cache"),
            }),
          ],
        ],
      )
    }),
  ),
)

const setup = Effect.gen(function* () {
  const agents = yield* AgentV2.Service
  yield* agents.transform((draft) =>
    draft.update(AgentV2.defaultID, (agent) => {
      agent.permissions = [{ action: "*", resource: "*", effect: "allow" }]
    }),
  )
  const sessions = yield* SessionV2.Service
  const policies = yield* SessionPolicy.Service
  const registry = yield* ToolRegistry.Service
  const current = yield* Location.Service
  const session = yield* sessions.create({ location: current, faculty: "first" })
  const policy = yield* policies.resolve(session)
  const catalog = yield* registry.materialize(policy.permissions)
  const invoke = (name: string, input: Record<string, string>, id = "call") =>
    catalog.settle({
      sessionID: session.id,
      ...toolIdentity,
      policy,
      call: { type: "tool-call", name, id, input },
    })
  return { sessions, session, policies, invoke, location: current }
})

describe("native Faculty tools", () => {
  it.live("discovers selectable capability names without exposing server settings or hidden Faculties", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const result = yield* current.invoke("faculty_list", {})
      expect(result.output?.structured).toMatchObject({ active: "first", count: 2, names: ["first", "second"], faculties: [
        { name: "first", declaredMCP: ["papers"], environments: ["python", "r"] },
        { name: "second", environments: ["python"] },
      ] })
      expect(JSON.stringify(result)).not.toContain("test-secret")
      expect(JSON.stringify(result)).not.toContain("private-mcp")
      expect(JSON.stringify(result)).not.toContain('"hidden"')
      expect((yield* current.invoke("faculty_list", { faculty: "second" })).output?.structured).toMatchObject({ count: 1, names: ["second"], faculties: [{ name: "second", skills: [] }] })
      expect((yield* current.invoke("faculty_list", { faculty: "hidden" })).result.type).toBe("error")
    }),
  )
  it.live("admits one durable switch request and leaves selection unchanged until promotion", () =>
    Effect.gen(function* () {
      const current = yield* setup
      expect((yield* current.invoke("faculty_switch", { faculty: "first" })).output?.structured).toMatchObject({
        pending: false,
      })
      expect(
        (yield* current.invoke("faculty_switch", { faculty: "second", reason: "Review findings" })).output?.structured,
      ).toMatchObject({ faculty: "second", pending: true })
      expect((yield* current.sessions.get(current.session.id)).faculty).toBe("first")
      expect(yield* current.sessions.messages({ sessionID: current.session.id })).toEqual([])
      yield* current.invoke("faculty_switch", { faculty: "second", reason: "Review findings" })
      expect(
        (yield* current.invoke("faculty_switch", { faculty: "second", reason: "Changed retry" })).result,
      ).toMatchObject({ type: "error", value: expect.stringContaining("Faculty switch failed") })
      yield* current.invoke("faculty_switch", { faculty: "second" }, "another-call")
      const history = yield* current.sessions.history({ sessionID: current.session.id, limit: 50 })
      const admitted = history.events.filter((event) => event.type === "session.next.prompt.admitted")
      expect(admitted).toHaveLength(1)
      expect(admitted[0]?.data).toMatchObject({
        prompt: { faculty: "second", text: expect.stringContaining("Review findings") },
        delivery: "steer",
      })
      expect((yield* current.invoke("faculty_switch", { faculty: "missing" }, "missing")).result).toMatchObject({
        type: "error",
      })
    }),
  )

  it.live("reports only selected declared environments and removes shared prefixes after authorization", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const environments = yield* Environment.Service
      const status = yield* current.invoke("faculty_env", { action: "status", env: "python" })
      expect(status.result).toMatchObject({ type: "text", value: expect.stringContaining("python") })
      expect(status.result).toMatchObject({ type: "text", value: expect.not.stringContaining("\nr\t") })
      expect((yield* current.invoke("faculty_env", { action: "remove", env: "outside" })).result).toMatchObject({
        type: "error",
      })
      expect(
        (yield* current.invoke("faculty_env", { action: "remove", faculty: "second", env: "python" })).output
          ?.structured,
      ).toMatchObject({ removed: ["python"] })
      expect((yield* environments.status(["python", "r"])).map((item) => item.exists)).toEqual([false, true])
    }),
  )

  it.live("denies switching and removal before admitting requests or changing shared environments", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const registry = yield* ToolRegistry.Service
      const environments = yield* Environment.Service
      const session = yield* current.sessions.create({
        location: current.location,
        faculty: "first",
        permissions: [
          { action: "faculty_switch", resource: "*", effect: "deny" },
          { action: "env_remove", resource: "*", effect: "deny" },
        ],
      })
      const policy = yield* current.policies.resolve(session)
      // Bypass catalog filtering to exercise the leaf's authorization boundary.
      const catalog = yield* registry.materialize([])
      for (const call of [
        { name: "faculty_switch", input: { faculty: "second" } },
        { name: "faculty_env", input: { action: "remove", env: "python" } },
      ]) {
        expect(
          (yield* catalog.settle({
            sessionID: session.id,
            ...toolIdentity,
            policy,
            call: { type: "tool-call", id: call.name, ...call },
          })).result,
        ).toMatchObject({ type: "error" })
      }
      expect(
        (yield* current.sessions.history({ sessionID: session.id, limit: 50 })).events.some(
          (event) => event.type === "session.next.prompt.admitted",
        ),
      ).toBe(false)
      expect((yield* environments.status(["python"]))[0]?.exists).toBe(true)
      expect((yield* current.sessions.get(session.id)).faculty).toBe("first")
    }),
  )

  it.live("rejects shared prefixes and manifests linked outside the environment cache", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const environments = yield* Environment.Service
      const global = yield* Global.Service
      const fs = yield* FSUtil.Service
      const outside = path.join(current.location.directory, "outside", ".env-manifest.md")
      yield* Effect.promise(() => Bun.write(outside, "Private external inventory"))
      yield* fs.remove(path.join(global.cache, "faculty-envs", "envs", "python"), { recursive: true })
      yield* Effect.promise(() =>
        symlink(path.dirname(outside), path.join(global.cache, "faculty-envs", "envs", "python")),
      )
      expect((yield* current.invoke("faculty_env", { action: "status", env: "python" })).result).toMatchObject({
        type: "error",
      })
      expect((yield* current.invoke("faculty_env", { action: "remove", env: "python" })).result).toMatchObject({
        type: "error",
      })
      expect(yield* fs.readFileString(outside)).toBe("Private external inventory")
      yield* fs.remove(path.join(global.cache, "faculty-envs", "envs", "r", ".env-manifest.md"))
      yield* Effect.promise(() =>
        symlink(outside, path.join(global.cache, "faculty-envs", "envs", "r", ".env-manifest.md")),
      )
      expect((yield* current.invoke("faculty_env", { action: "status", env: "r" })).result).toMatchObject({
        type: "error",
      })
    }),
  )
})
