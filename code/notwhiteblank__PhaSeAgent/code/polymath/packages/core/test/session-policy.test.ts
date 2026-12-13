import path from "path"
import { describe, expect } from "bun:test"
import { Effect, Layer } from "effect"
import { AgentV2 } from "@polymath-ai/core/agent"
import { Config } from "@polymath-ai/core/config"
import { ConfigFaculty } from "@polymath-ai/core/config/faculty"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Environment } from "@polymath-ai/core/environment"
import { FacultyContext } from "@polymath-ai/core/faculty/context"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { Global } from "@polymath-ai/core/global"
import { Location } from "@polymath-ai/core/location"
import { ModelV2 } from "@polymath-ai/core/model"
import { PermissionV2 } from "@polymath-ai/core/permission"
import { PermissionSaved } from "@polymath-ai/core/permission/saved"
import { ProviderV2 } from "@polymath-ai/core/provider"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { SessionPolicy } from "@polymath-ai/core/session/policy"
import { SkillV2 } from "@polymath-ai/core/skill"
import { SkillGuidance } from "@polymath-ai/core/skill/guidance"
import { SystemContext } from "@polymath-ai/core/system-context"
import { BashTool } from "@polymath-ai/core/tool/bash"
import { SkillTool } from "@polymath-ai/core/tool/skill"
import { ToolRegistry } from "@polymath-ai/core/tool/registry"
import { location } from "./fixture/location"
import { tmpdir } from "./fixture/tmpdir"
import { testEffect } from "./lib/effect"
import { executeTool, toolIdentity } from "./lib/tool"

const nodes = LayerNode.group([
  AgentV2.node,
  Location.node,
  Global.node,
  ToolRegistry.node,
  SessionV2.node,
  SessionPolicy.node,
  PermissionV2.node,
  PermissionSaved.node,
  FSUtil.node,
  SkillV2.node,
  SkillGuidance.node,
  SkillTool.node,
  BashTool.node,
  FacultyContext.node,
  Environment.node,
])
const it = testEffect(
  Layer.unwrap(
    Effect.acquireRelease(
      Effect.promise(() => tmpdir()),
      (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
    ).pipe(
      Effect.map((tmp) =>
        AppNodeBuilder.build(nodes, [
          [SessionExecution.node, SessionExecution.noopLayer],
          [Location.node, Layer.succeed(Location.Service, location({ directory: AbsolutePath.make(tmp.path) }))],
          [Global.node, Global.layerWith({ home: path.join(tmp.path, "home"), cache: path.join(tmp.path, "cache") })],
          [
            Config.node,
            Layer.succeed(
              Config.Service,
              Config.Service.of({
                entries: () =>
                  Effect.succeed([
                    new Config.Document({
                      type: "document",
                      info: new Config.Info({
                        default_faculty: "review",
                        miniforge: { path: "~/miniforge3" },
                        faculty: {
                          review: new ConfigFaculty.Info({
                            prompt: "Review carefully",
                            model: "fake/faculty",
                            skills: ["audit"],
                            mcp: { papers: true },
                            permission: { edit: "deny" },
                            workdir: { policy: "scratch" },
                            instructions: ["rules/*.md"],
                            source_base: tmp.path,
                            environments: ["analysis"],
                            exports: ["report.md"],
                          }),
                          research: new ConfigFaculty.Info({
                            skills: [],
                            mcp: {},
                            permission: "allow",
                            workdir: { policy: "path", path: "~/research" },
                          }),
                        },
                      }),
                    }),
                  ]),
              }),
            ),
          ],
        ]),
      ),
    ),
  ),
)

const ref = (id: string) => ({ id: ModelV2.ID.make(id), providerID: ProviderV2.ID.make("fake") })

const setup = Effect.gen(function* () {
  const agents = yield* AgentV2.Service
  yield* agents.transform((draft) =>
    draft.update(AgentV2.defaultID, (agent) => {
      agent.permissions = [{ action: "*", resource: "*", effect: "allow" }]
    }),
  )
  const sessions = yield* SessionV2.Service
  const current = yield* Location.Service
  const session = yield* sessions.create({
    location: current,
    model: ref("saved"),
    permissions: [{ action: "*", resource: "*", effect: "allow" }],
  })
  return session
})

describe("SessionPolicy", () => {
  it.effect("resolves default, explicit and bare selections with model and ordinary permission precedence", () =>
    Effect.gen(function* () {
      const session = yield* setup
      const policies = yield* SessionPolicy.Service
      const agents = yield* AgentV2.Service
      const selected = yield* policies.resolve(session)
      expect(selected.faculty?.name).toBe("review")
      expect(SessionPolicy.model(selected, session.model)).toEqual(ref("faculty"))
      expect(SessionPolicy.model(selected, session.model, ref("explicit"))).toEqual(ref("explicit"))
      expect(PermissionV2.evaluate("edit", "file", selected.permissions).effect).toBe("allow")
      yield* agents.transform((draft) =>
        draft.update(AgentV2.defaultID, (agent) => {
          agent.model = ref("agent")
        }),
      )
      const withAgent = yield* policies.resolve(session)
      expect(SessionPolicy.model(withAgent, session.model)).toEqual(ref("agent"))
      expect(SessionPolicy.model(withAgent, session.model, ref("explicit"))).toEqual(ref("explicit"))
      const bare = yield* policies.resolve({ ...session, faculty: null })
      expect(bare.faculty).toBeUndefined()
      expect(bare.workdir).toBe(session.location.directory)
      expect((yield* policies.resolve({ ...session, faculty: "research" })).workdir).toBe(
        path.join(session.location.directory, "home", "research"),
      )
      expect(selected.workdir).toBe(
        path.join(session.location.directory, ".polymath", "faculty-work", session.id, "review"),
      )
      expect(SessionPolicy.permits(selected, { type: "mcp", name: "papers" })).toBe(true)
      expect(SessionPolicy.permits(selected, { type: "mcp", name: "other" })).toBe(false)
      expect(
        SessionPolicy.permits(yield* policies.resolve({ ...session, faculty: "research" }), {
          type: "mcp",
          name: "papers",
        }),
      ).toBe(false)
    }),
  )

  it.effect(
    "enforces literal Skill allowlists before remembered and Session-wide grants, including unadvertised calls",
    () =>
      Effect.gen(function* () {
        const session = yield* setup
        const saved = yield* PermissionSaved.Service
        const permission = yield* PermissionV2.Service
        const skills = yield* SkillV2.Service
        const policies = yield* SessionPolicy.Service
        const guidance = yield* SkillGuidance.Service
        const registry = yield* ToolRegistry.Service
        const policy = yield* policies.resolve(session)
        yield* saved.add({ projectID: session.projectID, action: "skill", resources: ["*"] })
        yield* skills.transform((draft) =>
          ["audit", "secret"].forEach((name) =>
            draft.source({
              type: "embedded",
              skill: SkillV2.Info.make({
                name,
                description: `${name} workflow`,
                content: `${name} body`,
                location: AbsolutePath.make(path.join(session.location.directory, `${name}.md`)),
              }),
            }),
          ),
        )
        const source = yield* SystemContext.initialize(yield* guidance.load(policy.agent, policy))
        expect(source.baseline).toContain("audit workflow")
        expect(source.baseline).not.toContain("secret workflow")
        expect(yield* permission.ask({ sessionID: session.id, action: "skill", resources: ["secret"] })).toMatchObject({
          effect: "deny",
        })
        expect(
          yield* executeTool(registry, {
            sessionID: session.id,
            ...toolIdentity,
            policy,
            call: { type: "tool-call", name: "skill", id: "forbidden", input: { name: "secret" } },
          }),
        ).toEqual({ type: "error", value: "Unable to load skill secret" })
        expect(
          yield* executeTool(registry, {
            sessionID: session.id,
            ...toolIdentity,
            policy,
            call: { type: "tool-call", name: "skill", id: "allowed", input: { name: "audit" } },
          }),
        ).toMatchObject({ type: "text", value: expect.stringContaining("audit body") })
        const empty = yield* policies.resolve({ ...session, faculty: "research" })
        expect(
          yield* permission.ask({ sessionID: session.id, policy: empty, action: "skill", resources: ["audit"] }),
        ).toMatchObject({ effect: "deny" })
        expect(yield* SystemContext.initialize(yield* guidance.load(empty.agent, empty))).toMatchObject({
          baseline: "",
        })
        expect(yield* permission.list()).toEqual([])
        expect(
          yield* permission.ask({
            sessionID: session.id,
            policy,
            action: "untrusted_query",
            resources: ["*"],
            capability: { type: "mcp", name: "outside" },
          }),
        ).toMatchObject({ effect: "deny" })
        expect(
          yield* permission.ask({
            sessionID: session.id,
            policy,
            action: "papers_query",
            resources: ["*"],
            capability: { type: "mcp", name: "papers" },
          }),
        ).toMatchObject({ effect: "allow" })
      }),
  )

  it.live(
    "renders file instructions and shared environment inventory, and executes Bash in the Faculty scratch directory",
    () =>
      Effect.gen(function* () {
        const session = yield* setup
        const policies = yield* SessionPolicy.Service
        const context = yield* FacultyContext.Service
        const fs = yield* FSUtil.Service
        const global = yield* Global.Service
        const registry = yield* ToolRegistry.Service
        yield* fs.writeWithDirs(path.join(session.location.directory, "rules", "review.md"), "Verify every claim")
        yield* fs.writeWithDirs(
          path.join(global.cache, "faculty-envs", "envs", "analysis", ".env-manifest.md"),
          "# Inventory\npython=3.12\nscipy",
        )
        const policy = yield* policies.resolve(session)
        const generation = yield* SystemContext.initialize(yield* context.load(policy))
        expect(generation.baseline).toContain("Verify every claim")
        expect(generation.baseline).toContain("python=3.12; scipy")
        expect(generation.baseline).toContain("report.md")
        expect(generation.baseline).toContain(path.join(global.home, "miniforge3"))
        const output = yield* executeTool(registry, {
          sessionID: session.id,
          ...toolIdentity,
          policy,
          call: { type: "tool-call", name: "bash", id: "pwd", input: { command: "pwd" } },
        })
        expect(output).toMatchObject({
          type: "content",
          value: [
            { type: "text", text: `${policy.workdir}\n` },
            { type: "text", text: "Command exited with code 0." },
          ],
        })
        const sessions = yield* SessionV2.Service
        expect((yield* sessions.get(session.id)).location).toEqual(session.location)
        const environment = yield* Environment.Service
        expect(yield* environment.remove("../../escape").pipe(Effect.flip)).toMatchObject({
          _tag: "Environment.InvalidNameError",
        })
        yield* environment.remove("analysis")
        expect(yield* environment.status(["analysis"])).toMatchObject([{ exists: false }])
      }),
  )
})
