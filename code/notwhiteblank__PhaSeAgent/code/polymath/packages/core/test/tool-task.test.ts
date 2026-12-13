import { describe, expect, test } from "bun:test"
import path from "path"
import { Context, DateTime, Deferred, Effect, Fiber, Layer, RcMap, Schema, Stream } from "effect"
import { eq } from "drizzle-orm"
import { LLMClient, LLMEvent, Model, type LLMRequest } from "@polymath-ai/llm"
import { route } from "@polymath-ai/llm/protocols/openai-chat"
import { AgentV2 } from "@polymath-ai/core/agent"
import { Config } from "@polymath-ai/core/config"
import { ConfigFaculty } from "@polymath-ai/core/config/faculty"
import { Database } from "@polymath-ai/core/database/database"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNodePlatform } from "@polymath-ai/core/effect/app-node-platform"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Global } from "@polymath-ai/core/global"
import { Location } from "@polymath-ai/core/location"
import { LocationServiceMap } from "@polymath-ai/core/location-service-map"
import { PermissionV2 } from "@polymath-ai/core/permission"
import { ModelV2 } from "@polymath-ai/core/model"
import { ProviderV2 } from "@polymath-ai/core/provider"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { SessionExecutionLocal } from "@polymath-ai/core/session/execution/local"
import { SessionMessage } from "@polymath-ai/core/session/message"
import { SessionPolicy } from "@polymath-ai/core/session/policy"
import { SessionRunnerModel } from "@polymath-ai/core/session/runner/model"
import { SessionTable } from "@polymath-ai/core/session/sql"
import { Snapshot } from "@polymath-ai/core/snapshot"
import { TaskTool } from "@polymath-ai/core/tool/task"
import { ToolRegistry } from "@polymath-ai/core/tool/registry"
import { tmpdir } from "./fixture/tmpdir"
import { testEffect } from "./lib/effect"

class Fixture extends Context.Service<
  Fixture,
  {
    location: Location.Ref
    requests: LLMRequest[]
    control: { paused: boolean; expected: number; calls: { name: string; input: Record<string, unknown> }[] }
    started: Deferred.Deferred<void>
    release: Deferred.Deferred<void>
  }
>()("test/TaskFixture") {}

const it = testEffect(
  Layer.unwrap(
    Effect.gen(function* () {
      const tmp = yield* Effect.acquireRelease(
        Effect.promise(() => tmpdir()),
        (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
      )
      const fixture = {
        location: Location.Ref.make({ directory: AbsolutePath.make(tmp.path) }),
        requests: [] as LLMRequest[],
        control: { paused: false, expected: 1, calls: [] as { name: string; input: Record<string, unknown> }[] },
        started: yield* Deferred.make<void>(),
        release: yield* Deferred.make<void>(),
      }
      const config = Layer.succeed(
        Config.Service,
        Config.Service.of({
          entries: () =>
            Effect.succeed([
              new Config.Document({
                type: "document",
                info: new Config.Info({
                  faculty: {
                    coordinator: new ConfigFaculty.Info({
                      context: "carry",
                      skills: [],
                      mcp: {},
                      permission: [
                        { action: "write", resource: "*", effect: "deny" },
                        { action: "external_directory", resource: "/restricted/*", effect: "deny" },
                      ],
                    }),
                    analysis: new ConfigFaculty.Info({
                      context: "carry",
                      skills: [],
                      mcp: {},
                      prompt: "Analyze this bounded task independently.",
                      permission: [{ action: "bash", resource: "*", effect: "deny" }],
                    }),
                    review: new ConfigFaculty.Info({ context: "carry", skills: [], mcp: {} }),
                  },
                }),
              }),
            ]),
        }),
      )
      const client = Layer.mock(LLMClient.Service, {
        stream: (request) =>
          Stream.unwrap(
            Effect.gen(function* () {
              fixture.requests.push(request)
              if (fixture.requests.length >= fixture.control.expected)
                yield* Deferred.succeed(fixture.started, undefined)
              if (fixture.control.paused) yield* Deferred.await(fixture.release)
              const call = fixture.control.calls.shift()
              if (call)
                return Stream.fromIterable<LLMEvent>([
                  LLMEvent.stepStart({ index: 0 }),
                  LLMEvent.toolCall({ id: `receipt-${fixture.requests.length}`, name: call.name, input: call.input }),
                  LLMEvent.stepFinish({ index: 0, reason: "tool-calls" }),
                  LLMEvent.finish({ reason: "tool-calls" }),
                ])
              return Stream.fromIterable<LLMEvent>([
                LLMEvent.stepStart({ index: 0 }),
                LLMEvent.textStart({ id: "answer" }),
                LLMEvent.textDelta({
                  id: "answer",
                  text: `Independent result ${fixture.requests.indexOf(request) + 1}`,
                }),
                LLMEvent.textEnd({ id: "answer" }),
                LLMEvent.stepFinish({ index: 0, reason: "stop" }),
                LLMEvent.finish({ reason: "stop" }),
              ])
            }),
          ),
      })
      // Keep the real global facade, Location map, permissions, registry, coordinator
      // and Runner. Only provider/model and isolated test configuration are supplied.
      return Layer.mergeAll(
        Layer.succeed(Fixture, fixture),
        AppNodeBuilder.build(LayerNode.group([TaskTool.node, SessionV2.node, LocationServiceMap.node, Database.node]), [
          [SessionExecution.node, SessionExecutionLocal.node],
          [Config.node, config],
          [
            Global.node,
            Global.layerWith(
              Object.fromEntries(
                ["home", "config", "data", "cache", "state", "tmp", "bin", "log", "repos"].map((key) => [
                  key,
                  path.join(tmp.path, key),
                ]),
              ),
            ),
          ],
          [Snapshot.node, Snapshot.noopLayer],
          [LayerNodePlatform.llmClient, client],
          [
            SessionRunnerModel.node,
            SessionRunnerModel.layerWith(() =>
              Effect.succeed(Model.make({ id: "task-test", provider: "test", route })),
            ),
          ],
        ]),
      )
    }),
  ),
)

const work = { description: "Independent analysis", prompt: "Analyze the supplied evidence", faculty: "analysis" }
const result = (settlement: ToolRegistry.Settlement) =>
  Schema.decodeUnknownSync(TaskTool.Output)(settlement.output?.structured)

const setup = (permissions: PermissionV2.Ruleset = []) =>
  Effect.gen(function* () {
    const fixture = yield* Fixture
    const sessions = yield* SessionV2.Service
    const locations = yield* LocationServiceMap.Service
    const location = locations.get(fixture.location)
    const registry = yield* Effect.gen(function* () {
      const agents = yield* AgentV2.Service
      yield* agents.transform((draft) =>
        draft.update(AgentV2.defaultID, (agent) => {
          agent.permissions = [{ action: "*", resource: "*", effect: "allow" }]
        }),
      )
      return yield* ToolRegistry.Service
    }).pipe(Effect.provide(location))
    const parent = yield* sessions.create({
      location: fixture.location,
      agent: AgentV2.defaultID,
      faculty: "coordinator",
      permissions,
    })
    const policy = yield* SessionPolicy.Service.use((policies) => policies.resolve(parent)).pipe(
      Effect.provide(location),
    )
    const catalog = yield* registry.materialize()
    const invoke = (input: typeof TaskTool.Input.Type = work, callID = "task-call") =>
      catalog.settle({
        sessionID: parent.id,
        agent: AgentV2.defaultID,
        assistantMessageID: SessionMessage.ID.make("msg_task_parent"),
        policy,
        call: { type: "tool-call", id: callID, name: "task", input },
      })
    return { fixture, sessions, parent, invoke, catalog, locations }
  })

describe("native task tool", () => {
  it.live("boots the actual global/Location graph and returns an independent child result", () =>
    Effect.gen(function* () {
      const current = yield* setup([
        { action: "read", resource: "private/*", effect: "deny" },
        { action: "external_directory", resource: "/allowed/*", effect: "allow" },
        { action: "bash", resource: "*", effect: "ask" },
        { action: "bash", resource: "*", effect: "allow" },
      ])
      expect(current.catalog.definitions.some((tool) => tool.name === "task")).toBe(true)
      const returned = result(yield* current.invoke())
      expect(returned).toMatchObject({
        parentID: current.parent.id,
        faculty: "analysis",
        status: "returned",
        output: "Independent result 1",
        execution: {
          source: "session_tool_states",
          total: 0,
          completed: 0,
          failed: 0,
          unfinished: 0,
          omitted: 0,
          receipts: [],
        },
      })
      const child = yield* current.sessions.get(returned.task_id)
      expect(child).toMatchObject({
        parentID: current.parent.id,
        faculty: "analysis",
        title: work.description,
        location: current.parent.location,
      })
      expect(child.permissions).toContainEqual({ action: "read", resource: "private/*", effect: "deny" })
      expect(child.permissions).toContainEqual({
        action: "external_directory",
        resource: "/allowed/*",
        effect: "allow",
      })
      expect(child.permissions).not.toContainEqual({ action: "bash", resource: "*", effect: "allow" })
      expect(child.permissions).toContainEqual({ action: "bash", resource: "*", effect: "ask" })
      const policy = yield* SessionPolicy.Service.use((policies) => policies.resolve(child)).pipe(
        Effect.provide(current.locations.get(child.location)),
      )
      expect(PermissionV2.evaluate("write", "result.txt", policy.permissions).effect).toBe("allow")
      expect(PermissionV2.evaluate("bash", "anything", policy.permissions).effect).toBe("deny")
      expect(PermissionV2.evaluate("task", "review", policy.permissions).effect).toBe("deny")
      expect(PermissionV2.evaluate("faculty_switch", "review", policy.permissions).effect).toBe("deny")
      expect(PermissionV2.evaluate("external_directory", "/restricted/file", policy.permissions).effect).toBe("deny")
      expect(yield* current.sessions.get(current.parent.id)).toEqual(current.parent)
      expect(yield* current.sessions.messages({ sessionID: current.parent.id })).toEqual([])
      expect(yield* current.sessions.messages({ sessionID: child.id, order: "asc" })).toMatchObject([
        { type: "user", text: work.prompt },
        { type: "assistant", finish: "stop" },
      ])
      expect(current.fixture.requests).toHaveLength(1)
      expect(JSON.stringify(current.fixture.requests[0]?.system)).toContain("Analyze this bounded task independently.")
      expect(current.fixture.requests[0]?.tools.some((tool) => tool.name === "task")).toBe(false)
    }),
  )

  it.live("denies delegation before creating or admitting child work", () =>
    Effect.gen(function* () {
      const current = yield* setup([{ action: "task", resource: "analysis", effect: "deny" }])
      expect((yield* current.invoke()).result).toMatchObject({ type: "error" })
      expect(yield* current.sessions.list()).toEqual([current.parent])
      expect(current.fixture.requests).toEqual([])
    }),
  )

  it.live("admits a follow-up only to its own direct child without changing the parent", () =>
    Effect.gen(function* () {
      const current = yield* setup()
      const initial = result(yield* current.invoke())
      const followup = { ...work, task_id: initial.task_id, prompt: "Resolve the remaining uncertainty" }
      expect(result(yield* current.invoke(followup, "follow-up"))).toMatchObject({
        task_id: initial.task_id,
        status: "returned",
        output: "Independent result 2",
      })
      const messages = yield* current.sessions.messages({ sessionID: initial.task_id, order: "asc" })
      expect(messages.filter((message) => message.type === "user").map((message) => message.text)).toEqual([
        work.prompt,
        followup.prompt,
      ])
      expect(yield* current.sessions.get(current.parent.id)).toEqual(current.parent)
      expect(yield* current.sessions.list()).toHaveLength(2)
      // A delayed retry of the original call must not pick up the follow-up answer.
      expect(result(yield* current.invoke())).toEqual(initial)
      expect(current.fixture.requests).toHaveLength(2)
    }),
  )

  it.live("returns host Bash exits, timeouts and tool failures for the admitted prompt only", () =>
    Effect.gen(function* () {
      const current = yield* setup()
      current.fixture.control.calls = [{ name: "bash", input: { command: "printf receipt-test" } }]
      const first = result(yield* current.invoke({ ...work, faculty: "review" }))
      expect(first.execution).toMatchObject({
        total: 1,
        completed: 1,
        failed: 0,
        unfinished: 0,
        receipts: [{ tool: "bash", state: "completed", executor: "host", exit: 0 }],
      })
      expect(JSON.stringify(first.execution)).not.toContain("receipt-test")
      current.fixture.control.calls = [{ name: "bash", input: { command: "exit 7" } }]
      const second = result(yield* current.invoke({ ...work, faculty: "review", task_id: first.task_id }, "nonzero"))
      expect(second.execution).toMatchObject({
        total: 1,
        completed: 1,
        failed: 0,
        receipts: [{ tool: "bash", state: "completed", exit: 7 }],
      })
      current.fixture.control.calls = [{ name: "bash", input: { command: "sleep 2", timeout: 1 } }]
      const timeout = result(yield* current.invoke({ ...work, faculty: "review", task_id: first.task_id }, "timeout"))
      expect(timeout.execution).toMatchObject({
        total: 1,
        receipts: [{ tool: "bash", state: "completed", timeout: true }],
      })
      expect(timeout.execution.receipts[0]?.exit).toBeUndefined()
      current.fixture.control.calls = [{ name: "missing_tool", input: { private: "do-not-project" } }]
      const failed = result(yield* current.invoke({ ...work, faculty: "review", task_id: first.task_id }, "tool-error"))
      expect(failed.execution).toMatchObject({ total: 1, failed: 1, receipts: [{ state: "error" }] })
      expect(JSON.stringify(failed.execution)).not.toContain("do-not-project")
      expect(result(yield* current.invoke({ ...work, faculty: "review" }))).toEqual(first)
    }),
  )

  it.live(
    "feeds an actual permission rejection back to the child and executes its allowed alternative",
    () =>
      Effect.gen(function* () {
        const current = yield* setup([{ action: "bash", resource: "touch rejected.txt", effect: "ask" }])
        current.fixture.control.calls = [
          { name: "bash", input: { command: "touch rejected.txt" } },
          { name: "bash", input: { command: "touch alternative.txt" } },
        ]
        const pendingTask = yield* current.invoke({ ...work, faculty: "review" }).pipe(Effect.forkChild)
        const { permissions, pending } = yield* Effect.gen(function* () {
          while (true) {
            // Use the executor's actual Location key to reach its live request.
            for (const ref of yield* RcMap.keys(current.locations.rcMap)) {
              const found = yield* PermissionV2.Service.use((permissions) =>
                permissions.list().pipe(Effect.map((pending) => ({ permissions, pending }))),
              ).pipe(Effect.provide(current.locations.get(ref)))
              if (found.pending.length > 0) return found
            }
            yield* Effect.sleep("10 millis")
          }
        }).pipe(Effect.timeout("8 seconds"))
        const reason =
          "Review rejected the original action. Leave rejected.txt untouched and use the allowed alternative."
        expect(pending).toHaveLength(1)
        yield* permissions.reply({ requestID: pending[0]!.id, reply: "reject", message: reason })
        const returned = result(yield* Fiber.join(pendingTask))
        expect(returned.status).toBe("returned")
        expect(returned.execution).toMatchObject({ total: 2, failed: 1, completed: 1 })
        expect(current.fixture.requests).toHaveLength(3)
        expect(JSON.stringify(current.fixture.requests[1])).toContain(reason)
        expect(
          yield* Effect.promise(() => Bun.file(path.join(current.fixture.location.directory, "rejected.txt")).exists()),
        ).toBe(false)
        expect(
          yield* Effect.promise(() =>
            Bun.file(path.join(current.fixture.location.directory, "alternative.txt")).exists(),
          ),
        ).toBe(true)
        expect(yield* permissions.list()).toEqual([])
      }),
    15000,
  )

  test("bounds receipt detail, keeps totals, and does not call provider execution a host Bash run", () => {
    const summary = TaskTool.executionSummary(
      [
        SessionMessage.Assistant.make({
          id: SessionMessage.ID.make("msg_receipt_projection"),
          type: "assistant",
          agent: "build",
        model: { id: ModelV2.ID.make("test"), providerID: ProviderV2.ID.make("test") },
          time: { created: DateTime.makeUnsafe(0) },
          content: Array.from({ length: 15 }, (_, i) =>
            SessionMessage.AssistantTool.make({
              type: "tool",
              id: `call-${i}`,
              name: "bash",
              provider: { executed: true },
              state: {
                status: "completed",
                input: { command: "SECRET" },
                content: [{ type: "text", text: "SECRET" }],
                structured: { exit: 0, timeout: false },
              },
              time: { created: DateTime.makeUnsafe(0) },
            }),
          ),
        }),
      ],
      SessionMessage.ID.make("msg_admitted"),
    )
    expect(summary).toMatchObject({ total: 15, completed: 15, omitted: 3 })
    expect(summary.receipts).toHaveLength(12)
    expect(
      summary.receipts.every(
        (receipt) => receipt.executor === "provider" && receipt.exit === undefined && receipt.timeout === undefined,
      ),
    ).toBe(true)
    expect(JSON.stringify(summary)).not.toContain("SECRET")
  })

  it.live("rejects self, unrelated, grandchild, Faculty and Location mismatches", () =>
    Effect.gen(function* () {
      const current = yield* setup()
      const direct = yield* current.sessions.create({
        parentID: current.parent.id,
        faculty: "analysis",
        location: current.parent.location,
      })
      const unrelated = yield* current.sessions.create({ faculty: "analysis", location: current.parent.location })
      const grandchild = yield* current.sessions.create({
        parentID: direct.id,
        faculty: "analysis",
        location: current.parent.location,
      })
      for (const task_id of [current.parent.id, unrelated.id, grandchild.id]) {
        expect((yield* current.invoke({ ...work, task_id }, `reject-${task_id}`)).result).toMatchObject({
          type: "error",
        })
      }
      expect(
        (yield* current.invoke({ ...work, task_id: direct.id, faculty: "review" }, "wrong-faculty")).result,
      ).toMatchObject({ type: "error" })
      // Historical or relocated rows must not bypass the runtime ownership check.
      const db = (yield* Database.Service).db
      yield* db
        .update(SessionTable)
        .set({ directory: path.join(current.parent.location.directory, "other") })
        .where(eq(SessionTable.id, direct.id))
        .run()
      expect((yield* current.invoke({ ...work, task_id: direct.id }, "wrong-location")).result).toMatchObject({
        type: "error",
      })
      expect(current.fixture.requests).toEqual([])
      expect(yield* current.sessions.messages({ sessionID: direct.id })).toEqual([])
    }),
  )

  it.live("reconciles a settled exact retry without another prompt or forced provider turn", () =>
    Effect.gen(function* () {
      const current = yield* setup()
      const first = result(yield* current.invoke())
      expect(result(yield* current.invoke())).toEqual(first)
      expect(current.fixture.requests).toHaveLength(1)
      expect(yield* current.sessions.list()).toHaveLength(2)
      expect(yield* current.sessions.messages({ sessionID: first.task_id })).toHaveLength(2)
      expect((yield* current.invoke({ ...work, prompt: "Conflicting retry" })).result).toMatchObject({ type: "error" })
      expect(current.fixture.requests).toHaveLength(1)
    }),
  )

  it.live("interrupts its child execution when the waiting tool is cancelled", () =>
    Effect.gen(function* () {
      const current = yield* setup()
      current.fixture.control.paused = true
      const task = yield* current.invoke().pipe(Effect.forkChild)
      yield* Deferred.await(current.fixture.started)
      const child = (yield* current.sessions.list()).find((session) => session.parentID === current.parent.id)
      expect(child).toBeDefined()
      expect((yield* current.sessions.active).has(child!.id)).toBe(true)
      yield* Fiber.interrupt(task)
      expect((yield* current.sessions.active).has(child!.id)).toBe(false)
      expect(current.fixture.requests).toHaveLength(1)
      expect(yield* current.sessions.get(current.parent.id)).toEqual(current.parent)
    }),
  )

  it.live("runs separate child Sessions concurrently through the shared native coordinator", () =>
    Effect.gen(function* () {
      const current = yield* setup()
      current.fixture.control.paused = true
      current.fixture.control.expected = 2
      const first = yield* current.invoke(work, "parallel-first").pipe(Effect.forkChild)
      const second = yield* current.invoke(work, "parallel-second").pipe(Effect.forkChild)
      yield* Deferred.await(current.fixture.started)
      const children = (yield* current.sessions.list()).filter((session) => session.parentID === current.parent.id)
      const active = yield* current.sessions.active
      expect(children).toHaveLength(2)
      expect(children.every((child) => active.has(child.id))).toBe(true)
      yield* Deferred.succeed(current.fixture.release, undefined)
      const outputs = [result(yield* Fiber.join(first)), result(yield* Fiber.join(second))]
      expect(outputs.every((output) => output.status === "returned")).toBe(true)
      expect(new Set(outputs.map((output) => output.task_id)).size).toBe(2)
    }),
  )
})
