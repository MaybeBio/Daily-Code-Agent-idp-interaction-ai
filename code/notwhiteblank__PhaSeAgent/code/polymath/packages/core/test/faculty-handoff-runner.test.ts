import path from "path"
import { describe, expect } from "bun:test"
import { Cause, Context, Effect, Exit, Fiber, Layer, Schema } from "effect"
import { OpenAIChat } from "@polymath-ai/llm/protocols/openai-chat"
import { AgentV2 } from "@polymath-ai/core/agent"
import { Database } from "@polymath-ai/core/database/database"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { EventV2 } from "@polymath-ai/core/event"
import { Global } from "@polymath-ai/core/global"
import { Location } from "@polymath-ai/core/location"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionEvent } from "@polymath-ai/core/session/event"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { SessionHandoff } from "@polymath-ai/core/session/handoff"
import { SessionInput } from "@polymath-ai/core/session/input"
import { SessionRunner } from "@polymath-ai/core/session/runner"
import { SessionRunnerLLM } from "@polymath-ai/core/session/runner/llm"
import { SessionRunnerModel } from "@polymath-ai/core/session/runner/model"
import { Snapshot } from "@polymath-ai/core/snapshot"
import { FacultySwitchTool } from "@polymath-ai/core/tool/faculty-switch"
import { location } from "./fixture/location"
import { tmpdir } from "./fixture/tmpdir"
import { testEffect } from "./lib/effect"

class Fixture extends Context.Service<
  Fixture,
  {
    readonly directory: string
    readonly requests: Array<{ summary: boolean; body: OpenAIChat.OpenAIChatBody }>
    readonly state: { failure: boolean; empty: boolean; unavailable: boolean; pause: boolean }
    readonly entered: PromiseWithResolvers<void>
    readonly release: PromiseWithResolvers<void>
  }
>()("test/FacultyHandoffRunner") {}

const it = testEffect(
  Layer.unwrap(
    Effect.gen(function* () {
      const tmp = yield* Effect.acquireRelease(
        Effect.promise(() => tmpdir()),
        (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
      )
      const requests: Array<{ summary: boolean; body: OpenAIChat.OpenAIChatBody }> = []
      const state = { failure: false, empty: false, unavailable: false, pause: false }
      const entered = Promise.withResolvers<void>()
      const release = Promise.withResolvers<void>()
      const server = yield* Effect.acquireRelease(
        Effect.sync(() =>
          Bun.serve({
            hostname: "127.0.0.1",
            port: 0,
            async fetch(request) {
              if (new URL(request.url).pathname === "/rules")
                return new Response("Target instructions", { status: state.unavailable ? 503 : 200 })
              const body = Schema.decodeUnknownSync(Schema.Struct(OpenAIChat.bodyFields))(await request.json())
              const summary = request.headers.get("x-session-purpose") === "faculty-handoff"
              requests.push({ summary, body })
              if (summary && state.pause) {
                entered.resolve()
                await release.promise
              }
              if (summary && state.failure) return new Response("Summary unavailable", { status: 400 })
              const tool =
                !summary &&
                body.messages.findLast((message) => message.role === "user")?.content === "switch by tool" &&
                !body.messages.some((message) => message.role === "tool")
              const delta = tool
                ? {
                    tool_calls: [
                      {
                        index: 0,
                        id: "switch",
                        type: "function",
                        function: {
                          name: "faculty_switch",
                          arguments: JSON.stringify({ faculty: "summarize", reason: "Analyze results" }),
                        },
                      },
                    ],
                  }
                : {
                    content: summary
                      ? state.empty
                        ? ""
                        : "Handoff briefing with evidence and artifacts"
                      : "Old evidence and result",
                  }
              return new Response(
                [
                  `data: ${JSON.stringify({ choices: [{ delta, finish_reason: null }] })}\n\n`,
                  `data: ${JSON.stringify({ choices: [{ delta: {}, finish_reason: tool ? "tool_calls" : "stop" }] })}\n\n`,
                  "data: [DONE]\n\n",
                ].join(""),
                { headers: { "content-type": "text/event-stream" } },
              )
            },
          }),
        ),
        (server) => Effect.sync(() => server.stop(true)),
      )
      yield* Effect.promise(() =>
        Bun.write(
          path.join(tmp.path, "polymath.jsonc"),
          JSON.stringify({
            faculty: {
              review: {
                context: "carry",
                model: "fixture/review",
                prompt: "Old Faculty instructions",
                skills: [],
                mcp: {},
              },
              summarize: {
                context: "summarize",
                model: "fixture/analysis",
                prompt: "Analysis Faculty",
                context_needs: "artifact paths",
                environments: ["analysis"],
                skills: [],
                mcp: {},
              },
              isolate: {
                context: "isolate",
                model: "fixture/isolate",
                prompt: "Isolated Faculty",
                skills: [],
                mcp: {},
              },
              remote: {
                context: "carry",
                model: "fixture/remote",
                instructions: [new URL("rules", server.url).href],
                skills: [],
                mcp: {},
              },
            },
          }),
        ),
      )
      return Layer.merge(
        Layer.succeed(Fixture, { directory: tmp.path, requests, state, entered, release }),
        AppNodeBuilder.build(
          LayerNode.group([
            AgentV2.node,
            Location.node,
            SessionV2.node,
            SessionRunnerLLM.node,
            FacultySwitchTool.node,
            Database.node,
            EventV2.node,
          ]),
          [
            [SessionExecution.node, SessionExecution.noopLayer],
            [Snapshot.node, Snapshot.noopLayer],
            [Location.node, Layer.succeed(Location.Service, location({ directory: AbsolutePath.make(tmp.path) }))],
            [
              Global.node,
              Global.layerWith({
                home: path.join(tmp.path, "home"),
                config: path.join(tmp.path, "global"),
                cache: path.join(tmp.path, "cache"),
                data: path.join(tmp.path, "data"),
              }),
            ],
            [
              SessionRunnerModel.node,
              SessionRunnerModel.layerWith((session) =>
                Effect.succeed(
                  OpenAIChat.route
                    .with({
                      endpoint: { baseURL: new URL("v1", server.url).href },
                    })
                    .model({ id: session.model?.id ?? "fixture" }),
                ),
              ),
            ],
          ],
        ),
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
  const current = yield* Location.Service
  const sessions = yield* SessionV2.Service
  const runner = yield* SessionRunner.Service
  const db = (yield* Database.Service).db
  const fixture = yield* Fixture
  const events = yield* EventV2.Service
  const session = yield* sessions.create({ location: current, faculty: "review" })
  yield* sessions.prompt({ sessionID: session.id, prompt: { text: "Original task" }, resume: false })
  yield* runner.run({ sessionID: session.id, force: true })
  return { session, sessions, runner, db, fixture, events }
})

describe("native Faculty handoff through HTTP", () => {
  for (const policy of ["summarize", "isolate"] as const) {
    it.live(`summarizes on the old model, writes one note and continues with ${policy}`, () =>
      Effect.gen(function* () {
        const current = yield* setup
        const input = yield* current.sessions.prompt({
          sessionID: current.session.id,
          prompt: { text: "New analysis", faculty: policy },
          resume: false,
        })
        yield* current.runner.run({ sessionID: current.session.id, force: true })
        expect(current.fixture.requests.map((request) => [request.summary, request.body.model])).toEqual([
          [false, "review"],
          [true, "review"],
          [false, policy === "isolate" ? "isolate" : "analysis"],
        ])
        expect(JSON.stringify(current.fixture.requests[1]?.body.messages)).toContain("Old evidence and result")
        expect(JSON.stringify(current.fixture.requests[1]?.body.messages)).toContain("Original task")
        const history = yield* current.sessions.context(current.session.id)
        const compaction = history.find((message) => message.type === "compaction")
        expect(compaction?.type === "compaction" ? compaction.recent : undefined).toEqual(
          policy === "isolate" ? "" : expect.stringContaining("Old evidence and result"),
        )
        expect(history.some((message) => message.id === input.id)).toBe(true)
        expect(JSON.stringify(current.fixture.requests[2]?.body.messages)).toContain("New analysis")
        expect(
          JSON.stringify(current.fixture.requests[2]?.body.messages.filter((message) => message.role === "system")),
        ).not.toContain("Old Faculty instructions")
        const notes = yield* Effect.promise(async () =>
          Array.fromAsync(new Bun.Glob("**/*.md").scan(path.join(current.fixture.directory, "data", "handoffs"))),
        )
        expect(notes).toHaveLength(1)
        const note = yield* Effect.promise(() =>
          Bun.file(path.join(current.fixture.directory, "data", "handoffs", notes[0]!)).text(),
        )
        expect(note).toContain("Handoff briefing with evidence and artifacts")
        expect(note).toContain(`policy: "${policy}"`)
        if (policy === "summarize") {
          expect(compaction?.type === "compaction" ? compaction.summary : "").toContain("analysis (missing;")
          expect(note).toContain("目标 faculty 环境：analysis (missing;")
        }
        expect((yield* SessionHandoff.read(current.db, current.session.id)).pending).toBeUndefined()
        expect((yield* SessionHandoff.read(current.db, current.session.id)).applied).toBe(policy)
      }),
    )
  }

  it.live("performs a tool-requested summary and automatically continues without another prompt", () =>
    Effect.gen(function* () {
      const current = yield* setup
      yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "switch by tool" },
        resume: false,
      })
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      expect(current.fixture.requests.map((request) => request.summary)).toEqual([false, false, true, false])
      expect((yield* current.sessions.get(current.session.id)).faculty).toBe("summarize")
      expect(JSON.stringify(current.fixture.requests.at(-1)?.body.messages)).toContain("Analyze results")
    }),
  )

  for (const empty of [false, true]) {
    it.live(`preserves ${empty ? "empty" : "failed"} summary state until explicit resume`, () =>
      Effect.gen(function* () {
        const current = yield* setup
        current.fixture.state.failure = !empty
        current.fixture.state.empty = empty
        yield* current.sessions.prompt({
          sessionID: current.session.id,
          prompt: { text: "New task", faculty: "isolate" },
          resume: false,
        })
        expect(
          yield* current.runner.run({ sessionID: current.session.id, force: true }).pipe(Effect.flip),
        ).toMatchObject({ _tag: "Session.Handoff.FailedError", phase: "summary" })
        const pending = (yield* SessionHandoff.read(current.db, current.session.id)).pending
        expect(pending?.prepared).toBeUndefined()
        expect(pending?.error).toBeDefined()
        const count = current.fixture.requests.length
        yield* current.runner.run({ sessionID: current.session.id, force: false })
        expect(current.fixture.requests).toHaveLength(count)
        current.fixture.state.failure = false
        current.fixture.state.empty = false
        yield* current.runner.run({ sessionID: current.session.id, force: true })
        expect(current.fixture.requests.filter((request) => request.summary)).toHaveLength(2)
        expect((yield* SessionHandoff.read(current.db, current.session.id)).pending).toBeUndefined()
      }),
    )
  }

  it.live("reuses durable prepared text after a real note write failure", () =>
    Effect.gen(function* () {
      const current = yield* setup
      let notePath = ""
      const observed: string[] = []
      const unsubscribe = yield* current.events.listen((event) => {
        observed.push(event.type)
        if (event.type !== SessionEvent.Handoff.Prepared.type) return Effect.void
        const data = Schema.decodeUnknownSync(Schema.toType(SessionEvent.Handoff.Prepared.data))(event.data)
        notePath = data.prepared.notePath
        return Effect.promise(() => Bun.$`mkdir -p ${notePath}`.quiet())
      })
      yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "New task", faculty: "summarize" },
        resume: false,
      })
      const result = yield* current.runner.run({ sessionID: current.session.id, force: true }).pipe(Effect.exit)
      expect(observed).toContain(SessionEvent.Handoff.Prepared.type)
      expect(notePath).not.toBe("")
      expect(Exit.isFailure(result)).toBe(true)
      if (Exit.isFailure(result)) expect(Cause.squash(result.cause)).toMatchObject({ phase: "note" })
      yield* unsubscribe
      expect((yield* SessionHandoff.read(current.db, current.session.id)).pending?.prepared?.notePath).toBe(notePath)
      yield* Effect.promise(() => Bun.$`rmdir ${notePath}`.quiet())
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      expect(current.fixture.requests.filter((request) => request.summary)).toHaveLength(1)
      expect(yield* Effect.promise(() => Bun.file(notePath).text())).toContain("Handoff briefing")
    }),
  )

  it.live("interrupts before summary completion and preserves steers and queues received during handoff", () =>
    Effect.gen(function* () {
      const current = yield* setup
      current.fixture.state.pause = true
      yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "New task", faculty: "isolate" },
        resume: false,
      })
      const fiber = yield* current.runner.run({ sessionID: current.session.id, force: true }).pipe(Effect.forkChild)
      yield* Effect.promise(() => current.fixture.entered.promise)
      const steer = yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "Arrived during summary" },
        resume: false,
      })
      const queued = yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "Queued during summary", faculty: "review" },
        delivery: "queue",
        resume: false,
      })
      yield* Fiber.interrupt(fiber)
      expect((yield* SessionHandoff.read(current.db, current.session.id)).pending?.prepared).toBeUndefined()
      expect((yield* current.sessions.get(current.session.id)).faculty).toBe("isolate")
      expect((yield* SessionInput.find(current.db, steer.id))?.promotedSeq).toBeUndefined()
      expect((yield* SessionInput.find(current.db, queued.id))?.promotedSeq).toBeUndefined()
      current.fixture.state.pause = false
      current.fixture.release.resolve()
      yield* current.runner.run({ sessionID: current.session.id, force: false })
      expect(current.fixture.requests.filter((request) => request.summary)).toHaveLength(1)
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      expect(current.fixture.requests.filter((request) => request.summary)).toHaveLength(2)
      const mains = current.fixture.requests.filter((request) => !request.summary)
      expect(mains.map((request) => request.body.model)).toEqual(["review", "isolate", "review"])
      expect(JSON.stringify(mains[1]?.body.messages)).toContain("Arrived during summary")
      expect(JSON.stringify(mains[1]?.body.messages)).not.toContain("Queued during summary")
      expect(JSON.stringify(mains[2]?.body.messages)).toContain("Queued during summary")
    }),
  )

  it.live("validates a new Faculty's instructions before leaving the previous epoch", () =>
    Effect.gen(function* () {
      const current = yield* setup
      current.fixture.state.unavailable = true
      const input = yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "Remote task", faculty: "remote" },
        resume: false,
      })
      expect(yield* current.runner.run({ sessionID: current.session.id, force: true }).pipe(Effect.flip)).toMatchObject(
        { _tag: "SystemContext.InitializationBlocked" },
      )
      expect(current.fixture.requests).toHaveLength(1)
      expect((yield* current.sessions.get(current.session.id)).faculty).toBe("review")
      expect((yield* SessionHandoff.read(current.db, current.session.id)).pending).toBeUndefined()
      expect((yield* SessionInput.find(current.db, input.id))?.promotedSeq).toBeUndefined()
      current.fixture.state.unavailable = false
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      expect(JSON.stringify(current.fixture.requests.at(-1)?.body.messages)).toContain("Target instructions")
      expect(
        JSON.stringify(current.fixture.requests.at(-1)?.body.messages.filter((message) => message.role === "system")),
      ).not.toContain("Old Faculty instructions")
    }),
  )

  it.live("recovers interruption after Prepared without repeating the provider summary", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const entered = Promise.withResolvers<void>()
      const release = Promise.withResolvers<void>()
      const unsubscribe = yield* current.events.listen((event) => {
        if (event.type !== SessionEvent.Handoff.Prepared.type) return Effect.void
        entered.resolve()
        return Effect.promise(() => release.promise)
      })
      yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "New task", faculty: "isolate" },
        resume: false,
      })
      const fiber = yield* current.runner.run({ sessionID: current.session.id, force: true }).pipe(Effect.forkChild)
      yield* Effect.promise(() => entered.promise)
      yield* Fiber.interrupt(fiber)
      yield* unsubscribe
      release.resolve()
      const pending = (yield* SessionHandoff.read(current.db, current.session.id)).pending
      expect(pending?.prepared?.summary).toContain("Handoff briefing")
      expect(yield* Effect.promise(() => Bun.file(pending!.prepared!.notePath).exists())).toBe(false)
      yield* current.runner.run({ sessionID: current.session.id, force: false })
      expect(current.fixture.requests).toHaveLength(2)
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      expect(current.fixture.requests.filter((request) => request.summary)).toHaveLength(1)
      expect(yield* Effect.promise(() => Bun.file(pending!.prepared!.notePath).text())).toContain("Handoff briefing")
      expect((yield* SessionHandoff.read(current.db, current.session.id)).pending).toBeUndefined()
    }),
  )

  it.live("resumes after completed projection without writing another note or summarizing again", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const unsubscribe = yield* current.events.listen((event) =>
        event.type === SessionEvent.Handoff.Completed.type ? Effect.interrupt : Effect.void,
      )
      yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "New task", faculty: "isolate" },
        resume: false,
      })
      const result = yield* current.runner.run({ sessionID: current.session.id, force: true }).pipe(Effect.exit)
      expect(Exit.isFailure(result)).toBe(true)
      yield* unsubscribe
      expect((yield* SessionHandoff.read(current.db, current.session.id)).pending).toBeUndefined()
      const files = yield* Effect.promise(async () =>
        Array.fromAsync(new Bun.Glob("**/*.md").scan(path.join(current.fixture.directory, "data", "handoffs"))),
      )
      expect(files).toHaveLength(1)
      const file = Bun.file(path.join(current.fixture.directory, "data", "handoffs", files[0]!))
      const modified = file.lastModified
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      expect(current.fixture.requests.filter((request) => request.summary)).toHaveLength(1)
      expect(Bun.file(file.name!).lastModified).toBe(modified)
      expect(current.fixture.requests.at(-1)?.body.model).toBe("isolate")
    }),
  )

  it.live("cancels a failed handoff when committing a history revert", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const boundary = (yield* current.sessions.context(current.session.id)).find((message) => message.type === "user")!
      current.fixture.state.failure = true
      yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "Discarded task", faculty: "isolate" },
        resume: false,
      })
      yield* current.runner.run({ sessionID: current.session.id, force: true }).pipe(Effect.flip)
      yield* current.events.publish(SessionEvent.RevertEvent.Committed, {
        sessionID: current.session.id,
        messageID: boundary.id,
        timestamp: current.session.time.updated,
      })
      expect((yield* SessionHandoff.read(current.db, current.session.id)).pending).toBeUndefined()
      expect((yield* current.sessions.get(current.session.id)).faculty).toBe("review")
      current.fixture.state.failure = false
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      expect(current.fixture.requests.filter((request) => request.summary)).toHaveLength(1)
      expect(current.fixture.requests.at(-1)?.body.model).toBe("review")
      expect(JSON.stringify(current.fixture.requests.at(-1)?.body.messages)).not.toContain("Discarded task")
    }),
  )

  it.live("rewinds a completed handoff and honors an earlier committed revert", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const original = (yield* current.sessions.context(current.session.id)).find((message) => message.type === "user")!
      yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "Discarded analysis", faculty: "isolate" },
        resume: false,
      })
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      yield* current.events.publish(SessionEvent.RevertEvent.Committed, {
        sessionID: current.session.id,
        messageID: original.id,
        timestamp: current.session.time.updated,
      })
      expect((yield* current.sessions.get(current.session.id)).faculty).toBe("review")
      expect((yield* SessionHandoff.read(current.db, current.session.id)).applied).toBe("review")
      yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "Replacement review" },
        resume: false,
      })
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      const boundary = (yield* current.sessions.context(current.session.id)).findLast(
        (message) => message.type === "user",
      )!
      yield* current.sessions.prompt({
        sessionID: current.session.id,
        prompt: { text: "Bare task", faculty: null },
        resume: false,
      })
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      yield* current.events.publish(SessionEvent.RevertEvent.Committed, {
        sessionID: current.session.id,
        messageID: boundary.id,
        timestamp: current.session.time.updated,
      })
      expect((yield* current.sessions.get(current.session.id)).faculty).toBe("review")
      expect((yield* SessionHandoff.read(current.db, current.session.id)).applied).toBe("review")
      yield* current.runner.run({ sessionID: current.session.id, force: true })
      expect(current.fixture.requests.at(-1)?.body.model).toBe("review")
      expect(JSON.stringify(current.fixture.requests.at(-1)?.body.messages)).not.toContain("Discarded analysis")
      expect(current.fixture.requests.filter((request) => request.summary)).toHaveLength(1)
    }),
  )
})
