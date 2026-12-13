import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { describe, expect } from "bun:test"
import { Deferred, Effect, Fiber, Layer } from "effect"
import path from "path"
import { Agent } from "../../src/agent/agent"
import { BackgroundJob } from "@/background/job"
import { Command } from "../../src/command"
import { Config } from "@/config/config"
import { LSP } from "@/lsp/lsp"
import { MCP } from "../../src/mcp"
import { Permission } from "../../src/permission"
import { Plugin } from "../../src/plugin"
import { Provider } from "@/provider/provider"
import { Env } from "../../src/env"
import { Git } from "../../src/git"
import { Image } from "../../src/image/image"
import { Question } from "../../src/question"
import { Todo } from "../../src/session/todo"
import { Session } from "@/session/session"
import { LLM } from "../../src/session/llm"
import { MessageV2 } from "../../src/session/message-v2"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { SessionCompaction } from "../../src/session/compaction"
import { SessionSummary } from "../../src/session/summary"
import { Instruction } from "../../src/session/instruction"
import { SessionProcessor } from "../../src/session/processor"
import { SessionPrompt } from "../../src/session/prompt"
import { SessionRevert } from "../../src/session/revert"
import { SessionRunState } from "../../src/session/run-state"
import { MessageID } from "../../src/session/schema"
import { SessionStatus } from "../../src/session/status"
import { Skill } from "../../src/skill"
import { SystemPrompt } from "../../src/session/system"
import { Snapshot } from "../../src/snapshot"
import { ToolRegistry } from "@/tool/registry"
import { Truncate } from "@/tool/truncate"
import { CrossSpawnSpawner } from "@polymath-ai/core/cross-spawn-spawner"
import { Ripgrep } from "@polymath-ai/core/ripgrep"
import { Format } from "../../src/format"
import { Faculty } from "../../src/faculty"
import { FacultySwitchTool } from "../../src/tool/faculty-switch"
import { Database } from "@polymath-ai/core/database/database"
import { EventV2Bridge } from "@/event-v2-bridge"
import { SessionProjector } from "@polymath-ai/core/session/projector"
import { TestInstance } from "../fixture/fixture"
import { testEffect } from "../lib/effect"
import { TestLLMServer } from "../lib/llm-server"
import { RuntimeFlags } from "@/effect/runtime-flags"
import { ProviderV2 } from "@polymath-ai/core/provider"
import { ModelV2 } from "@polymath-ai/core/model"
import { SessionV1 } from "@polymath-ai/core/v1/session"

const summary = Layer.succeed(
  SessionSummary.Service,
  SessionSummary.Service.of({
    summarize: () => Effect.void,
    diff: () => Effect.succeed([]),
    computeDiff: () => Effect.succeed([]),
  }),
)

const ref = {
  providerID: ProviderV2.ID.make("test"),
  modelID: ModelV2.ID.make("test-model"),
}

function makeMcp() {
  return Layer.succeed(
    MCP.Service,
    MCP.Service.of({
      status: () => Effect.succeed({}),
      clients: () => Effect.succeed({}),
      instructions: () => Effect.succeed([]),
      tools: () => Effect.succeed({}),
      prompts: () => Effect.succeed({}),
      resources: () => Effect.succeed({}),
      resourceTemplates: () => Effect.succeed({}),
      add: () => Effect.succeed({ status: { status: "disabled" as const } }),
      connect: () => Effect.void,
      disconnect: () => Effect.void,
      getPrompt: () => Effect.succeed(undefined),
      readResource: () => Effect.succeed(undefined),
      startAuth: () => Effect.die("unexpected MCP auth in faculty tests"),
      authenticate: () => Effect.die("unexpected MCP auth in faculty tests"),
      finishAuth: () => Effect.succeed({ status: "disabled" as const }),
      removeAuth: () => Effect.void,
      supportsOAuth: () => Effect.succeed(false),
      hasStoredTokens: () => Effect.succeed(false),
      getAuthStatus: () => Effect.succeed("not_authenticated" as const),
    }),
  )
}

const lsp = Layer.succeed(
  LSP.Service,
  LSP.Service.of({
    init: () => Effect.void,
    status: () => Effect.succeed([]),
    hasClients: () => Effect.succeed(false),
    touchFile: () => Effect.void,
    diagnostics: () => Effect.succeed({}),
    hover: () => Effect.succeed(undefined),
    definition: () => Effect.succeed([]),
    references: () => Effect.succeed([]),
    implementation: () => Effect.succeed([]),
    documentSymbol: () => Effect.succeed([]),
    workspaceSymbol: () => Effect.succeed([]),
    prepareCallHierarchy: () => Effect.succeed([]),
    incomingCalls: () => Effect.succeed([]),
    outgoingCalls: () => Effect.succeed([]),
  }),
)

const runtimeFlags = RuntimeFlags.layer({ experimentalEventSystem: true })

const promptRoot = LayerNode.group([
  SessionPrompt.node,
  Session.node,
  SessionProjector.node,
  MessageV2.node,
  Snapshot.node,
  LLM.node,
  Env.node,
  Agent.node,
  Faculty.node,
  Command.node,
  Permission.node,
  Plugin.node,
  Config.node,
  Provider.node,
  LSP.node,
  MCP.node,
  FSUtil.node,
  BackgroundJob.node,
  SessionStatus.node,
  SessionRunState.node,
  Database.node,
  EventV2Bridge.node,
  Question.node,
  Todo.node,
  ToolRegistry.node,
  Skill.node,
  Git.node,
  Ripgrep.node,
  Format.node,
  Truncate.node,
  SessionProcessor.node,
  Image.node,
  SessionCompaction.node,
  SessionRevert.node,
  Instruction.node,
  SystemPrompt.node,
  CrossSpawnSpawner.node,
  RuntimeFlags.node,
])

const testLLMServerNode = LayerNode.make({ service: TestLLMServer, layer: TestLLMServer.layer, deps: [] })

function makeHttp() {
  const root = LayerNode.group([promptRoot, testLLMServerNode])
  return LayerNode.compile(root, [
    [SessionSummary.node, summary],
    [LSP.node, lsp],
    [MCP.node, makeMcp()],
    [RuntimeFlags.node, runtimeFlags],
  ] as const)
}

const it = testEffect(makeHttp())

type FacultySwitchedData = {
  readonly sessionID: string
  readonly from?: string
  readonly to: string
  readonly policy: "carry" | "summarize" | "isolate"
  readonly artifact?: string
  readonly reason?: string
  readonly trigger: "message" | "tool"
}

const cfg = {
  provider: {
    test: {
      name: "Test",
      id: "test",
      env: [],
      npm: "@ai-sdk/openai-compatible",
      models: {
        "test-model": {
          id: "test-model",
          name: "Test Model",
          attachment: false,
          reasoning: false,
          temperature: false,
          tool_call: true,
          release_date: "2025-01-01",
          limit: { context: 100000, output: 10000 },
          cost: { input: 0, output: 0 },
          options: {},
        },
      },
      options: {
        apiKey: "test-key",
        baseURL: "http://localhost:1/v1",
      },
    },
  },
}

function providerCfg(url: string) {
  return {
    ...cfg,
    provider: {
      ...cfg.provider,
      test: {
        ...cfg.provider.test,
        options: {
          ...cfg.provider.test.options,
          baseURL: url,
        },
      },
    },
  }
}

const useServerConfig = Effect.fn("test.useServerConfig")(function* (config: (url: string) => Record<string, unknown>) {
  const { directory: dir } = yield* TestInstance
  const llm = yield* TestLLMServer
  yield* Effect.promise(() =>
    Bun.write(
      path.join(dir, "polymath.json"),
      JSON.stringify({ $schema: "https://opencode.ai/config.json", ...config(llm.url) }),
    ),
  )
  return { dir, llm }
})

describe("faculty handoff integration", () => {
  it.instance(
    "initial selection, identical retries, missing targets, and permission rejection",
    () =>
      Effect.gen(function* () {
        yield* useServerConfig((url) => ({ ...providerCfg(url), faculty: { researcher: {}, reviewer: {} } }))
        const sessions = yield* Session.Service
        const permissions = yield* Permission.Service
        const events = yield* EventV2Bridge.Service
        const definition = yield* FacultySwitchTool
        const tool = yield* definition.init()
        const chat = yield* sessions.create({ title: "initial selection" })
        const switched: FacultySwitchedData[] = []
        const unsubscribe = yield* events.listen((event) =>
          Effect.sync(() => {
            if (
              event.type === SessionV1.Event.FacultySwitched.type &&
              (event.data as FacultySwitchedData).sessionID === chat.id
            )
              switched.push(event.data as FacultySwitchedData)
          }),
        )
        yield* Effect.addFinalizer(() => unsubscribe)
        const context = {
          sessionID: chat.id,
          messageID: MessageID.ascending(),
          agent: "build",
          abort: new AbortController().signal,
          messages: [],
          metadata: () => Effect.void,
          ask: (request: Omit<Parameters<Permission.Interface["ask"]>[0], "sessionID" | "ruleset">) =>
            permissions
              .ask({
                ...request,
                sessionID: chat.id,
                ruleset: [
                  { permission: "faculty_switch", pattern: "researcher", action: "allow" },
                  { permission: "faculty_switch", pattern: "reviewer", action: "deny" },
                ],
              })
              .pipe(Effect.orDie),
        }
        const first = yield* tool.execute({ faculty: "researcher" }, context)
        expect(first.output).toContain('Switched to faculty "researcher"')
        expect((yield* sessions.get(chat.id)).faculty).toBe("researcher")
        const count = (yield* sessions.messages({ sessionID: chat.id })).length
        expect((yield* tool.execute({ faculty: "researcher" }, context)).title).toBe("Already active")
        expect((yield* tool.execute({ faculty: "missing" }, context)).title).toBe("Faculty not found")
        const rejected = yield* tool.execute({ faculty: "reviewer" }, context).pipe(Effect.exit)
        expect(rejected._tag).toBe("Failure")
        expect((yield* sessions.get(chat.id)).faculty).toBe("researcher")
        expect((yield* sessions.messages({ sessionID: chat.id })).length).toBe(count)
        expect(switched.map((event) => event.to)).toEqual(["researcher"])
        expect(
          (yield* sessions.messages({ sessionID: chat.id }))
            .flatMap((message) => message.parts)
            .some((part) => part.type === "compaction"),
        ).toBe(false)
      }),
    { git: true },
  )

  for (const outcome of ["failure", "interruption"] as const) {
    it.instance(
      `summary ${outcome}: preserves selection and retries once on explicit continuation`,
      () =>
        Effect.gen(function* () {
          const fixture = yield* useServerConfig((url) => ({
            ...providerCfg(url),
            permission: { faculty_switch: "allow" },
            faculty: {
              researcher: { prompt: "RESEARCHER_CONFIG_7F29" },
              reviewer: { prompt: "REVIEWER_CONFIG_7F29", context: "summarize" },
            },
          }))
          const prompt = yield* SessionPrompt.Service
          const sessions = yield* Session.Service
          const events = yield* EventV2Bridge.Service
          const chat = yield* sessions.create({ title: "failed summary" })
          const switched: FacultySwitchedData[] = []
          const unsubscribe = yield* events.listen((event) =>
            Effect.sync(() => {
              if (
                event.type === SessionV1.Event.FacultySwitched.type &&
                (event.data as FacultySwitchedData).sessionID === chat.id
              )
                switched.push(event.data as FacultySwitchedData)
            }),
          )
          yield* Effect.addFinalizer(() => unsubscribe)
          yield* fixture.llm.tool("faculty_switch", { faculty: "reviewer" })
          if (outcome === "failure") yield* fixture.llm.error(401, { error: { message: "summary unavailable" } })
          if (outcome === "interruption") yield* fixture.llm.hang
          const run = yield* prompt
            .prompt({
              sessionID: chat.id,
              faculty: "researcher",
              model: ref,
              parts: [{ type: "text", text: "Switch to reviewer." }],
            })
            .pipe(Effect.forkChild)
          yield* fixture.llm.wait(2).pipe(Effect.timeout("10 seconds"))
          if (outcome === "interruption") yield* prompt.cancel(chat.id)
          yield* Fiber.await(run)
          expect((yield* sessions.get(chat.id)).faculty).toBe("reviewer")
          expect(switched).toHaveLength(0)
          const failed = yield* sessions.messages({ sessionID: chat.id })
          expect(
            failed.some((message) => message.info.role === "assistant" && message.info.summary && message.info.error),
          ).toBe(true)
          expect(
            failed
              .flatMap((message) => message.parts)
              .some(
                (part) =>
                  part.type === "tool" &&
                  part.state.status === "completed" &&
                  part.state.output.includes("summary pending"),
              ),
          ).toBe(true)
          yield* fixture.llm.text("recovered handoff summary")
          yield* fixture.llm.text("reviewer resumed")
          yield* prompt.prompt({ sessionID: chat.id, parts: [{ type: "text", text: "Continue." }] })
          expect(yield* fixture.llm.pending).toBe(0)
          expect(JSON.stringify((yield* fixture.llm.inputs).at(-1)!.messages)).toContain("REVIEWER_CONFIG_7F29")
          expect(switched.map((event) => event.to)).toEqual(["reviewer"])
          yield* prompt.loop({ sessionID: chat.id })
          expect(switched).toHaveLength(1)
          expect(yield* fixture.llm.calls).toBe(4)
        }),
      { git: true },
    )
  }

  it.instance(
    "input admitted during a handoff remains the continuation boundary",
    () =>
      Effect.gen(function* () {
        const fixture = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          permission: { faculty_switch: "allow" },
          faculty: { researcher: {}, reviewer: { context: "summarize" } },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "input during handoff" })
        const summary = Promise.withResolvers<void>()
        yield* Effect.addFinalizer(() => Effect.sync(() => summary.resolve()))
        yield* fixture.llm.tool("faculty_switch", { faculty: "reviewer" })
        yield* fixture.llm.hold("handoff summary", summary.promise)
        yield* fixture.llm.text("review response")
        const run = yield* prompt
          .prompt({ sessionID: chat.id, faculty: "researcher", model: ref, parts: [{ type: "text", text: "Switch." }] })
          .pipe(Effect.forkChild)
        yield* fixture.llm.wait(2).pipe(Effect.timeout("10 seconds"))
        const followup = yield* prompt.prompt({
          sessionID: chat.id,
          noReply: true,
          parts: [{ type: "text", text: "FOLLOWUP_DURING_HANDOFF" }],
        })
        summary.resolve()
        yield* Fiber.join(run)
        expect(yield* fixture.llm.pending).toBe(0)
        expect(JSON.stringify((yield* fixture.llm.inputs).at(-1)!.messages)).toContain("FOLLOWUP_DURING_HANDOFF")
        expect(MessageV2.latest(yield* sessions.messages({ sessionID: chat.id })).user?.id).toBe(followup.info.id)
      }),
    { git: true },
  )

  it.instance(
    "interruption after handoff completion does not repeat the summary or completion event",
    () =>
      Effect.gen(function* () {
        const fixture = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          permission: { faculty_switch: "allow" },
          faculty: { researcher: {}, reviewer: { prompt: "REVIEWER_CONFIG_7F29", context: "summarize" } },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const events = yield* EventV2Bridge.Service
        const chat = yield* sessions.create({ title: "completed handoff interruption" })
        const switched: FacultySwitchedData[] = []
        const unsubscribe = yield* events.listen((event) =>
          Effect.sync(() => {
            if (
              event.type === SessionV1.Event.FacultySwitched.type &&
              (event.data as FacultySwitchedData).sessionID === chat.id
            )
              switched.push(event.data as FacultySwitchedData)
          }),
        )
        yield* Effect.addFinalizer(() => unsubscribe)
        yield* fixture.llm.tool("faculty_switch", { faculty: "reviewer" })
        yield* fixture.llm.text("completed handoff summary")
        yield* fixture.llm.hang
        const run = yield* prompt
          .prompt({ sessionID: chat.id, faculty: "researcher", model: ref, parts: [{ type: "text", text: "Switch." }] })
          .pipe(Effect.forkChild)
        yield* fixture.llm.wait(3).pipe(Effect.timeout("10 seconds"))
        yield* prompt.cancel(chat.id)
        yield* Fiber.await(run)
        expect((yield* sessions.get(chat.id)).faculty).toBe("reviewer")
        expect(switched).toHaveLength(1)
        yield* fixture.llm.text("reviewer recovered")
        yield* prompt.prompt({ sessionID: chat.id, parts: [{ type: "text", text: "Continue." }] })
        expect(JSON.stringify((yield* fixture.llm.inputs).at(-1)!.messages)).toContain("REVIEWER_CONFIG_7F29")
        expect(switched).toHaveLength(1)
        expect(yield* fixture.llm.calls).toBe(4)
        expect(
          (yield* sessions.messages({ sessionID: chat.id })).filter(
            (message) => message.info.role === "assistant" && message.info.summary,
          ),
        ).toHaveLength(1)
      }),
    { git: true },
  )

  it.instance(
    "summarize: resumes the checkpoint after an automatic tool round trip",
    () =>
      Effect.gen(function* () {
        const fixture = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          permission: { faculty_switch: "allow", read: "allow", edit: "allow" },
          faculty: {
            researcher: { prompt: "RESEARCHER_CONFIG_7F29", context: "summarize" },
            reviewer: { prompt: "REVIEWER_CONFIG_7F29", context: "summarize" },
          },
        }))
        const directory = path.join(fixture.dir, "research", "handoff-fixture")
        yield* Effect.promise(() =>
          Bun.write(
            path.join(directory, "research.md"),
            "Checkpoint: DR-HANDOFF-7F29. Initialization complete; do not recreate.",
          ),
        )
        yield* Effect.promise(() => Bun.write(path.join(directory, "sources.jsonl"), ""))
        yield* Effect.promise(() => Bun.write(path.join(directory, "report.md"), "Synthetic fixture."))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "checkpoint recovery" })
        yield* fixture.llm.tool("read", { filePath: path.join(directory, "research.md") })
        yield* fixture.llm.tool("faculty_switch", { faculty: "reviewer" })
        yield* fixture.llm.text("Handoff: read the existing checkpoint and review it.")
        yield* fixture.llm.tool("read", { filePath: path.join(directory, "research.md") })
        yield* fixture.llm.tool("write", {
          filePath: path.join(directory, "reviewed.txt"),
          content: "DR-HANDOFF-7F29 reviewed",
        })
        yield* fixture.llm.tool("faculty_switch", { faculty: "researcher" })
        yield* fixture.llm.text("Return: review complete; re-read the checkpoint and sources before recovering.")
        yield* fixture.llm.tool("read", { filePath: path.join(directory, "research.md") })
        yield* fixture.llm.tool("read", { filePath: path.join(directory, "sources.jsonl") })
        yield* fixture.llm.tool("write", {
          filePath: path.join(directory, "recovered.txt"),
          content: "DR-HANDOFF-7F29 recovered",
        })
        yield* fixture.llm.text("Recovered.")
        yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "researcher",
          model: ref,
          parts: [{ type: "text", text: "Read the checkpoint, visit reviewer, return and recover." }],
        })
        expect(yield* fixture.llm.pending).toBe(0)
        expect((yield* sessions.get(chat.id)).faculty).toBe("researcher")
        expect(yield* Effect.promise(() => Bun.file(path.join(directory, "reviewed.txt")).text())).toBe(
          "DR-HANDOFF-7F29 reviewed",
        )
        expect(yield* Effect.promise(() => Bun.file(path.join(directory, "recovered.txt")).text())).toBe(
          "DR-HANDOFF-7F29 recovered",
        )
        expect(yield* Effect.promise(() => Bun.file(path.join(directory, "research.md")).text())).toContain(
          "Initialization complete; do not recreate.",
        )
        const history = yield* sessions.messages({ sessionID: chat.id })
        const reads = history.flatMap((message) =>
          message.parts
            .filter((part) => part.type === "tool" && part.tool === "read" && part.state.status === "completed")
            .map(() => message.info.faculty),
        )
        expect(reads).toEqual(["researcher", "reviewer", "researcher", "researcher"])
        expect(
          history
            .flatMap((message) => message.parts)
            .some((part) => part.type === "tool" && part.state.status === "error"),
        ).toBe(false)
      }),
    { git: true },
  )

  for (const policy of ["carry", "summarize", "isolate"] as const) {
    it.instance(
      `tool ${policy}: persists the target, resumes without faculty, and switches back`,
      () =>
        Effect.gen(function* () {
          const fixture = yield* useServerConfig((url) => ({
            ...providerCfg(url),
            permission: { faculty_switch: "allow" },
            faculty: {
              researcher: {
                prompt: "RESEARCHER_CONFIG_7F29",
                context: policy,
                skills: ["research-only"],
                permission: { bash: "deny" },
              },
              reviewer: {
                prompt: "REVIEWER_CONFIG_7F29",
                context: policy,
                skills: ["review-only"],
                permission: { edit: "deny" },
              },
            },
          }))
          yield* Effect.forEach(["research-only", "review-only"], (name) =>
            Effect.promise(() =>
              Bun.write(
                path.join(fixture.dir, ".polymath", "skill", name, "SKILL.md"),
                `---\nname: ${name}\ndescription: ${name} fixture\n---\nSynthetic skill.`,
              ),
            ),
          )
          const prompt = yield* SessionPrompt.Service
          const sessions = yield* Session.Service
          const events = yield* EventV2Bridge.Service
          const chat = yield* sessions.create({ title: "tool round trip" })
          const switched: FacultySwitchedData[] = []
          const unsubscribe = yield* events.listen((event) =>
            Effect.sync(() => {
              if (
                event.type === SessionV1.Event.FacultySwitched.type &&
                (event.data as FacultySwitchedData).sessionID === chat.id
              )
                switched.push(event.data as FacultySwitchedData)
            }),
          )
          yield* Effect.addFinalizer(() => unsubscribe)

          yield* fixture.llm.tool("faculty_switch", { faculty: "reviewer" })
          if (policy !== "carry") yield* fixture.llm.text("handoff briefing")
          yield* fixture.llm.text("reviewer response")
          yield* prompt.prompt({
            sessionID: chat.id,
            faculty: "researcher",
            model: ref,
            parts: [{ type: "text", text: "ORIGINAL_CONTEXT_7F29. Switch to reviewer." }],
          })
          expect((yield* sessions.get(chat.id)).faculty).toBe("reviewer")
          expect(yield* fixture.llm.pending).toBe(0)
          const reviewRequest = (yield* fixture.llm.inputs).at(-1)!
          expect(JSON.stringify(reviewRequest.messages)).toContain("REVIEWER_CONFIG_7F29")
          expect(JSON.stringify(reviewRequest.messages)).toContain("<name>review-only</name>")
          expect(JSON.stringify(reviewRequest.messages)).not.toContain("<name>research-only</name>")
          if (policy === "isolate")
            expect(JSON.stringify(reviewRequest.messages)).not.toContain("ORIGINAL_CONTEXT_7F29")
          if (policy === "carry") expect(JSON.stringify(reviewRequest.messages)).toContain("ORIGINAL_CONTEXT_7F29")
          expect(
            (reviewRequest.tools as { function: { name: string } }[]).map((tool) => tool.function.name),
          ).not.toContain("write")
          expect(switched.map((event) => event.to)).toEqual(["reviewer"])
          expect(switched[0].policy).toBe(policy)

          yield* fixture.llm.tool("faculty_switch", { faculty: "reviewer" })
          yield* fixture.llm.text("resumed review")
          yield* prompt.prompt({ sessionID: chat.id, parts: [{ type: "text", text: "Continue." }] })
          expect((yield* sessions.get(chat.id)).faculty).toBe("reviewer")
          expect(JSON.stringify((yield* fixture.llm.inputs).at(-1)!.messages)).toContain("REVIEWER_CONFIG_7F29")

          yield* fixture.llm.tool("faculty_switch", { faculty: "researcher" })
          if (policy !== "carry") yield* fixture.llm.text("return briefing")
          yield* fixture.llm.text("researcher recovered")
          yield* prompt.prompt({ sessionID: chat.id, parts: [{ type: "text", text: "Return to researcher." }] })
          expect((yield* sessions.get(chat.id)).faculty).toBe("researcher")
          expect(yield* fixture.llm.pending).toBe(0)
          const researchRequest = (yield* fixture.llm.inputs).at(-1)!
          expect(JSON.stringify(researchRequest.messages)).toContain("RESEARCHER_CONFIG_7F29")
          expect(JSON.stringify(researchRequest.messages)).toContain("<name>research-only</name>")
          expect(JSON.stringify(researchRequest.messages)).not.toContain("<name>review-only</name>")
          expect(
            (researchRequest.tools as { function: { name: string } }[]).map((tool) => tool.function.name),
          ).not.toContain("bash")
          expect(switched.map((event) => event.to)).toEqual(["reviewer", "researcher"])
          expect(switched.every((event) => event.trigger === "tool")).toBe(true)
          const history = yield* sessions.messages({ sessionID: chat.id })
          expect(history.flatMap((message) => message.parts).filter((part) => part.type === "compaction")).toHaveLength(
            policy === "carry" ? 0 : 2,
          )
          expect(
            history
              .flatMap((message) => message.parts)
              .some(
                (part) =>
                  part.type === "tool" &&
                  part.state.status === "completed" &&
                  part.state.output.includes('Already using faculty "researcher"'),
              ),
          ).toBe(false)
        }),
      { git: true },
    )
  }

  it.instance(
    "summarize: writes handoff note with frontmatter and publishes faculty.switched event",
    () =>
      Effect.gen(function* () {
        const { dir, llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: {
            reviewer: { description: "Review specialist" },
            architect: { description: "Architecture specialist", context: "summarize" },
          },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const events = yield* EventV2Bridge.Service

        const chat = yield* sessions.create({ title: "handoff summarize" })

        const switched = yield* Deferred.make<FacultySwitchedData>()
        const unsub = yield* events.listen((evt) => {
          if (evt.type !== SessionV1.Event.FacultySwitched.type) return Effect.void
          if ((evt.data as FacultySwitchedData).sessionID !== chat.id) return Effect.void
          Deferred.doneUnsafe(switched, Effect.succeed(evt.data as FacultySwitchedData))
          return Effect.void
        })
        yield* Effect.addFinalizer(() => unsub)

        yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "reviewer",
          noReply: true,
          parts: [{ type: "text", text: "hello" }],
        })

        yield* llm.text("review response")
        yield* prompt.loop({ sessionID: chat.id })

        yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "architect",
          noReply: true,
          parts: [{ type: "text", text: "switch to architect" }],
        })

        // Compaction process calls LLM for summary, then loop needs another response
        yield* llm.text("summary: reviewed the work and provided analysis")
        yield* llm.text("architect response")
        yield* prompt.loop({ sessionID: chat.id })

        expect(yield* llm.pending).toBe(0)
        const reply = (yield* sessions.messages({ sessionID: chat.id })).at(-1)!
        expect(reply.info.faculty).toBe("architect")
        expect(reply.parts.some((part) => part.type === "text" && part.text === "architect response")).toBe(true)
        const data = yield* Deferred.await(switched).pipe(Effect.timeout("5 seconds"))

        expect(data).toBeDefined()
        expect(data.sessionID).toBe(chat.id)
        expect(data.from).toBe("reviewer")
        expect(data.to).toBe("architect")
        expect(data.policy).toBe("summarize")
        expect(data.artifact).toBeString()
        expect(data.trigger).toBe("message")

        const notePath = data.artifact!
        expect(notePath).toContain("handoffs")
        expect(notePath).toContain(chat.id)
        expect(notePath).toContain("reviewer-to-architect")
        expect(notePath).toEndWith(".md")

        const content = yield* Effect.promise(() => Bun.file(notePath).text())

        expect(content).toContain("---")
        expect(content).toContain(`session: "${chat.id}"`)
        expect(content).toContain('from: "reviewer"')
        expect(content).toContain('to: "architect"')
        expect(content).toContain('policy: "summarize"')
        expect(content).toContain("date: ")
        expect(content).toContain("summary: reviewed the work and provided analysis")
      }),
    { git: true },
  )

  it.instance(
    "isolate: zerotail view after compaction hides old faculty messages",
    () =>
      Effect.gen(function* () {
        const { llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: {
            reviewer: { description: "Review specialist" },
            architect: { description: "Architecture specialist", context: "isolate" },
          },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const events = yield* EventV2Bridge.Service

        const chat = yield* sessions.create({ title: "handoff isolate" })

        const switched = yield* Deferred.make<FacultySwitchedData>()
        const unsub = yield* events.listen((evt) => {
          if (evt.type !== SessionV1.Event.FacultySwitched.type) return Effect.void
          if ((evt.data as FacultySwitchedData).sessionID !== chat.id) return Effect.void
          Deferred.doneUnsafe(switched, Effect.succeed(evt.data as FacultySwitchedData))
          return Effect.void
        })
        yield* Effect.addFinalizer(() => unsub)

        yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "reviewer",
          noReply: true,
          parts: [{ type: "text", text: "review work" }],
        })

        yield* llm.text("review analysis")
        yield* prompt.loop({ sessionID: chat.id })

        yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "architect",
          noReply: true,
          parts: [{ type: "text", text: "switch to architect" }],
        })

        yield* llm.text("summary: isolated review work")
        yield* llm.text("architect plan")
        yield* prompt.loop({ sessionID: chat.id })

        const data = yield* Deferred.await(switched).pipe(Effect.timeout("5 seconds"))
        expect(data).toBeDefined()

        const filtered = yield* MessageV2.filterCompactedEffect(chat.id).pipe(
          Effect.provideService(Database.Service, yield* Database.Service),
        )
        const hasOldFaculty = filtered.some((msg) => msg.info.role === "user" && msg.info.faculty === "reviewer")
        expect(hasOldFaculty).toBe(false)
      }),
    { git: true },
  )

  it.instance(
    "trigger=message for message-level faculty switch",
    () =>
      Effect.gen(function* () {
        const { llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: {
            reviewer: { description: "Review specialist" },
            architect: { description: "Architecture specialist", context: "summarize" },
          },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const events = yield* EventV2Bridge.Service

        const chat = yield* sessions.create({ title: "trigger message" })

        const switched = yield* Deferred.make<FacultySwitchedData>()
        const unsub = yield* events.listen((evt) => {
          if (evt.type !== SessionV1.Event.FacultySwitched.type) return Effect.void
          if ((evt.data as FacultySwitchedData).sessionID !== chat.id) return Effect.void
          Deferred.doneUnsafe(switched, Effect.succeed(evt.data as FacultySwitchedData))
          return Effect.void
        })
        yield* Effect.addFinalizer(() => unsub)

        yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "reviewer",
          noReply: true,
          parts: [{ type: "text", text: "hello" }],
        })

        yield* llm.text("review response")
        yield* prompt.loop({ sessionID: chat.id })

        yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "architect",
          noReply: true,
          parts: [{ type: "text", text: "switch" }],
        })

        yield* llm.text("architect response")
        yield* prompt.loop({ sessionID: chat.id })

        const data = yield* Deferred.await(switched).pipe(Effect.timeout("5 seconds"))
        expect(data.trigger).toBe("message")
      }),
    { git: true },
  )
})
