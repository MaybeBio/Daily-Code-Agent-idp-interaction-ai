import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { describe, expect } from "bun:test"
import { Effect, Fiber, Layer } from "effect"
import path from "path"
import { Agent as AgentSvc } from "../../src/agent/agent"
import { BackgroundJob } from "@/background/job"
import { Command } from "../../src/command"
import { Config } from "@/config/config"
import { LSP } from "@/lsp/lsp"
import { MCP } from "../../src/mcp"
import { Permission } from "../../src/permission"
import { Plugin } from "../../src/plugin"
import { Provider as ProviderSvc } from "@/provider/provider"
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
import { MessageID, PartID, SessionID } from "../../src/session/schema"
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
import { Database } from "@polymath-ai/core/database/database"
import { EventV2Bridge } from "@/event-v2-bridge"
import { SessionProjector } from "@polymath-ai/core/session/projector"
import { TestInstance } from "../fixture/fixture"
import { awaitWithTimeout, testEffect } from "../lib/effect"
import { TestLLMServer } from "../lib/llm-server"
import { RuntimeFlags } from "@/effect/runtime-flags"
import { ProviderV2 } from "@polymath-ai/core/provider"
import { ModelV2 } from "@polymath-ai/core/model"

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

function makeMcp(instructions: MCP.ServerInstructions[] = []) {
  return Layer.succeed(
    MCP.Service,
    MCP.Service.of({
      status: () => Effect.succeed({}),
      clients: () => Effect.succeed({}),
      instructions: () => Effect.succeed(instructions),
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
      finishAuth: () => Effect.die("unexpected MCP auth in faculty tests"),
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
  AgentSvc.node,
  Faculty.node,
  Command.node,
  Permission.node,
  Plugin.node,
  Config.node,
  ProviderSvc.node,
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

function makeHttp(input?: { mcpInstructions?: MCP.ServerInstructions[] }) {
  const root = LayerNode.group([promptRoot, testLLMServerNode])
  return LayerNode.compile(root, [
    [SessionSummary.node, summary],
    [LSP.node, lsp],
    [MCP.node, makeMcp(input?.mcpInstructions)],
    [RuntimeFlags.node, runtimeFlags],
  ] as const)
}

const testLLMServerNode = LayerNode.make({ service: TestLLMServer, layer: TestLLMServer.layer, deps: [] })

const it = testEffect(makeHttp())
const withMcpInstructions = testEffect(
  makeHttp({
    mcpInstructions: [
      { name: "guide-server", instructions: "Use lookup before mutate.", tools: ["guide-server_lookup"] },
      { name: "other-server", instructions: "Other server instructions.", tools: ["other-server_tool"] },
    ],
  }),
)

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
        "faculty-model": {
          id: "faculty-model",
          name: "Faculty Model",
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

const user = Effect.fn("test.user")(function* (sessionID: SessionID, text: string, faculty?: string) {
  const session = yield* Session.Service
  const msg = yield* session.updateMessage({
    id: MessageID.ascending(),
    role: "user",
    sessionID,
    agent: "build",
    faculty,
    model: ref,
    time: { created: Date.now() },
  })
  yield* session.updatePart({
    id: PartID.ascending(),
    messageID: msg.id,
    sessionID,
    type: "text",
    text,
  })
  return msg
})

describe("faculty prompt integration", () => {
  it.instance(
    "stamps user and assistant messages and mirrors the session faculty",
    () =>
      Effect.gen(function* () {
        const { llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: { reviewer: { description: "Review specialist" } },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "faculty stamps" })

        const message = yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "reviewer",
          noReply: true,
          parts: [{ type: "text", text: "hello" }],
        })
        expect(message.info.role).toBe("user")
        if (message.info.role === "user") expect(message.info.faculty).toBe("reviewer")

        const session = yield* sessions.get(chat.id)
        expect(session.faculty).toBe("reviewer")

        yield* llm.text("world")
        const result = yield* prompt.loop({ sessionID: chat.id })
        expect(result.info.role).toBe("assistant")
        if (result.info.role === "assistant") expect(result.info.faculty).toBe("reviewer")
      }),
    { git: true },
  )

  it.instance(
    "rejects unknown faculty with available list",
    () =>
      Effect.gen(function* () {
        yield* useServerConfig(providerCfg)
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "unknown faculty" })

        const exit = yield* prompt
          .prompt({
            sessionID: chat.id,
            faculty: "ghost",
            noReply: true,
            parts: [{ type: "text", text: "hello" }],
          })
          .pipe(Effect.exit)
        expect(exit._tag).toBe("Failure")
      }),
    {
      git: true,
      config: {
        faculty: { reviewer: { description: "Review specialist" } },
      },
    },
  )

  it.instance(
    "session continues with the mirrored faculty when input omits it",
    () =>
      Effect.gen(function* () {
        yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: { reviewer: { description: "Review specialist" } },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "sticky faculty" })

        const first = yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "reviewer",
          noReply: true,
          parts: [{ type: "text", text: "hello" }],
        })
        if (first.info.role === "user") expect(first.info.faculty).toBe("reviewer")

        const second = yield* prompt.prompt({
          sessionID: chat.id,
          noReply: true,
          parts: [{ type: "text", text: "again" }],
        })
        if (second.info.role === "user") expect(second.info.faculty).toBe("reviewer")
      }),
    { git: true },
  )

  it.instance(
    "default_faculty applies to sessions without a faculty",
    () =>
      Effect.gen(function* () {
        yield* useServerConfig((url) => ({
          ...providerCfg(url),
          default_faculty: "reviewer",
          faculty: { reviewer: { description: "Review specialist" } },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "default faculty" })

        const message = yield* prompt.prompt({
          sessionID: chat.id,
          noReply: true,
          parts: [{ type: "text", text: "hello" }],
        })
        if (message.info.role === "user") expect(message.info.faculty).toBe("reviewer")
        expect((yield* sessions.get(chat.id)).faculty).toBe("reviewer")
      }),
    { git: true },
  )

  it.instance(
    "explicit null faculty clears session mirror and leaves user message unstamped",
    () =>
      Effect.gen(function* () {
        yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: { reviewer: { description: "Review specialist" } },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "null clear" })

        // First, set faculty via explicit name
        const first = yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "reviewer",
          noReply: true,
          parts: [{ type: "text", text: "hello" }],
        })
        if (first.info.role === "user") expect(first.info.faculty).toBe("reviewer")
        expect((yield* sessions.get(chat.id)).faculty).toBe("reviewer")

        // Second, clear with explicit null
        const second = yield* prompt.prompt({
          sessionID: chat.id,
          faculty: null,
          noReply: true,
          parts: [{ type: "text", text: "clear" }],
        })
        if (second.info.role === "user") expect(second.info.faculty).toBeUndefined()
        expect((yield* sessions.get(chat.id)).faculty).toBeUndefined()

        // Third, omit faculty — should remain bare (not sticky back to reviewer)
        const third = yield* prompt.prompt({
          sessionID: chat.id,
          noReply: true,
          parts: [{ type: "text", text: "still bare" }],
        })
        if (third.info.role === "user") expect(third.info.faculty).toBeUndefined()
        expect((yield* sessions.get(chat.id)).faculty).toBeUndefined()
      }),
    { git: true },
  )

  it.instance(
    "model chain prefers input, then agent, then faculty, then session fallback",
    () =>
      Effect.gen(function* () {
        yield* useServerConfig((url) => ({
          ...providerCfg(url),
          model: "test/test-model",
          faculty: {
            modeled: { description: "Faculty with model", model: "test/faculty-model" },
          },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "model chain" })

        // faculty model wins over the session fallback
        const facultyModel = yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "modeled",
          noReply: true,
          parts: [{ type: "text", text: "hello" }],
        })
        if (facultyModel.info.role === "user") {
          expect(String(facultyModel.info.model.modelID)).toBe("faculty-model")
        }

        // explicit input model wins over the faculty model
        const inputModel = yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "modeled",
          model: ref,
          noReply: true,
          parts: [{ type: "text", text: "hello" }],
        })
        if (inputModel.info.role === "user") {
          expect(String(inputModel.info.model.modelID)).toBe("test-model")
        }

        // a fresh session without a faculty falls back to the config model
        const bare = yield* sessions.create({ title: "model chain bare" })
        const fallback = yield* prompt.prompt({
          sessionID: bare.id,
          noReply: true,
          parts: [{ type: "text", text: "hello" }],
        })
        if (fallback.info.role === "user") {
          expect(String(fallback.info.model.modelID)).toBe("test-model")
          expect(fallback.info.faculty).toBeUndefined()
        }
      }),
    { git: true },
  )

  it.instance(
    "overlay faculty prompt is appended after skills",
    () =>
      Effect.gen(function* () {
        const { llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: { reviewer: { description: "Review specialist" } },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "overlay" })
        yield* llm.hang
        yield* user(chat.id, "hello", "reviewer")

        const fiber = yield* prompt.loop({ sessionID: chat.id }).pipe(Effect.forkChild)
        yield* awaitWithTimeout(llm.wait(1), "timed out waiting for faculty request", "10 seconds")

        const hits = yield* llm.hits
        const body = JSON.stringify(hits[0]?.body)
        expect(body).toContain("You are polymath")
        expect(body).toContain('<faculty name=\\"reviewer\\" description=\\"Review specialist\\">')
        expect(body).toContain("You review code with care.")
        const facultyPos = body.indexOf("<faculty name=")
        const skillsPos = body.indexOf("Skills provide specialized instructions")
        expect(facultyPos).toBeGreaterThan(skillsPos)
        yield* Fiber.interrupt(fiber)
      }),
    {
      git: true,
      init: (dir) =>
        Effect.promise(() =>
          Bun.write(
            path.join(dir, ".polymath", "faculty", "reviewer.md"),
            `---
description: Review specialist
---
You review code with care.`,
          ),
        ),
    },
  )

  it.instance(
    "replace faculty prompt substitutes the provider default prompt",
    () =>
      Effect.gen(function* () {
        const { llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: {
            replacer: { description: "Replacer", base: "replace", prompt: "FACULTY REPLACE PROMPT" },
          },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "replace" })
        yield* llm.hang
        yield* user(chat.id, "hello", "replacer")

        const fiber = yield* prompt.loop({ sessionID: chat.id }).pipe(Effect.forkChild)
        yield* awaitWithTimeout(llm.wait(1), "timed out waiting for faculty request", "10 seconds")

        const hits = yield* llm.hits
        const body = JSON.stringify(hits[0]?.body)
        expect(body).toContain("FACULTY REPLACE PROMPT")
        expect(body).not.toContain("You are polymath")
        expect(body).not.toContain("<faculty name=")
        yield* Fiber.interrupt(fiber)
      }),
    { git: true },
  )

  it.instance(
    "faculty skill whitelist filters the system prompt skill list",
    () =>
      Effect.gen(function* () {
        const { llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: {
            restricted: { description: "Restricted", skills: ["project-skill"] },
          },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "skills" })
        yield* llm.hang
        yield* user(chat.id, "hello", "restricted")

        const fiber = yield* prompt.loop({ sessionID: chat.id }).pipe(Effect.forkChild)
        yield* awaitWithTimeout(llm.wait(1), "timed out waiting for faculty request", "10 seconds")

        const hits = yield* llm.hits
        const body = JSON.stringify(hits[0]?.body)
        expect(body).toContain("<name>project-skill</name>")
        expect(body).not.toContain("<name>customize-polymath</name>")
        yield* Fiber.interrupt(fiber)
      }),
    {
      git: true,
      init: (dir) =>
        Effect.promise(() =>
          Bun.write(
            path.join(dir, ".polymath", "skill", "project-skill", "SKILL.md"),
            `---
name: project-skill
description: Project skill.
---
# Project Skill
`,
          ),
        ),
    },
  )

  it.instance(
    "empty faculty skill list removes the skill section",
    () =>
      Effect.gen(function* () {
        const { llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: {
            noskills: { description: "No skills", skills: [] },
          },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "no skills" })
        yield* llm.hang
        yield* user(chat.id, "hello", "noskills")

        const fiber = yield* prompt.loop({ sessionID: chat.id }).pipe(Effect.forkChild)
        yield* awaitWithTimeout(llm.wait(1), "timed out waiting for faculty request", "10 seconds")

        const hits = yield* llm.hits
        const body = JSON.stringify(hits[0]?.body)
        expect(body).not.toContain("Skills provide specialized instructions")
        expect(body).not.toContain("customize-polymath")
        yield* Fiber.interrupt(fiber)
      }),
    { git: true },
  )

  withMcpInstructions.instance(
    "faculty mcp whitelist filters mcp instructions",
    () =>
      Effect.gen(function* () {
        const { llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: {
            gated: { description: "Gated", mcp: { "guide-server": true } },
          },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "mcp gate" })
        yield* llm.hang
        yield* user(chat.id, "hello", "gated")

        const fiber = yield* prompt.loop({ sessionID: chat.id }).pipe(Effect.forkChild)
        yield* awaitWithTimeout(llm.wait(1), "timed out waiting for faculty request", "10 seconds")

        const hits = yield* llm.hits
        const body = JSON.stringify(hits[0]?.body)
        expect(body).toContain('<server name=\\"guide-server\\">')
        expect(body).toContain("Use lookup before mutate.")
        expect(body).not.toContain("other-server")
        yield* Fiber.interrupt(fiber)
      }),
    { git: true },
  )

  it.instance(
    "scratch workdir stamps the assistant path and creates the directory",
    () =>
      Effect.gen(function* () {
        const { dir, llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: {
            scratchy: { description: "Scratch", workdir: { policy: "scratch" } },
          },
        }))
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "scratch" })

        yield* llm.text("done")
        const result = yield* prompt.prompt({
          sessionID: chat.id,
          faculty: "scratchy",
          parts: [{ type: "text", text: "hello" }],
        })
        expect(result.info.role).toBe("assistant")
        if (result.info.role === "assistant") {
          expect(result.info.path.cwd).toBe(
            path.join(dir, ".polymath", "faculty-work", chat.id, "scratchy"),
          )
        }
        const stat = yield* Effect.promise(() =>
          import("fs/promises").then((fs) => fs.stat(path.join(dir, ".polymath", "faculty-work", chat.id, "scratchy"))),
        )
        expect(stat.isDirectory()).toBe(true)
      }),
    { git: true },
  )

  it.instance(
    "faculty instructions are appended to the system prompt",
    () =>
      Effect.gen(function* () {
        const { dir, llm } = yield* useServerConfig((url) => ({
          ...providerCfg(url),
          faculty: {
            instructed: { description: "Instructed", instructions: ["faculty-notes.md"] },
          },
        }))
        yield* Effect.promise(() =>
          Bun.write(path.join(dir, "faculty-notes.md"), "FACULTY INSTRUCTION CONTENT"),
        )
        const prompt = yield* SessionPrompt.Service
        const sessions = yield* Session.Service
        const chat = yield* sessions.create({ title: "instructions" })
        yield* llm.hang
        yield* user(chat.id, "hello", "instructed")

        const fiber = yield* prompt.loop({ sessionID: chat.id }).pipe(Effect.forkChild)
        yield* awaitWithTimeout(llm.wait(1), "timed out waiting for faculty request", "10 seconds")

        const hits = yield* llm.hits
        const body = JSON.stringify(hits[0]?.body)
        expect(body).toContain("FACULTY INSTRUCTION CONTENT")
        yield* Fiber.interrupt(fiber)
      }),
    { git: true },
  )
})
