import path from "node:path"
import Http from "node:http"
import { NodeHttpServer } from "@effect/platform-node"
import { afterEach, describe, expect, mock } from "bun:test"
import { Context, Deferred, Effect, Fiber, FileSystem, Layer, Schema } from "effect"
import { HttpServer, HttpServerRequest, HttpServerResponse } from "effect/unstable/http"
import { OpenAIChat } from "@polymath-ai/llm/protocols/openai-chat"
import { InstallationVersion } from "@polymath-ai/core/installation/version"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { Global } from "@polymath-ai/core/global"
import type { TuiPluginApi } from "@polymath-ai/plugin/tui"
import { createPolymathClient } from "@polymath-ai/sdk/v2"
import { disposeAllInstances, tmpdirScoped } from "../fixture/fixture"
import { resetDatabase } from "../fixture/db"
import { testEffect } from "../lib/effect"
import { httpApiLayer, requestInDirectory } from "./httpapi-layer"

const it = testEffect(httpApiLayer)

afterEach(async () => {
  await disposeAllInstances()
  await resetDatabase()
})

/** Uses the production Catalog, model resolver, runner and API; only the upstream provider is a fixture. */
const fixture = Effect.gen(function* () {
  const calls: Array<{ summary: boolean; body: OpenAIChat.OpenAIChatBody }> = []
  const state = { failure: false }
  const entered = yield* Deferred.make<void>()
  const release = yield* Deferred.make<void>()
  const context = yield* Layer.build(NodeHttpServer.layer(Http.createServer, { host: "127.0.0.1", port: 0 }))
  const provider = Context.get(context, HttpServer.HttpServer)
  yield* provider.serve(
    HttpServerRequest.HttpServerRequest.use((request) =>
      Effect.gen(function* () {
        const body = Schema.decodeUnknownSync(Schema.Struct(OpenAIChat.bodyFields))(yield* request.json)
        const summary = request.headers["x-session-purpose"] === "faculty-handoff"
        calls.push({ summary, body })
        if (summary && state.failure) return HttpServerResponse.text("Fixture summary unavailable", { status: 400 })
        if (
          !summary &&
          body.messages.some((message) => message.role === "user" && message.content === "Hold provider")
        ) {
          yield* Deferred.succeed(entered, undefined)
          yield* Deferred.await(release)
        }
        const switchTool =
          !summary &&
          body.messages.findLast((message) => message.role === "user")?.content === "Switch by tool" &&
          !body.messages.some((message) => message.role === "tool")
        const delta = switchTool
          ? {
              tool_calls: [
                {
                  index: 0,
                  id: "switch",
                  type: "function",
                  function: {
                    name: "faculty_switch",
                    arguments: JSON.stringify({ faculty: "target", reason: "Analyze the evidence" }),
                  },
                },
              ],
            }
          : { content: summary ? "Native Catalog handoff briefing with evidence" : "Provider result with evidence" }
        return HttpServerResponse.text(
          [
            `data: ${JSON.stringify({ choices: [{ delta, finish_reason: null }] })}\n\n`,
            `data: ${JSON.stringify({ choices: [{ delta: {}, finish_reason: switchTool ? "tool_calls" : "stop" }] })}\n\n`,
            "data: [DONE]\n\n",
          ].join(""),
          { contentType: "text/event-stream" },
        )
      }),
    ),
  )
  // The upstream fixture may still be gated after its client has disconnected.
  yield* Effect.addFinalizer(() => Deferred.succeed(release, undefined).pipe(Effect.asVoid))
  const directory = yield* tmpdirScoped({ git: true })
  yield* Effect.promise(() =>
    Bun.write(
      path.join(directory, "polymath.jsonc"),
      JSON.stringify({
        model: "fixture/old",
        snapshots: false,
        providers: {
          fixture: {
            api: {
              type: "aisdk",
              package: "@ai-sdk/openai-compatible",
              url: HttpServer.formatAddress(provider.address),
            },
            models: Object.fromEntries(
              ["old", "target"].map((id) => [
                id,
                {
                  capabilities: { tools: true, input: ["text"], output: ["text"] },
                  limit: { context: 32000, output: 4096 },
                },
              ]),
            ),
          },
        },
        faculty: {
          old: { prompt: "OLD_FACULTY_CONTEXT", model: "fixture/old", skills: [], mcp: {} },
          target: {
            prompt: "TARGET_FACULTY_CONTEXT",
            model: "fixture/target",
            context: "summarize",
            skills: [],
            mcp: {},
          },
        },
      }),
    ),
  )
  const server = yield* HttpServer.HttpServer
  const client = createPolymathClient({
    baseUrl: HttpServer.formatAddress(server.address).replace("0.0.0.0", "127.0.0.1"),
    directory,
  })
  const created = yield* Effect.promise(() =>
    client.v2.session.create(
      {
        faculty: "old",
        model: { providerID: "fixture", id: "old" },
        location: { directory },
        permissions: [{ action: "faculty_switch", resource: "*", effect: "allow" }],
      },
      { throwOnError: true },
    ),
  )
  return { client, sessionID: created.data.data.id, directory, calls, state, entered, release }
})

describe("native Session execution user entry", () => {
  it.live(
    "actual TUI editor sends native input and renders a real provider/tool/Faculty round trip",
    () =>
      Effect.gen(function* () {
        const setup = yield* fixture
        const server = yield* HttpServer.HttpServer
        const { createTestRenderer } = yield* Effect.promise(() => import("@opentui/core/testing"))
        const terminal = yield* Effect.promise(() => createTestRenderer({ width: 100, height: 36, useThread: false }))
        const core = yield* Effect.promise(() => import("@opentui/core"))
        mock.module("@opentui/core", () => ({ ...core, createCliRenderer: async () => terminal.renderer }))
        yield* Effect.addFinalizer(() =>
          Effect.sync(() => {
            if (!terminal.renderer.isDestroyed) terminal.renderer.destroy()
            mock.restore()
          }),
        )
        const { run } = yield* Effect.promise(() => import("../../../../packages/tui/src/app"))
        const { resolve } = yield* Effect.promise(() => import("../../../../packages/tui/src/config"))
        const ready = yield* Deferred.make<void>()
        let api: TuiPluginApi | undefined
        const owner = yield* run({
          url: HttpServer.formatAddress(server.address).replace("0.0.0.0", "127.0.0.1"),
          directory: setup.directory,
          config: resolve({ plugin_enabled: {} }, { terminalSuspend: false }),
          args: { continue: true, sessionID: setup.sessionID },
          pluginHost: {
            async start(input) {
              input.runtime.setupSlots(input.api)
              api = input.api
              Deferred.doneUnsafe(ready, Effect.void)
            },
            async dispose() {},
          },
        }).pipe(Effect.provide(AppNodeBuilder.build(Global.node)), Effect.forkScoped)
        yield* Deferred.await(ready)
        const start = Date.now()
        while (
          !(terminal.renderer.currentFocusedEditor instanceof core.TextareaRenderable) &&
          Date.now() - start < 4000
        ) {
          yield* Effect.promise(() => terminal.renderOnce())
          yield* Effect.sleep("10 millis")
        }
        const editor = terminal.renderer.currentFocusedEditor
        if (!(editor instanceof core.TextareaRenderable))
          return yield* Effect.die("Expected the real Session prompt editor")
        editor.setText("Switch by tool")
        terminal.mockInput.pressEnter()
        const sent = Date.now()
        while (
          !api?.state.session
            .messages(setup.sessionID)
            .some((message) =>
              api?.state
                .part(message.id)
                .some((part) => part.type === "text" && part.text === "Provider result with evidence"),
            ) &&
          Date.now() - sent < 6000
        )
          yield* Effect.sleep("10 millis")
        expect(api?.state.session.get(setup.sessionID)?.faculty).toBe("target")
        expect(
          api?.state.session
            .messages(setup.sessionID)
            .some((message) =>
              api?.state
                .part(message.id)
                .some((part) => part.type === "text" && part.text === "Provider result with evidence"),
            ),
        ).toBe(true)
        expect(setup.calls.some((call) => call.summary)).toBe(true)
        expect(setup.calls.at(-1)?.body.model).toBe("target")
        yield* Effect.promise(() => terminal.waitForFrame((frame) => frame.includes("Provider result")))
        expect(terminal.captureCharFrame()).toContain("Provider result")
        api?.keymap.dispatchCommand("app.exit")
        yield* Fiber.join(owner)
      }),
    15000,
  )

  it.live(
    "native CLI process completes a provider/tool/Faculty round trip and fails on HTTP errors",
    () =>
      Effect.gen(function* () {
        const setup = yield* fixture
        const server = yield* HttpServer.HttpServer
        const root = yield* tmpdirScoped()
        const fs = yield* FileSystem.FileSystem
        yield* fs.makeDirectory(path.join(root, "state/polymath"), { recursive: true })
        yield* fs.writeFileString(
          path.join(root, "state/polymath/server.json"),
          JSON.stringify({
            id: "native-cli-fixture",
            version: InstallationVersion,
            url: HttpServer.formatAddress(server.address).replace("0.0.0.0", "127.0.0.1"),
            pid: process.pid,
          }),
        )
        const invoke = (operation: string, data?: unknown) =>
          Effect.promise(async () => {
            const child = Bun.spawn(
              [
                process.execPath,
                path.resolve(import.meta.dir, "../../../../packages/cli/src/index.ts"),
                "api",
                operation,
                "--param",
                `sessionID=${setup.sessionID}`,
                ...(data === undefined ? [] : ["--data", JSON.stringify(data)]),
              ],
              {
                env: {
                  ...process.env,
                  XDG_STATE_HOME: path.join(root, "state"),
                  XDG_DATA_HOME: path.join(root, "data"),
                  XDG_CACHE_HOME: path.join(root, "cache"),
                  XDG_CONFIG_HOME: path.join(root, "config"),
                },
                stdout: "pipe",
                stderr: "pipe",
              },
            )
            const [exit, stdout, stderr] = await Promise.all([
              child.exited,
              new Response(child.stdout).text(),
              new Response(child.stderr).text(),
            ])
            return { exit, stdout, stderr }
          })
        const admitted = yield* invoke("v2.session.prompt", { prompt: { text: "Switch by tool" }, resume: false })
        expect(admitted).toMatchObject({ exit: 0 })
        expect(setup.calls).toHaveLength(0)
        const resumed = yield* invoke("v2.session.resume")
        expect(resumed).toMatchObject({ exit: 0 })
        const current = yield* Effect.promise(() =>
          setup.client.v2.session.get({ sessionID: setup.sessionID }, { throwOnError: true }),
        )
        expect(current.data.data.faculty).toBe("target")
        expect(setup.calls.some((call) => call.summary)).toBe(true)
        expect(setup.calls.at(-1)?.body.model).toBe("target")
        yield* Effect.promise(() =>
          setup.client.v2.session.delete({ sessionID: setup.sessionID }, { throwOnError: true }),
        )
        const missing = yield* invoke("v2.session.resume")
        expect(missing.exit).not.toBe(0)
        expect(missing.stdout).toContain("SessionNotFoundError")
      }),
    15000,
  )

  it.live("deletion removes admit-only work and remains usable for a missing filesystem Location", () =>
    Effect.gen(function* () {
      const setup = yield* fixture
      yield* Effect.promise(() =>
        setup.client.v2.session.prompt(
          { sessionID: setup.sessionID, prompt: { text: "Do not run" }, resume: false },
          { throwOnError: true },
        ),
      )
      yield* Effect.promise(() =>
        setup.client.v2.session.delete({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(setup.calls).toEqual([])
      const missing = yield* requestInDirectory(`/api/session/${setup.sessionID}`, setup.directory)
      expect(missing.status).toBe(404)
      const repeated = yield* requestInDirectory(`/api/session/${setup.sessionID}`, setup.directory, {
        method: "DELETE",
      })
      expect(repeated.status).toBe(404)
      expect(yield* repeated.json).toMatchObject({ _tag: "SessionNotFoundError", sessionID: setup.sessionID })
      const brokenDirectory = yield* tmpdirScoped({ git: true })
      const broken = yield* Effect.promise(() =>
        setup.client.v2.session.create({ location: { directory: brokenDirectory } }, { throwOnError: true }),
      )
      const fs = yield* FileSystem.FileSystem
      yield* fs.remove(brokenDirectory, { recursive: true })
      yield* Effect.promise(() =>
        setup.client.v2.session.delete({ sessionID: broken.data.data.id }, { throwOnError: true }),
      )
    }),
  )

  it.live("deletion interrupts an active real provider and clears process-local ownership", () =>
    Effect.gen(function* () {
      const setup = yield* fixture
      yield* Effect.promise(() =>
        setup.client.v2.session.prompt(
          { sessionID: setup.sessionID, prompt: { text: "Hold provider" } },
          { throwOnError: true },
        ),
      )
      yield* Deferred.await(setup.entered)
      yield* Effect.promise(() =>
        setup.client.v2.session.delete({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      const active = yield* Effect.promise(() => setup.client.v2.session.active({ throwOnError: true }))
      expect(active.data.data).not.toHaveProperty(setup.sessionID)
      expect(setup.calls).toHaveLength(1)
      const missing = yield* requestInDirectory(`/api/session/${setup.sessionID}/resume`, setup.directory, {
        method: "POST",
      })
      expect(missing.status).toBe(404)
    }),
  )

  it.live("idle wait leaves admission pending; explicit resume executes real Catalog models and Faculty handoff", () =>
    Effect.gen(function* () {
      const setup = yield* fixture
      const admitted = yield* Effect.promise(() =>
        setup.client.v2.session.prompt(
          { sessionID: setup.sessionID, prompt: { text: "Original task" }, resume: false },
          { throwOnError: true },
        ),
      )
      const renamed = yield* Effect.promise(() =>
        setup.client.v2.session.rename(
          { sessionID: setup.sessionID, title: "Evidence review" },
          { throwOnError: true },
        ),
      )
      expect(renamed.data.data).toMatchObject({
        title: "Evidence review",
        faculty: "old",
        model: { providerID: "fixture", id: "old" },
        permissions: [{ action: "faculty_switch", resource: "*", effect: "allow" }],
      })
      expect(setup.calls).toEqual([])
      yield* Effect.promise(() => setup.client.v2.session.wait({ sessionID: setup.sessionID }, { throwOnError: true }))
      expect(setup.calls).toEqual([])
      expect(admitted.data.data.promotedSeq).toBeUndefined()
      const empty = yield* Effect.promise(() =>
        setup.client.v2.session.messages({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(empty.data.data).toEqual([])
      yield* Effect.promise(() =>
        setup.client.v2.session.resume({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(setup.calls.map((call) => call.body.model)).toEqual(["old"])
      yield* Effect.promise(() =>
        setup.client.v2.session.prompt(
          { sessionID: setup.sessionID, prompt: { text: "Analyze next", faculty: "target" }, resume: false },
          { throwOnError: true },
        ),
      )
      yield* Effect.promise(() => setup.client.v2.session.wait({ sessionID: setup.sessionID }, { throwOnError: true }))
      expect(setup.calls).toHaveLength(1)
      yield* Effect.promise(() =>
        setup.client.v2.session.resume({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(setup.calls.map((call) => [call.summary, call.body.model])).toEqual([
        [false, "old"],
        [true, "old"],
        [false, "target"],
      ])
      expect(JSON.stringify(setup.calls.at(-1)?.body.messages)).toContain("TARGET_FACULTY_CONTEXT")
      const info = yield* Effect.promise(() =>
        setup.client.v2.session.get({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(info.data.data.faculty).toBe("target")
      // The saved selection stays a fallback; the new Faculty controls the actual provider turn.
      expect(info.data.data.model?.id).toBe("old")
      const history = yield* Effect.promise(() =>
        setup.client.v2.session.messages({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(history.data.data.find((message) => message.type === "assistant")?.model.id).toBe("target")
      expect(
        history.data.data.some(
          (message) => message.type === "compaction" && message.summary.includes("handoff briefing"),
        ),
      ).toBe(true)
    }),
  )

  it.live("wait joins active provider work without starting another provider turn", () =>
    Effect.gen(function* () {
      const setup = yield* fixture
      yield* Effect.promise(() =>
        setup.client.v2.session.prompt(
          { sessionID: setup.sessionID, prompt: { text: "Hold provider" }, resume: false },
          { throwOnError: true },
        ),
      )
      const run = yield* Effect.promise(() =>
        setup.client.v2.session.resume({ sessionID: setup.sessionID }, { throwOnError: true }),
      ).pipe(Effect.forkChild)
      yield* Deferred.await(setup.entered)
      const waiter = yield* Effect.promise(() =>
        setup.client.v2.session.wait({ sessionID: setup.sessionID }, { throwOnError: true }),
      ).pipe(Effect.forkChild)
      yield* Effect.yieldNow
      expect(setup.calls).toHaveLength(1)
      yield* Deferred.succeed(setup.release, undefined)
      yield* Effect.all([Fiber.join(run), Fiber.join(waiter)])
      yield* Effect.promise(() => setup.client.v2.session.wait({ sessionID: setup.sessionID }, { throwOnError: true }))
      expect(setup.calls).toHaveLength(1)
    }),
  )

  it.live("native faculty_switch performs a real provider/tool/provider round trip", () =>
    Effect.gen(function* () {
      const setup = yield* fixture
      yield* Effect.promise(() =>
        setup.client.v2.session.prompt(
          { sessionID: setup.sessionID, prompt: { text: "Switch by tool" }, resume: false },
          { throwOnError: true },
        ),
      )
      yield* Effect.promise(() =>
        setup.client.v2.session.resume({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(setup.calls.map((call) => [call.summary, call.body.model])).toEqual([
        [false, "old"],
        [true, "old"],
        [false, "target"],
      ])
      expect(
        setup.calls[0]?.body.tools?.some((tool) => tool.type === "function" && tool.function.name === "faculty_switch"),
      ).toBe(true)
      const info = yield* Effect.promise(() =>
        setup.client.v2.session.get({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(info.data.data.faculty).toBe("target")
      const history = yield* Effect.promise(() =>
        setup.client.v2.session.messages({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(
        history.data.data.some(
          (message) =>
            message.type === "assistant" &&
            message.content.some(
              (part) => part.type === "tool" && part.name === "faculty_switch" && part.state.status === "completed",
            ),
        ),
      ).toBe(true)
    }),
  )

  it.live("wait and resume reject missing sessions through the native contract", () =>
    Effect.gen(function* () {
      const directory = yield* tmpdirScoped({ git: true })
      for (const operation of ["wait", "resume"]) {
        const response = yield* requestInDirectory(`/api/session/ses_missing/${operation}`, directory, {
          method: "POST",
        })
        expect(response.status).toBe(404)
        expect(yield* response.json).toMatchObject({ _tag: "SessionNotFoundError", sessionID: "ses_missing" })
      }
      const renamed = yield* requestInDirectory("/api/session/ses_missing/title", directory, {
        method: "POST",
        headers: { "content-type": "application/json" },
        body: JSON.stringify({ title: "Missing" }),
      })
      expect(renamed.status).toBe(404)
      expect(yield* renamed.json).toMatchObject({ _tag: "SessionNotFoundError", sessionID: "ses_missing" })
    }),
  )

  it.live("only explicit resume retries a failed real Catalog Faculty summary", () =>
    Effect.gen(function* () {
      const setup = yield* fixture
      yield* Effect.promise(() =>
        setup.client.v2.session.prompt(
          { sessionID: setup.sessionID, prompt: { text: "Original evidence" }, resume: false },
          { throwOnError: true },
        ),
      )
      yield* Effect.promise(() =>
        setup.client.v2.session.resume({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      yield* Effect.promise(() =>
        setup.client.v2.session.prompt(
          { sessionID: setup.sessionID, prompt: { text: "Analyze evidence", faculty: "target" }, resume: false },
          { throwOnError: true },
        ),
      )
      setup.state.failure = true
      const failed = yield* requestInDirectory(`/api/session/${setup.sessionID}/resume`, setup.directory, {
        method: "POST",
      })
      expect(failed.status).toBe(500)
      expect(yield* failed.json).toMatchObject({ _tag: "UnknownError", ref: expect.any(String) })
      expect(setup.calls.map((call) => [call.summary, call.body.model])).toEqual([
        [false, "old"],
        [true, "old"],
      ])
      yield* Effect.promise(() => setup.client.v2.session.wait({ sessionID: setup.sessionID }, { throwOnError: true }))
      expect(setup.calls).toHaveLength(2)
      setup.state.failure = false
      yield* Effect.promise(() =>
        setup.client.v2.session.resume({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(setup.calls.map((call) => [call.summary, call.body.model])).toEqual([
        [false, "old"],
        [true, "old"],
        [true, "old"],
        [false, "target"],
      ])
      const info = yield* Effect.promise(() =>
        setup.client.v2.session.get({ sessionID: setup.sessionID }, { throwOnError: true }),
      )
      expect(info.data.data.faculty).toBe("target")
    }),
  )
})
