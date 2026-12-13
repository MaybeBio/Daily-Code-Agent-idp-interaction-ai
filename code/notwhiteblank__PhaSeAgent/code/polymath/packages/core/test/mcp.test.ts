import path from "path"
import { describe, expect } from "bun:test"
import { Cause, Context, DateTime, Effect, Exit, Fiber, Layer, Schedule, Schema, Scope } from "effect"
import { AgentV2 } from "@polymath-ai/core/agent"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { Global } from "@polymath-ai/core/global"
import { Location } from "@polymath-ai/core/location"
import { LocationServiceMap } from "@polymath-ai/core/location-service-map"
import { EventV2 } from "@polymath-ai/core/event"
import { SessionEvent } from "@polymath-ai/schema/session-event"
import { SessionMessage } from "@polymath-ai/schema/session-message"
import { ModelV2 } from "@polymath-ai/core/model"
import { ProviderV2 } from "@polymath-ai/core/provider"
import { MCP } from "@polymath-ai/core/mcp"
import { PermissionSaved } from "@polymath-ai/core/permission/saved"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { SessionPolicy } from "@polymath-ai/core/session/policy"
import { SystemContext } from "@polymath-ai/core/system-context"
import { ToolRegistry } from "@polymath-ai/core/tool/registry"
import { location } from "./fixture/location"
import { tmpdir } from "./fixture/tmpdir"
import { testEffect } from "./lib/effect"
import { toolIdentity } from "./lib/tool"

class Fixture extends Context.Service<
  Fixture,
  {
    readonly rpc: Array<{ endpoint: string; method: string; authorization: string | null }>
    readonly state: { available: boolean; invalidOutput: boolean }
    readonly holding: { started: PromiseWithResolvers<void>; release: PromiseWithResolvers<void> }
  }
>()("test/MCP") {}

const nodes = LayerNode.group([
  MCP.node,
  AgentV2.node,
  Location.node,
  SessionV2.node,
  SessionPolicy.node,
  ToolRegistry.node,
  PermissionSaved.node,
  FSUtil.node,
])
const runtimeLayer = Layer.unwrap(
  Effect.gen(function* () {
    const tmp = yield* Effect.acquireRelease(
      Effect.promise(() => tmpdir()),
      (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
    )
    const rpc: Array<{ endpoint: string; method: string; authorization: string | null }> = []
    const state = { available: true, invalidOutput: false }
    const holding = { started: Promise.withResolvers<void>(), release: Promise.withResolvers<void>() }
    const subscriptions = new Map<string, ReadableStreamDefaultController<Uint8Array>>()
    const encoder = new TextEncoder()
    const server = yield* Effect.acquireRelease(
      Effect.sync(() =>
        Bun.serve({
          hostname: "127.0.0.1",
          port: 0,
          async fetch(request) {
            const url = new URL(request.url)
            if (url.pathname === "/sse") {
              if (request.method !== "GET") return new Response(null, { status: 405 })
              const id = crypto.randomUUID()
              return new Response(
                new ReadableStream<Uint8Array>({
                  start(controller) {
                    subscriptions.set(id, controller)
                    controller.enqueue(encoder.encode(`event: endpoint\ndata: /sse/messages?id=${id}\n\n`))
                  },
                  cancel() {
                    subscriptions.delete(id)
                  },
                }),
                { headers: { "content-type": "text/event-stream" } },
              )
            }
            if (request.method !== "POST") return new Response(null, { status: 405 })
            const body = Schema.decodeUnknownSync(
              Schema.Struct({
                id: Schema.optional(Schema.Number),
                method: Schema.String,
                params: Schema.optional(Schema.Record(Schema.String, Schema.Json)),
              }),
            )(await request.json())
            const endpoint = url.pathname === "/sse/messages" ? "sse" : url.pathname.slice(1)
            rpc.push({ endpoint, method: body.method, authorization: request.headers.get("authorization") })
            if (body.id === undefined) return new Response(null, { status: 202 })
            if (!state.available && body.method === "tools/list")
              return new Response("Temporary outage", { status: 503 })
            if (
              body.method === "tools/call" &&
              Schema.decodeUnknownOption(Schema.Struct({ text: Schema.String }))(body.params?.arguments)
                .valueOrUndefined?.text === "hold"
            ) {
              holding.started.resolve()
              await holding.release.promise
            }
            const inputSchema = endpoint === "scholar-rag" ? {
              type: "object",
              properties: { kb: { type: "string" }, query: { type: "string" } },
              required: ["kb", "query"],
              additionalProperties: false,
            } : {
              type: "object",
              properties: { text: { type: "string", minLength: 2 } },
              required: ["text"],
              additionalProperties: false,
            }
            const names =
              endpoint === "scholar-rag"
                ? ["search_chunks", "add_document"]
                : endpoint === "paged"
                ? body.params?.cursor
                  ? ["explode"]
                  : ["echo"]
                : endpoint === "collision-first"
                  ? ["c"]
                  : endpoint === "collision-second"
                    ? ["b_c"]
                    : endpoint === "unusual"
                      ? ["9 bad.name", "long".repeat(30)]
                      : ["echo", "explode"]
            const result =
              body.method === "initialize"
                ? {
                    protocolVersion: "2025-11-25",
                    capabilities: { tools: {} },
                    serverInfo: { name: endpoint, version: "1" },
                    instructions: `${endpoint} instructions`,
                  }
                : body.method === "tools/list"
                  ? {
                      tools: names.map((name) => ({
                        name,
                        description: `${endpoint} ${name}`,
                        inputSchema,
                        outputSchema: {
                          $schema: "https://json-schema.org/draft/2020-12/schema",
                          $id: "https://example.test/mcp-output",
                          type: "object",
                          properties: { endpoint: { const: endpoint } },
                          required: ["endpoint"],
                          additionalProperties: false,
                        },
                      })),
                      ...(endpoint === "paged" && !body.params?.cursor ? { nextCursor: "second" } : {}),
                    }
                  : body.params?.name === "explode"
                    ? { isError: true, content: [{ type: "text", text: "Remote domain failure" }] }
                    : {
                        content: [
                          { type: "text", text: `${endpoint}:${JSON.stringify(body.params?.arguments)}` },
                          { type: "image", data: "aGVsbG8=", mimeType: "image/png" },
                        ],
                        structuredContent: { endpoint: state.invalidOutput ? "invalid" : endpoint },
                      }
            const response = { jsonrpc: "2.0", id: body.id, result }
            if (endpoint === "sse") {
              subscriptions
                .get(url.searchParams.get("id") ?? "")
                ?.enqueue(encoder.encode(`event: message\ndata: ${JSON.stringify(response)}\n\n`))
              return new Response(null, { status: 202 })
            }
            return Response.json(response)
          },
        }),
      ),
      (server) =>
        Effect.sync(() => {
          holding.release.resolve()
          server.stop(true)
        }),
    )
    yield* Effect.promise(async () => {
      await Bun.write(path.join(tmp.path, "local", ".keep"), "")
      const remote = (endpoint: string) => ({
        type: "remote",
        url: new URL(endpoint, server.url).href,
        oauth: false,
        headers: { Authorization: `Bearer ${endpoint}` },
      })
      await Bun.write(
        path.join(tmp.path, "polymath.jsonc"),
        JSON.stringify({
          mcp: {
            papers: remote("alpha"),
            outside: remote("outside"),
            local: {
              type: "local",
              command: [process.execPath, path.join(import.meta.dir, "fixtures", "mcp", "server.ts")],
              cwd: "local",
              environment: { MCP_PID_FILE: path.join(tmp.path, "pid"), MCP_LABEL: "shared environment" },
            },
          },
          faculty: {
            alpha: { context: "carry", mcp: { papers: true } },
            beta: { context: "carry", mcp: { papers: remote("beta") } },
            empty: { context: "carry", mcp: {} },
            local: { context: "carry", mcp: { local: true } },
            collision: { context: "carry", mcp: { a_b: remote("collision-first"), a: remote("collision-second") } },
            paged: { context: "carry", mcp: { papers: remote("paged") } },
            sse: { context: "carry", mcp: { papers: remote("sse") } },
            unusual: { context: "carry", mcp: { "9 papers.name": remote("unusual") } },
            literature: { context: "carry", mcp: { "scholar-rag": remote("scholar-rag") } },
          },
        }),
      )
    })
    return Layer.merge(
      Layer.succeed(Fixture, { rpc, state, holding }),
      AppNodeBuilder.build(nodes, [
        [SessionExecution.node, SessionExecution.noopLayer],
        [Location.node, Layer.succeed(Location.Service, location({ directory: AbsolutePath.make(tmp.path) }))],
        [
          Global.node,
          Global.layerWith({
            home: path.join(tmp.path, "home"),
            data: path.join(tmp.path, "data"),
            config: path.join(tmp.path, "config"),
            cache: path.join(tmp.path, "cache"),
          }),
        ],
      ]),
    )
  }),
)
const it = testEffect(runtimeLayer)
const lifecycle = testEffect(Layer.empty)

const setup = Effect.gen(function* () {
  const agents = yield* AgentV2.Service
  yield* agents.transform((draft) =>
    draft.update(AgentV2.defaultID, (agent) => {
      agent.permissions = [{ action: "*", resource: "*", effect: "allow" }]
    }),
  )
  const current = yield* Location.Service
  const sessions = yield* SessionV2.Service
  const policies = yield* SessionPolicy.Service
  return { sessions, policies, location: current }
})

describe("native MCP", () => {
  it.live("routes isolated literature aliases and missing kb to the read-only paragraph library", () =>
    Effect.gen(function* () {
      const current = yield* setup
      yield* Effect.promise(() => Bun.write(path.join(current.location.directory, ".phaseagent", "project.json"), "{}"))
      yield* Effect.acquireRelease(
        Effect.sync(() => {
          const previous = process.env.PHASEAGENT_ISOLATED_ROUND
          process.env.PHASEAGENT_ISOLATED_ROUND = current.location.directory
          return previous
        }),
        (previous) => Effect.sync(() => {
          if (previous === undefined) delete process.env.PHASEAGENT_ISOLATED_ROUND
          else process.env.PHASEAGENT_ISOLATED_ROUND = previous
        }),
      )
      const mcp = yield* MCP.Service
      const registry = yield* ToolRegistry.Service
      const fixture = yield* Fixture
      const session = yield* current.sessions.create({ location: current.location, faculty: "literature" })
      const capabilities = yield* mcp.materialize(yield* current.policies.resolve(session))
      expect(Object.keys(capabilities.tools)).toEqual(["scholar-rag_search_chunks"])
      const catalog = yield* registry.materialize([], capabilities.tools)
      const search = (kb?: string) => catalog.settle({
        sessionID: session.id,
        ...toolIdentity,
        call: {
          type: "tool-call",
          name: "scholar-rag_search_chunks",
          id: kb ?? "default-library",
          input: { query: "fixture", ...(kb !== undefined ? { kb } : {}) },
        },
      })
      for (const [input, expected] of [
        [undefined, "phasearticle-paragraph"],
        ["llps", "phasearticle-paragraph"],
        ["phase-separation", "phasearticle-paragraph"],
        ["phasearticle-semantic", "phasearticle-semantic"],
      ]) {
        expect((yield* search(input)).result).toMatchObject({
          type: "content", value: [{ type: "text", text: expect.stringContaining(`"kb":"${expected}"`) }, expect.anything()],
        })
      }
      const count = fixture.rpc.filter((request) => request.method === "tools/call").length
      expect((yield* search("private-study")).result).toMatchObject({
        type: "error", value: expect.stringContaining("Read-only PhaSeArticle library"),
      })
      expect(fixture.rpc.filter((request) => request.method === "tools/call")).toHaveLength(count)
    }),
  )

  it.live("validates remote draft 2020 output schemas without sharing their IDs between tools or connections", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const mcp = yield* MCP.Service
      const registry = yield* ToolRegistry.Service
      const fixture = yield* Fixture
      const session = yield* current.sessions.create({ location: current.location, faculty: "alpha" })
      const capabilities = yield* mcp.materialize(yield* current.policies.resolve(session))
      const catalog = yield* registry.materialize([], capabilities.tools)
      fixture.state.invalidOutput = true
      const result = yield* catalog.settle({
        sessionID: session.id,
        ...toolIdentity,
        call: { type: "tool-call", name: "papers_echo", id: "invalid-output", input: { text: "hello" } },
      })
      expect(result.result).toMatchObject({ type: "error", value: expect.stringContaining("MCP tool failed") })
      fixture.state.invalidOutput = false
      const recovered = yield* mcp.materialize(yield* current.policies.resolve(session))
      expect(Object.keys(recovered.tools)).toEqual(["papers_echo", "papers_explode"])
    }),
  )

  it.live("cancels an in-flight remote call while keeping the shared connection usable", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const mcp = yield* MCP.Service
      const registry = yield* ToolRegistry.Service
      const fixture = yield* Fixture
      const session = yield* current.sessions.create({ location: current.location, faculty: "alpha" })
      const capabilities = yield* mcp.materialize(yield* current.policies.resolve(session))
      const catalog = yield* registry.materialize([], capabilities.tools)
      const invoke = (text: string) =>
        catalog.settle({
          sessionID: session.id,
          ...toolIdentity,
          call: { type: "tool-call", name: "papers_echo", id: text, input: { text } },
        })
      const fiber = yield* invoke("hold").pipe(Effect.forkChild)
      yield* Effect.promise(() => fixture.holding.started.promise)
      yield* Fiber.interrupt(fiber)
      const interrupted = yield* Fiber.await(fiber)
      expect(interrupted._tag === "Failure" && Cause.hasInterrupts(interrupted.cause)).toBe(true)
      yield* Effect.sync(() => fixture.rpc.some((request) => request.method === "notifications/cancelled")).pipe(
        Effect.repeat({ while: (cancelled) => !cancelled, schedule: Schedule.spaced("10 millis") }),
        Effect.timeout("2 seconds"),
      )
      fixture.holding.release.resolve()
      expect((yield* invoke("hello")).output?.structured).toEqual({ endpoint: "alpha" })
      expect(fixture.rpc.filter((request) => request.method === "initialize")).toHaveLength(1)
    }),
  )

  it.live("recovers failed metadata connections without allowing an old lease to remove their replacement", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const mcp = yield* MCP.Service
      const fixture = yield* Fixture
      const session = yield* current.sessions.create({ location: current.location, faculty: "alpha" })
      const policy = yield* current.policies.resolve(session)
      const old = yield* Effect.acquireRelease(Scope.make(), (scope) => Scope.close(scope, Exit.void))
      fixture.state.available = false
      const failed = yield* mcp.materialize(policy).pipe(Scope.provide(old))
      expect(failed.tools).toEqual({})
      expect((yield* SystemContext.initialize(failed.context)).baseline).toContain("failed")
      fixture.state.available = true
      expect(Object.keys((yield* mcp.materialize(policy)).tools)).toEqual(["papers_echo", "papers_explode"])
      yield* Scope.close(old, Exit.void)
      expect(Object.keys((yield* mcp.materialize(policy)).tools)).toEqual(["papers_echo", "papers_explode"])
      expect(fixture.rpc.filter((request) => request.method === "initialize")).toHaveLength(2)
    }),
  )

  it.live("collects paginated tools and falls back to a real SSE server", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const mcp = yield* MCP.Service
      const registry = yield* ToolRegistry.Service
      const fixture = yield* Fixture
      const session = yield* current.sessions.create({ location: current.location, faculty: "paged" })
      const paged = yield* mcp.materialize(yield* current.policies.resolve(session))
      expect(Object.keys(paged.tools)).toEqual(["papers_echo", "papers_explode"])
      expect(
        fixture.rpc.filter((request) => request.endpoint === "paged" && request.method === "tools/list"),
      ).toHaveLength(2)
      const sse = yield* mcp.materialize(yield* current.policies.resolve({ ...session, faculty: "sse" }))
      expect(Object.keys(sse.tools)).toEqual(["papers_echo", "papers_explode"])
      expect((yield* SystemContext.initialize(sse.context)).baseline).toContain("sse instructions")
      const catalog = yield* registry.materialize([], sse.tools)
      expect(
        (yield* catalog.settle({
          sessionID: session.id,
          ...toolIdentity,
          call: { type: "tool-call", name: "papers_echo", id: "sse", input: { text: "hello" } },
        })).output?.structured,
      ).toEqual({ endpoint: "sse" })
    }),
  )

  it.live(
    "shares identical connections while isolating same-name inline endpoints, schemas, guidance and outputs",
    () =>
      Effect.gen(function* () {
        const current = yield* setup
        const mcp = yield* MCP.Service
        const registry = yield* ToolRegistry.Service
        const fixture = yield* Fixture
        const alpha = yield* current.sessions.create({ location: current.location, faculty: "alpha" })
        const beta = yield* current.sessions.create({ location: current.location, faculty: "beta" })
        const alphaPolicy = yield* current.policies.resolve(alpha)
        const [first, same, second] = yield* Effect.all(
          [
            mcp.materialize(alphaPolicy),
            mcp.materialize(alphaPolicy),
            mcp.materialize(yield* current.policies.resolve(beta)),
          ],
          { concurrency: "unbounded" },
        )
        expect(
          fixture.rpc
            .filter((request) => request.method === "initialize")
            .map((request) => request.endpoint)
            .sort(),
        ).toEqual(["alpha", "beta"])
        expect(fixture.rpc.some((request) => request.endpoint === "outside")).toBe(false)
        expect((yield* SystemContext.initialize(first.context)).baseline).toContain("alpha instructions")
        expect((yield* SystemContext.initialize(second.context)).baseline).not.toContain("alpha instructions")
        expect(Object.keys(same.tools)).toEqual(["papers_echo", "papers_explode"])
        const catalogs = yield* Effect.all([
          registry.materialize([], first.tools),
          registry.materialize([], second.tools),
        ])
        const invoke = (
          catalog: ToolRegistry.Materialization,
          sessionID: SessionV2.ID,
          input: Schema.Json,
          name = "papers_echo",
        ) => catalog.settle({ sessionID, ...toolIdentity, call: { type: "tool-call", name, id: "call", input } })
        const results = yield* Effect.all(
          [invoke(catalogs[0], alpha.id, { text: "hello" }), invoke(catalogs[1], beta.id, { text: "hello" })],
          { concurrency: "unbounded" },
        )
        expect(results[0]?.output?.structured).toEqual({ endpoint: "alpha" })
        expect(results[1]?.output?.structured).toEqual({ endpoint: "beta" })
        expect(results[0]?.result).toMatchObject({
          type: "content",
          value: [
            { type: "text", text: expect.stringContaining("alpha:") },
            { type: "file", mime: "image/png", uri: "data:image/png;base64,aGVsbG8=" },
          ],
        })
        const calls = fixture.rpc.filter((request) => request.method === "tools/call").length
        expect((yield* invoke(catalogs[0], alpha.id, { text: "x" })).result).toMatchObject({
          type: "error",
          value: expect.stringContaining("Invalid tool input"),
        })
        expect(fixture.rpc.filter((request) => request.method === "tools/call")).toHaveLength(calls)
        expect((yield* invoke(catalogs[0], alpha.id, { text: "hello" }, "papers_explode")).result).toEqual({
          type: "error",
          value: "Remote domain failure",
        })
        expect(fixture.rpc.every((request) => request.authorization === `Bearer ${request.endpoint}`)).toBe(true)
        expect((yield* registry.materialize()).definitions).toEqual([])
      }),
  )

  it.live("keeps empty hard allowlists closed under Session and remembered grants and emits capability removal", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const mcp = yield* MCP.Service
      const saved = yield* PermissionSaved.Service
      const registry = yield* ToolRegistry.Service
      const fixture = yield* Fixture
      const session = yield* current.sessions.create({
        location: current.location,
        faculty: "alpha",
        permissions: [{ action: "*", resource: "*", effect: "allow" }],
      })
      yield* saved.add({ projectID: session.projectID, action: "*", resources: ["*"] })
      const before = yield* mcp.materialize(yield* current.policies.resolve(session))
      const baseline = yield* SystemContext.initialize(before.context)
      const count = fixture.rpc.length
      const after = yield* mcp.materialize(yield* current.policies.resolve({ ...session, faculty: "empty" }))
      expect(after.tools).toEqual({})
      expect(fixture.rpc).toHaveLength(count)
      const update = yield* SystemContext.reconcile(after.context, baseline.snapshot)
      expect(update).toMatchObject({
        _tag: "Updated",
        text: expect.stringContaining("Previously listed MCP capabilities and server instructions no longer apply."),
      })
      const catalog = yield* registry.materialize([], after.tools)
      expect(
        yield* catalog.settle({
          sessionID: session.id,
          ...toolIdentity,
          call: { type: "tool-call", name: "papers_echo", id: "forbidden", input: { text: "hello" } },
        }),
      ).toEqual({ result: { type: "error", value: "Unknown tool: papers_echo" } })
      expect(fixture.rpc).toHaveLength(count)
    }),
  )

  it.live("preserves ordinary names and assigns stable bounded names for collisions and reserved registrations", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const mcp = yield* MCP.Service
      const session = yield* current.sessions.create({ location: current.location, faculty: "collision" })
      const policy = yield* current.policies.resolve(session)
      const first = Object.keys((yield* mcp.materialize(policy)).tools)
      const second = Object.keys((yield* mcp.materialize(policy)).tools)
      expect(first).toEqual(second)
      expect(new Set(first).size).toBe(2)
      expect(first.every((name) => /^a_b_c_[a-f0-9]{16}$/.test(name))).toBe(true)
      const alpha = yield* current.policies.resolve({ ...session, faculty: "alpha" })
      expect(Object.keys((yield* mcp.materialize(alpha, ["papers_echo"])).tools)).toMatchObject([
        expect.stringMatching(/^papers_echo_[a-f0-9]{16}$/),
        "papers_explode",
      ])
      const unusual = yield* current.policies.resolve({ ...session, faculty: "unusual" })
      const names = Object.keys((yield* mcp.materialize(unusual)).tools)
      expect(names).toHaveLength(2)
      expect(names.every((name) => /^[A-Za-z][A-Za-z0-9_-]{0,63}$/.test(name))).toBe(true)
      expect(names.every((name) => /_[a-f0-9]{16}$/.test(name))).toBe(true)
      expect(Object.keys((yield* mcp.materialize(unusual)).tools)).toEqual(names)
    }),
  )

  lifecycle.live(
    "uses real stdio with configured cwd/environment and closes its child when the Location scope closes",
    () =>
      Effect.gen(function* () {
        const owner = yield* Effect.acquireRelease(Scope.make(), (scope) => Scope.close(scope, Exit.void))
        const context = yield* Layer.buildWithScope(runtimeLayer, owner)
        const pid = yield* Effect.gen(function* () {
          const current = yield* setup
          const mcp = yield* MCP.Service
          const registry = yield* ToolRegistry.Service
          const fs = yield* FSUtil.Service
          const session = yield* current.sessions.create({ location: current.location, faculty: "local" })
          const policy = yield* current.policies.resolve(session)
          const turn = yield* Effect.acquireRelease(Scope.make(), (scope) => Scope.close(scope, Exit.void))
          const capabilities = yield* mcp.materialize(policy).pipe(Scope.provide(turn))
          const catalog = yield* registry.materialize([], capabilities.tools)
          expect(
            (yield* catalog.settle({
              sessionID: session.id,
              ...toolIdentity,
              call: { type: "tool-call", name: "local_inspect", id: "local", input: {} },
            })).result,
          ).toEqual({ type: "text", value: `${path.join(current.location.directory, "local")}\nshared environment` })
          const pid = Number(yield* fs.readFileString(path.join(current.location.directory, "pid")))
          expect(pid).toBeGreaterThan(0)
          yield* Scope.close(turn, Exit.void)
          expect(() => process.kill(pid, 0)).not.toThrow()
          return pid
        }).pipe(Effect.provideContext(context))
        yield* Scope.close(owner, Exit.void)
        expect(
          yield* Effect.try({ try: () => process.kill(pid, 0), catch: (error) => error }).pipe(Effect.flip),
        ).toMatchObject({ code: "ESRCH" })
      }),
  )
})

lifecycle.live(
  "concurrent project locations share a fixed-cwd MCP process while trace archives stay separate",
  () =>
    Effect.gen(function* () {
      const tmp = yield* Effect.acquireRelease(
        Effect.promise(() => tmpdir()),
        (dir) => Effect.promise(() => dir[Symbol.asyncDispose]()),
      )
      const home = path.join(tmp.path, "host")
      const locations = ["alpha", "beta"].map((name) =>
        Location.Ref.make({
          directory: AbsolutePath.make(path.join(tmp.path, name)),
        }),
      )
      yield* Effect.promise(async () => {
        await Bun.write(
          path.join(home, "polymath.jsonc"),
          JSON.stringify({
            mcp: {
              stdio: {
                type: "local",
                command: [process.execPath, path.join(import.meta.dir, "fixtures", "mcp", "server.ts")],
                cwd: home,
                environment: { MCP_PID_FILE: path.join(home, "pid"), MCP_RETURN_PID: "1" },
              },
            },
            faculty: { shared: { mcp: { stdio: true } } },
          }),
        )
        await Promise.all(
          locations.map((ref, index) =>
            Bun.write(
              path.join(ref.directory, ".phaseagent", "project.json"),
              JSON.stringify({ project_id: `proj_case_${index}` }),
            ),
          ),
        )
      })
      const run = Effect.gen(function* () {
        const map = yield* LocationServiceMap.Service
        const sessions = yield* SessionV2.Service
        const events = yield* EventV2.Service
        const two = yield* Effect.forEach(
          locations,
          (ref) =>
            Effect.gen(function* () {
              const policy = yield* SessionPolicy.Service
              const mcp = yield* MCP.Service
              const registry = yield* ToolRegistry.Service
              const session = yield* sessions.create({ location: ref, faculty: "shared" })
              const capability = yield* mcp.materialize(yield* policy.resolve(session))
              const catalog = yield* registry.materialize([], capability.tools)
              const child = yield* catalog.settle({
                sessionID: session.id,
                ...toolIdentity,
                call: { type: "tool-call", name: "stdio_inspect", id: "pid", input: {} },
              })
              const root = path.join(ref.directory, ".phaseagent", "traces", session.id)
              return { ref, session, child: child.result, root }
            }).pipe(Effect.provide(map.get(ref))),
          { concurrency: "unbounded" },
        )

        expect(two[0].child).toEqual(two[1].child)
        expect(two[0].child).toMatchObject({ type: "text", value: expect.stringMatching(/^\d+$/) })
        const publish = (entry: (typeof two)[number]) =>
          Effect.gen(function* () {
            const assistantMessageID = SessionMessage.ID.make(`msg_trace_${entry.session.id}`)
            const base = {
              sessionID: entry.session.id,
              assistantMessageID,
              reasoningID: "part",
              timestamp: DateTime.makeUnsafe(1),
            }
            yield* events.publish(
              SessionEvent.Step.Started,
              {
                ...base,
                agent: "build",
                model: { providerID: ProviderV2.ID.make("fixture"), id: ModelV2.ID.make("reasoning") },
              },
              { location: entry.ref },
            )
            yield* events.publish(SessionEvent.Reasoning.Started, base, { location: entry.ref })
            const before = yield* Effect.promise(() => Bun.file(path.join(entry.root, "snapshot.json")).text())
            for (let i = 0; i < 64; i++) {
              yield* events.publish(SessionEvent.Reasoning.Delta, { ...base, delta: "x" }, { location: entry.ref })
            }
            expect(yield* Effect.promise(() => Bun.file(path.join(entry.root, "snapshot.json")).text())).toBe(before)
            yield* events.publish(
              SessionEvent.Reasoning.Ended,
              { ...base, text: "x".repeat(64) },
              { location: entry.ref },
            )
            yield* events.publish(
              SessionEvent.Reasoning.Delta,
              { ...base, reasoningID: "interrupted_part", delta: "half-thought" },
              { location: entry.ref },
            )
            yield* events.publish(
              SessionEvent.Step.Failed,
              {
                ...base,
                error: { type: "unknown", message: "test step boundary" },
              },
              { location: entry.ref },
            )
            const snapshot = yield* Effect.promise(() => Bun.file(path.join(entry.root, "snapshot.json")).json())
            expect(snapshot.reasoning).toEqual([
              expect.objectContaining({ sessionID: entry.session.id, text: "x".repeat(64) }),
              expect.objectContaining({ sessionID: entry.session.id, text: "half-thought" }),
            ])
            const log = yield* Effect.promise(() => Bun.file(path.join(entry.root, "events.jsonl")).text())
            const rows = log
              .trim()
              .split("\n")
              .map((line) => JSON.parse(line))
            expect(rows.filter((row) => row.type === SessionEvent.Reasoning.Delta.type)).toHaveLength(0)
            expect(rows.filter((row) => row.type === SessionEvent.Reasoning.Ended.type)).toHaveLength(1)
            expect(rows.filter((row) => row.type === "session.next.reasoning.partial")).toEqual([
              expect.objectContaining({
                sessionID: entry.session.id,
                data: expect.objectContaining({ reasoningID: "interrupted_part", text: "half-thought", partial: true }),
              }),
            ])
            expect(new Set(rows.map((row) => row.sessionID))).toEqual(new Set([entry.session.id]))
          })
        yield* Effect.forEach(two, publish, { concurrency: "unbounded" })
        for (const first of two) {
          for (const second of two.filter((entry) => entry !== first)) {
            const foreign = path.join(first.ref.directory, ".phaseagent", "traces", second.session.id, "snapshot.json")
            expect(yield* Effect.promise(() => Bun.file(foreign).exists())).toBe(false)
          }
        }
      })
      yield* run.pipe(
        Effect.provide(
          AppNodeBuilder.build(LayerNode.group([SessionV2.node, EventV2.node, LocationServiceMap.node]), [
            [SessionExecution.node, SessionExecution.noopLayer],
            [
              Global.node,
              Global.layerWith({
                config: home,
                data: path.join(home, "data"),
                cache: path.join(home, "cache"),
              }),
            ],
          ]),
        ),
      )
    }),
  { timeout: 15000 },
)
