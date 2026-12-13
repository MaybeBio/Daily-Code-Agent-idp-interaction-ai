import path from "path"
import { describe, expect } from "bun:test"
import { Context, Effect, Layer, Schema } from "effect"
import { OpenAIChat } from "@polymath-ai/llm/protocols/openai-chat"
import { AgentV2 } from "@polymath-ai/core/agent"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Global } from "@polymath-ai/core/global"
import { Location } from "@polymath-ai/core/location"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { Prompt } from "@polymath-ai/core/session/prompt"
import { SessionRunner } from "@polymath-ai/core/session/runner"
import { SessionRunnerLLM } from "@polymath-ai/core/session/runner/llm"
import { SessionRunnerModel } from "@polymath-ai/core/session/runner/model"
import { SkillV2 } from "@polymath-ai/core/skill"
import { Snapshot } from "@polymath-ai/core/snapshot"
import { SkillTool } from "@polymath-ai/core/tool/skill"
import { FacultySwitchTool } from "@polymath-ai/core/tool/faculty-switch"
import { location } from "./fixture/location"
import { tmpdir } from "./fixture/tmpdir"
import { testEffect } from "./lib/effect"

class Fixture extends Context.Service<
  Fixture,
  {
    readonly requests: Array<{ sessionID: string; body: OpenAIChat.OpenAIChatBody }>
    readonly state: { available: boolean; instructions: string; arrivals: number }
    readonly mcp: Array<string>
  }
>()("test/FacultyRunner") {}

const nodes = LayerNode.group([
  AgentV2.node,
  Location.node,
  SessionV2.node,
  SessionRunnerLLM.node,
  SkillV2.node,
  SkillTool.node,
  FacultySwitchTool.node,
])

const it = testEffect(
  Layer.unwrap(
    Effect.gen(function* () {
      const tmp = yield* Effect.acquireRelease(
        Effect.promise(() => tmpdir()),
        (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
      )
      const requests: Array<{ sessionID: string; body: OpenAIChat.OpenAIChatBody }> = []
      const state = { available: true, instructions: "Check the original evidence", arrivals: 0 }
      const mcp: Array<string> = []
      const gate = Promise.withResolvers<void>()
      const server = yield* Effect.acquireRelease(
        Effect.sync(() =>
          Bun.serve({
            hostname: "127.0.0.1",
            port: 0,
            async fetch(request) {
              if (new URL(request.url).pathname === "/mcp") {
                if (request.method !== "POST") return new Response(null, { status: 405 })
                const rpc = Schema.decodeUnknownSync(
                  Schema.Struct({
                    id: Schema.optional(Schema.Number),
                    method: Schema.String,
                  }),
                )(await request.json())
                mcp.push(rpc.method)
                if (rpc.id === undefined) return new Response(null, { status: 202 })
                const result =
                  rpc.method === "initialize"
                    ? {
                        protocolVersion: "2025-11-25",
                        capabilities: { tools: {} },
                        serverInfo: { name: "papers", version: "1" },
                        instructions: "Query the paper index",
                      }
                    : rpc.method === "tools/list"
                      ? {
                          tools: [
                            {
                              name: "echo",
                              description: "Query papers",
                              inputSchema: {
                                type: "object",
                                properties: { text: { type: "string" } },
                                required: ["text"],
                                additionalProperties: false,
                              },
                            },
                          ],
                        }
                      : { content: [{ type: "text", text: "MCP BODY" }] }
                return Response.json({ jsonrpc: "2.0", id: rpc.id, result })
              }
              if (new URL(request.url).pathname === "/rules")
                return new Response(state.instructions, { status: state.available ? 200 : 503 })
              if (new URL(request.url).pathname !== "/v1/chat/completions")
                return new Response("Not found", { status: 404 })
              const body = Schema.decodeUnknownSync(Schema.Struct(OpenAIChat.bodyFields))(await request.json())
              requests.push({ sessionID: request.headers.get("x-session-affinity") ?? "", body })
              const first = !body.messages.some((message) => message.role === "tool")
              if (first && body.messages.some((message) => message.role === "user" && message.content === "parallel")) {
                state.arrivals++
                if (state.arrivals === 2) gate.resolve()
                await gate.promise
              }
              const switching = body.messages.some(
                (message) => message.role === "user" && message.content === "switch faculty",
              )
              const tool = body.model === "review" ? "audit" : "secret"
              const delta = first
                ? {
                    tool_calls: [
                      {
                        index: 0,
                        id: "load-skill",
                        type: "function",
                        function: {
                          name: switching ? "faculty_switch" : body.model === "connector" ? "papers_echo" : "skill",
                          arguments: JSON.stringify(
                            switching
                              ? { faculty: "research", reason: "Start analysis" }
                              : body.model === "connector"
                                ? { text: "papers" }
                                : { name: tool },
                          ),
                        },
                      },
                    ],
                  }
                : { content: "Finished" }
              return new Response(
                [
                  `data: ${JSON.stringify({ choices: [{ delta, finish_reason: null }] })}\n\n`,
                  `data: ${JSON.stringify({ choices: [{ delta: {}, finish_reason: first ? "tool_calls" : "stop" }] })}\n\n`,
                  "data: [DONE]\n\n",
                ].join(""),
                { headers: { "content-type": "text/event-stream" } },
              )
            },
          }),
        ),
        (server) => Effect.sync(() => server.stop(true)),
      )
      yield* Effect.promise(async () => {
        await Bun.write(
          path.join(tmp.path, "polymath.jsonc"),
          JSON.stringify({
            default_faculty: "review",
            mcp: { papers: { type: "remote", url: new URL("mcp", server.url).href, oauth: false } },
            faculty: {
              review: {
                context: "carry",
                prompt: "Review policy",
                model: "fixture/review",
                skills: ["audit"],
                mcp: {},
                instructions: [new URL("rules", server.url).href],
              },
              research: {
                context: "carry",
                base: "replace",
                prompt: "Research policy",
                model: "fixture/research",
                skills: [],
                mcp: {},
              },
              connector: {
                context: "carry",
                prompt: "Use the paper index",
                model: "fixture/connector",
                skills: [],
                mcp: { papers: true },
              },
            },
          }),
        )
        await Bun.write(
          path.join(tmp.path, "skills", "audit.md"),
          "---\nname: audit\ndescription: Audit workflow\n---\nAUDIT BODY",
        )
        await Bun.write(
          path.join(tmp.path, "skills", "secret.md"),
          "---\nname: secret\ndescription: Secret workflow\n---\nSECRET BODY",
        )
      })
      return Layer.merge(
        Layer.succeed(Fixture, { requests, state, mcp }),
        AppNodeBuilder.build(nodes, [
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
                  .with({ endpoint: { baseURL: new URL("v1", server.url).href } })
                  .model({ id: session.model?.id ?? "fixture" }),
              ),
            ),
          ],
        ]),
      )
    }),
  ),
)

const setup = Effect.gen(function* () {
  const agents = yield* AgentV2.Service
  yield* agents.transform((draft) =>
    draft.update(AgentV2.defaultID, (agent) => {
      agent.system = "Agent baseline"
      agent.permissions = [{ action: "*", resource: "*", effect: "allow" }]
    }),
  )
  const current = yield* Location.Service
  const skills = yield* SkillV2.Service
  yield* skills.transform((draft) =>
    draft.source({ type: "directory", path: AbsolutePath.make(path.join(current.directory, "skills")) }),
  )
  return current
})

describe("Faculty native HTTP runner", () => {
  it.live("continues after a native switch tool and applies the target Faculty at the next safe boundary", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const sessions = yield* SessionV2.Service
      const runner = yield* SessionRunner.Service
      const fixture = yield* Fixture
      const session = yield* sessions.create({ location: current, faculty: "review" })
      yield* sessions.prompt({ sessionID: session.id, prompt: { text: "switch faculty" }, resume: false })
      yield* runner.run({ sessionID: session.id, force: true })
      expect(fixture.requests.map((request) => request.body.model)).toEqual(["review", "research"])
      expect(JSON.stringify(fixture.requests[1]?.body)).toContain("Research policy")
      expect(
        fixture.requests[1]?.body.tools?.some((tool) => tool.type === "function" && tool.function.name === "skill"),
      ).toBe(false)
      expect((yield* sessions.get(session.id)).faculty).toBe("research")
      const messages = yield* sessions.messages({ sessionID: session.id })
      expect(
        messages.some(
          (message) =>
            message.type === "assistant" &&
            message.content.some(
              (part) => part.type === "tool" && part.name === "faculty_switch" && part.state.status === "completed",
            ),
        ),
      ).toBe(true)
      expect(messages.filter((message) => message.type === "user")).toHaveLength(2)
    }),
  )

  it.live("executes a canonical MCP call through real provider and MCP HTTP transports", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const sessions = yield* SessionV2.Service
      const runner = yield* SessionRunner.Service
      const fixture = yield* Fixture
      const session = yield* sessions.create({ location: current, faculty: "connector" })
      yield* sessions.prompt({ sessionID: session.id, prompt: Prompt.make({ text: "query" }), resume: false })
      yield* runner.run({ sessionID: session.id, force: true })
      expect(fixture.requests).toHaveLength(2)
      expect(fixture.requests[0]?.body.tools?.map((tool) => tool.function.name)).toEqual([
        "faculty_switch",
        "papers_echo",
      ])
      expect(JSON.stringify(fixture.requests[0]?.body.messages)).toContain("Query the paper index")
      expect(JSON.stringify(fixture.requests[1]?.body.messages)).toContain("MCP BODY")
      expect(fixture.mcp.filter((method) => method === "initialize")).toHaveLength(1)
      expect(fixture.mcp.filter((method) => method === "tools/call")).toHaveLength(1)
      expect((yield* sessions.context(session.id))[1]).toMatchObject({
        type: "assistant",
        content: [{ type: "tool", name: "papers_echo", state: { status: "completed" } }],
      })
    }),
  )

  it.live("isolates simultaneous Sessions through real provider streams and canonical Skill settlement", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const sessions = yield* SessionV2.Service
      const runner = yield* SessionRunner.Service
      const fixture = yield* Fixture
      const review = yield* sessions.create({
        location: current,
        permissions: [{ action: "*", resource: "*", effect: "allow" }],
      })
      const research = yield* sessions.create({
        location: current,
        faculty: "research",
        permissions: [{ action: "*", resource: "*", effect: "allow" }],
      })
      yield* Effect.forEach([review, research], (session) =>
        sessions.prompt({ sessionID: session.id, prompt: Prompt.make({ text: "parallel" }), resume: false }),
      )
      yield* Effect.all(
        [review, research].map((session) => runner.run({ sessionID: session.id, force: true })),
        { concurrency: "unbounded" },
      )
      expect(fixture.state.arrivals).toBe(2)
      expect(new Set(fixture.requests.slice(0, 2).map((request) => request.sessionID))).toEqual(
        new Set([review.id, research.id]),
      )
      const reviews = fixture.requests
        .filter((request) => request.sessionID === review.id)
        .map((request) => request.body)
      const researches = fixture.requests
        .filter((request) => request.sessionID === research.id)
        .map((request) => request.body)
      expect(reviews).toHaveLength(2)
      expect(researches).toHaveLength(2)
      expect(reviews[0]?.model).toBe("review")
      expect(reviews[0]?.tools?.map((tool) => tool.function.name)).toEqual(["skill", "faculty_switch"])
      expect(JSON.stringify(reviews[0]?.messages)).toContain("Audit workflow")
      expect(JSON.stringify(reviews[0]?.messages)).toContain("Agent baseline")
      expect(JSON.stringify(reviews[0]?.messages)).toContain("Check the original evidence")
      expect(JSON.stringify(reviews[0]?.messages)).not.toContain("Secret workflow")
      expect(JSON.stringify(reviews[1]?.messages)).toContain("AUDIT BODY")
      expect(researches[0]?.model).toBe("research")
      expect(researches[0]?.tools?.map((tool) => tool.function.name)).toEqual(["faculty_switch"])
      expect(JSON.stringify(researches[0]?.messages)).toContain("Research policy")
      expect(JSON.stringify(researches[0]?.messages)).not.toContain("Agent baseline")
      expect(JSON.stringify(researches[1]?.messages)).toContain("Unknown tool: skill")
      expect(JSON.stringify(researches)).not.toContain("SECRET BODY")
      const history = yield* sessions.context(review.id)
      expect(history).toHaveLength(3)
      expect(history[1]).toMatchObject({
        type: "assistant",
        content: [{ type: "tool", name: "skill", state: { status: "completed" } }],
      })
      expect((yield* sessions.get(review.id)).faculty).toBe("review")
      expect((yield* sessions.get(research.id)).faculty).toBe("research")
    }),
  )

  it.live(
    "blocks unavailable initial HTTP instructions, retains admitted instructions during outages and clears the Faculty baseline",
    () =>
      Effect.gen(function* () {
        const current = yield* setup
        const sessions = yield* SessionV2.Service
        const runner = yield* SessionRunner.Service
        const fixture = yield* Fixture
        const session = yield* sessions.create({ location: current })
        const input = yield* sessions.prompt({
          sessionID: session.id,
          prompt: Prompt.make({ text: "ready" }),
          resume: false,
        })
        fixture.state.available = false
        expect(yield* runner.run({ sessionID: session.id, force: true }).pipe(Effect.flip)).toMatchObject({
          _tag: "SystemContext.InitializationBlocked",
          keys: ["core/faculty-instructions"],
        })
        expect(fixture.requests).toEqual([])
        expect(yield* sessions.context(session.id)).toEqual([])
        expect((yield* sessions.get(session.id)).faculty).toBeUndefined()
        fixture.state.available = true
        yield* runner.run({ sessionID: session.id, force: true })
        expect((yield* sessions.context(session.id))[0]?.id).toBe(input.id)
        fixture.state.available = false
        yield* sessions.prompt({ sessionID: session.id, prompt: Prompt.make({ text: "keep evidence" }), resume: false })
        yield* runner.run({ sessionID: session.id, force: true })
        expect(JSON.stringify(fixture.requests.at(-1)?.body.messages)).toContain("Check the original evidence")
        fixture.state.available = true
        fixture.state.instructions = "Use the updated evidence"
        yield* sessions.prompt({
          sessionID: session.id,
          prompt: Prompt.make({ text: "update evidence" }),
          resume: false,
        })
        yield* runner.run({ sessionID: session.id, force: true })
        expect(JSON.stringify(fixture.requests.at(-1)?.body.messages)).toContain("Use the updated evidence")
        yield* sessions.prompt({
          sessionID: session.id,
          prompt: Prompt.make({ text: "clear", faculty: null }),
          resume: false,
        })
        yield* runner.run({ sessionID: session.id, force: true })
        const system = fixture.requests.at(-1)?.body.messages.filter((message) => message.role === "system")
        expect(JSON.stringify(system)).not.toContain("Use the updated evidence")
        expect(JSON.stringify(system)).not.toContain("Check the original evidence")
        expect(JSON.stringify(system)).not.toContain("Active Faculty:")
        expect(JSON.stringify(fixture.requests.at(-1)?.body.messages)).toContain("keep evidence")
        expect((yield* sessions.get(session.id)).faculty).toBeNull()
      }),
  )
})
