import { expect, test } from "bun:test"
import { DateTime, Effect, Layer, Schema, Stream } from "effect"
import { LLM, LLMEvent, Message, Model, type LLMRequest } from "@polymath-ai/llm"
import { route } from "@polymath-ai/llm/protocols/openai-chat"
import { Config } from "@polymath-ai/core/config"
import { ConfigCompaction } from "@polymath-ai/core/config/compaction"
import { Database } from "@polymath-ai/core/database/database"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { EventV2 } from "@polymath-ai/core/event"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { ProjectV2 } from "@polymath-ai/core/project"
import { ModelV2 } from "@polymath-ai/core/model"
import { ProviderV2 } from "@polymath-ai/core/provider"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionEvent } from "@polymath-ai/core/session/event"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { SessionHistory } from "@polymath-ai/core/session/history"
import { SessionMessage } from "@polymath-ai/core/session/message"
import { SessionCompaction } from "@polymath-ai/core/session/compaction"
import { toLLMMessages } from "@polymath-ai/core/session/runner/to-llm-message"
import { CompactionRequests } from "@polymath-ai/core/session/compaction-requests"
import { Prompt } from "@polymath-ai/core/session/prompt"
import { testEffect } from "./lib/effect"

test("compaction prompt preserves detailed work state and relevant files", () => {
  const prompt = SessionCompaction.buildPrompt({ context: ["conversation history"] })

  expect(prompt).toStartWith(
    "Here is the conversation so far:\n\n<conversation>\nconversation history\n</conversation>",
  )
  expect(prompt.indexOf("</conversation>")).toBeLessThan(prompt.indexOf("Create a new anchored summary"))
  expect(prompt).toContain("conversation history in the <conversation> tags above")
  expect(prompt).toContain("## Work State\n### Completed")
  expect(prompt).toContain("### Active")
  expect(prompt).toContain("### Blocked")
  expect(prompt).toContain("## Relevant Files")
})

test("compaction prompt gives update instructions for a prior summary", () => {
  const prompt = SessionCompaction.buildPrompt({
    context: ["new conversation"],
    previousSummary: "existing summary",
  })

  expect(prompt.indexOf("<conversation>")).toBeLessThan(prompt.indexOf("<prior-summary>"))
  expect(prompt.indexOf("</prior-summary>")).toBeLessThan(prompt.indexOf("The <prior-summary> summarizes"))
  expect(prompt).toContain(
    "Carry forward objectives, constraints, user directives, decisions, and parallel workstreams from the <prior-summary>",
  )
  expect(prompt).toContain('Move completed work from "Active" to "Completed".')
  expect(prompt).toContain('Update "Objective" and "Next Move" to reflect the current work state.')
})

test("compaction describes tool media without embedding base64", () => {
  const base64 = "iVBORw0KGgoAAAANSUhEUgAAAAEAAAAB"
  const serialized = SessionCompaction.serializeToolContent([
    { type: "text", text: "Image read successfully" },
    {
      type: "file",
      uri: `data:image/png;base64,${base64}`,
      mime: "image/png",
      name: "pixel.png",
    },
  ])

  expect(serialized).toBe("Image read successfully\n[Attached image/png: pixel.png]")
  expect(serialized).not.toContain(base64)
})

test("handoff summary receives structured-only capability and file results", () => {
  const message = Schema.decodeUnknownSync(SessionMessage.Assistant)({
    id: "msg_structured_handoff",
    type: "assistant",
    agent: "build",
    model: { providerID: "test", id: "test" },
    time: { created: 0 },
    content: [
      {
        type: "tool",
        id: "catalog",
        name: "faculty_list",
        time: { created: 0 },
        state: {
          status: "completed",
          input: {},
          content: [],
          structured: {
            active: "research-coordinator",
            count: 2,
            names: ["protein-research", "condensate-research"],
            faculties: [{ name: "protein-research" }, { name: "condensate-research" }],
          },
        },
      },
      {
        type: "tool",
        id: "file",
        name: "read",
        time: { created: 0 },
        state: {
          status: "completed",
          input: { path: "research_plan.json" },
          content: [],
          structured: { content: "T1 is ready; return to coordinator after candidate mapping." },
        },
      },
    ],
  })
  const handoff = SessionCompaction.prepareHandoff({
    entries: [{ seq: 1, message }],
    config: [],
    policy: "summarize",
    target: { from: "research-coordinator", to: "protein-research" },
  })
  expect(handoff.prompt).toContain('"names":["protein-research","condensate-research"]')
  expect(handoff.prompt).toContain("T1 is ready; return to coordinator after candidate mapping.")
})

const it = testEffect(
  AppNodeBuilder.build(LayerNode.group([SessionV2.node, EventV2.node, Database.node]), [
    [SessionExecution.node, SessionExecution.noopLayer],
    [
      ProjectV2.node,
      Layer.mock(ProjectV2.Service, {
        resolve: (directory) => Effect.succeed({ id: ProjectV2.ID.global, directory }),
      }),
    ],
  ]),
)

const model = Model.make({
  id: "compaction-test",
  provider: "test",
  route: route.with({ limits: { context: 10_000, output: 1_000 } }),
})

const completeSummary = `## Objective
- Find FUS partners.
## Work State
### Completed
- Calibration draws saved to calibration.json.
### Active
- Pair mechanisms remain partial; job job_42 is running.
### Blocked
- (none)
## Next Move
1. Read job_42 status and resume from calibration.json; do not restart completed draws.
## Important Details
- Preserve partial versus complete coverage.
## Relevant Files
- calibration.json: persisted draws.`

const setupCompactionWith = (responses = [{ text: completeSummary, reason: "stop" as const }]) =>
  Effect.gen(function* () {
    const sessions = yield* SessionV2.Service
    const events = yield* EventV2.Service
    const db = (yield* Database.Service).db
    const session = yield* sessions.create({ location: { directory: AbsolutePath.make("/project") } })
    const requests: LLMRequest[] = []
    const compaction = SessionCompaction.make({
      events,
      config: [
        new Config.Document({
          type: "document",
          info: new Config.Info({
            compaction: new ConfigCompaction.Info({ buffer: 9_500, keep: new ConfigCompaction.Keep({ tokens: 0 }) }),
          }),
        }),
      ],
      llm: {
        stream: (request) => {
          requests.push(request)
          const response = responses[Math.min(requests.length - 1, responses.length - 1)]!
          return Stream.make(
            LLMEvent.textDelta({ id: "summary", text: response.text }),
            LLMEvent.finish({ reason: response.reason, usage: { outputTokens: 200 } }),
          )
        },
      },
    })
    const host = (text: string) =>
      events.publish(SessionEvent.ContextUpdated, {
        sessionID: session.id,
        messageID: SessionMessage.ID.create(),
        source: "host",
        text,
        timestamp: DateTime.makeUnsafe(0),
      })
    const synthetic = (text: string) =>
      events.publish(SessionEvent.Synthetic, {
        sessionID: session.id,
        messageID: SessionMessage.ID.create(),
        text,
        timestamp: DateTime.makeUnsafe(0),
      })
    const assistant = Effect.gen(function* () {
      const assistantMessageID = SessionMessage.ID.create()
      yield* events.publish(SessionEvent.Step.Started, {
        sessionID: session.id,
        assistantMessageID,
        agent: "build",
        model: { providerID: ProviderV2.ID.make(model.provider), id: ModelV2.ID.make(model.id) },
        timestamp: DateTime.makeUnsafe(0),
      })
      yield* events.publish(SessionEvent.Step.Ended, {
        sessionID: session.id,
        assistantMessageID,
        finish: "stop",
        cost: 0,
        tokens: { input: 0, output: 0, reasoning: 0, cache: { read: 0, write: 0 } },
        timestamp: DateTime.makeUnsafe(1),
      })
    })
    const input = Effect.gen(function* () {
      const entries = yield* SessionHistory.entriesForRunner(db, session.id, -1)
      return {
        sessionID: session.id,
        entries,
        model,
        request: LLM.request({
          model,
          messages: toLLMMessages(
            entries.map((entry) => entry.message),
            model,
          ),
          tools: [],
        }),
      }
    })
    const user = (text: string) =>
      events.publish(SessionEvent.Prompted, {
        sessionID: session.id,
        messageID: SessionMessage.ID.create(),
        prompt: Prompt.make({ text }),
        delivery: "steer",
        timestamp: DateTime.makeUnsafe(0),
      })
    return { sessions, session, requests, compaction, host, synthetic, assistant, input, user }
  })

const setupCompaction = setupCompactionWith()

for (const method of ["compactIfNeeded", "compactAfterOverflow"] as const) {
  it.effect(`${method} preserves unconsumed host Systems and their suffix outside the durable boundary`, () =>
    Effect.gen(function* () {
      const current = yield* setupCompaction
      yield* current.synthetic("Earlier conversation. ".repeat(200))
      yield* current.host("Consumed host instruction")
      yield* current.assistant
      const pending = yield* current.host("First pending host correction")
      yield* current.synthetic("Work admitted after the correction")
      yield* current.host("Second pending host correction")

      expect(yield* current.compaction[method](yield* current.input)).toBe(true)
      expect(current.requests).toHaveLength(1)
      const summaryInput = JSON.stringify(current.requests[0]?.messages)
      expect(summaryInput).toContain("Consumed host instruction")
      expect(summaryInput).not.toContain("pending host correction")
      expect(summaryInput).not.toContain("Work admitted after the correction")

      const context = yield* current.sessions.context(current.session.id)
      expect(context.map((message) => message.type)).toEqual(["compaction", "system", "synthetic", "system"])
      expect(context[0]).toMatchObject({ boundarySeq: pending.durable!.seq - 1 })
      expect(context.filter((message) => message.type === "system").map((message) => message.text)).toEqual([
        "First pending host correction",
        "Second pending host correction",
      ])
      const messages = toLLMMessages(context, model)
      expect(messages.filter((message) => message.role === "system")).toEqual([
        Message.system("First pending host correction"),
        Message.system("Second pending host correction"),
      ])
      // A preserved tail must not cause endless compaction of its existing checkpoint.
      expect(yield* current.compaction[method](yield* current.input)).toBe(false)
      expect(current.requests).toHaveLength(1)
    }),
  )
}

it.effect("compacts host feedback normally after a later assistant response", () =>
  Effect.gen(function* () {
    const current = yield* setupCompaction
    yield* current.synthetic("Earlier conversation. ".repeat(200))
    yield* current.host("Already answered host correction")
    yield* current.assistant

    expect(yield* current.compaction.compactAfterOverflow(yield* current.input)).toBe(true)
    expect(JSON.stringify(current.requests[0]?.messages)).toContain("Already answered host correction")
    expect(yield* current.sessions.context(current.session.id)).toMatchObject([{ type: "compaction" }])
    const context = yield* current.sessions.context(current.session.id)
    expect(context).toHaveLength(1)
    expect(context[0]).not.toHaveProperty("boundarySeq")
  }),
)

it.effect("declines compaction when only an unconsumed host suffix remains", () =>
  Effect.gen(function* () {
    const current = yield* setupCompaction
    yield* current.host("New host correction")
    yield* current.synthetic("Pending material after host correction. ".repeat(200))

    expect(yield* current.compaction.compactIfNeeded(yield* current.input)).toBe(false)
    expect(yield* current.compaction.compactAfterOverflow(yield* current.input)).toBe(false)
    expect(current.requests).toEqual([])
    expect((yield* current.sessions.context(current.session.id)).map((message) => message.type)).toEqual([
      "system",
      "synthetic",
    ])
  }),
)

test("summary validation rejects missing work state and next action", () => {
  expect(SessionCompaction.summaryProblems(completeSummary)).toEqual([])
  expect(SessionCompaction.summaryProblems("## Objective\n- FUS\n## Important Details\n- 42 53 64")).toContain(
    "missing:## Next Move",
  )
  expect(
    SessionCompaction.summaryProblems(completeSummary.replace("- calibration.json: persisted draws.", "")),
  ).toContain("empty:## Relevant Files")
  expect(SessionCompaction.summaryProblems(completeSummary.replace("## Work State", "## Work State WRONG"))).toContain(
    "missing:## Work State",
  )
  expect(SessionCompaction.summaryProblems(completeSummary.replaceAll("\n- ", "\n\n- "))).toEqual([])
})

it.effect("repairs an incomplete summary before replacing durable memory", () =>
  Effect.gen(function* () {
    const current = yield* setupCompactionWith([
      { text: "## Objective\n- FUS", reason: "stop" },
      { text: completeSummary, reason: "stop" },
    ])
    yield* current.synthetic("Earlier conversation. ".repeat(200))
    yield* current.assistant
    expect(yield* current.compaction.compactAfterOverflow(yield* current.input)).toBe(true)
    expect(current.requests).toHaveLength(2)
    const context = yield* current.sessions.context(current.session.id)
    expect(context[0]).toMatchObject({ type: "compaction", summary: completeSummary })
  }),
)

it.effect("two invalid summaries preserve existing memory without retrying indefinitely", () =>
  Effect.gen(function* () {
    const current = yield* setupCompactionWith([{ text: completeSummary, reason: "stop" }])
    yield* current.synthetic("Earlier conversation. ".repeat(200))
    yield* current.assistant
    expect(yield* current.compaction.compactAfterOverflow(yield* current.input)).toBe(true)
    const before = yield* current.sessions.context(current.session.id)
    yield* current.synthetic("New pending analysis. ".repeat(200))
    // Even all headings do not make an output-budget truncation acceptable.
    let attempts = 0
    const truncated = SessionCompaction.make({
      events: yield* EventV2.Service,
      config: [],
      llm: {
        stream: () => {
          attempts++
          return Stream.make(
            LLMEvent.textDelta({ id: "bad", text: completeSummary }),
            LLMEvent.finish({ reason: "length" }),
          )
        },
      },
    })
    expect(yield* truncated.compactAfterOverflow(yield* current.input)).toBe(false)
    expect(attempts).toBe(2)
    const after = yield* current.sessions.context(current.session.id)
    expect(after[0]).toEqual(before[0])
    expect(after.some((message) => message.type === "synthetic")).toBe(true)
  }),
)

it.effect("original requirements and later scope changes survive two summaries that omit them", () =>
  Effect.gen(function* () {
    const current = yield* setupCompaction
    const original =
      "Compare region-pair chemistry and whole-protein predictions. Keep both analyses pending until performed."
    const update = "Cancel new whole-protein predictions; finish the region-pair analysis using the existing sequences."
    yield* current.user(original)
    yield* current.synthetic("Intermediate tool work. ".repeat(200))
    yield* current.assistant
    expect(yield* current.compaction.compactAfterOverflow(yield* current.input)).toBe(true)
    const first = (yield* current.sessions.context(current.session.id))[0]
    if (first.type !== "compaction") throw new Error("Expected checkpoint")
    expect(first.summary).not.toContain("region-pair")
    expect(CompactionRequests.read(first).map((request) => request.text)).toEqual([original])

    yield* current.user(update)
    yield* current.synthetic("Further tool work. ".repeat(200))
    yield* current.assistant
    expect(yield* current.compaction.compactAfterOverflow(yield* current.input)).toBe(true)
    const context = yield* current.sessions.context(current.session.id)
    const next = context[0]
    if (next.type !== "compaction") throw new Error("Expected checkpoint")
    expect(CompactionRequests.read(next).map((request) => request.text)).toEqual([original, update])
    const resumed = JSON.stringify(toLLMMessages(context, model))
    expect(resumed).toContain(original)
    expect(resumed).toContain(update)
    expect(resumed.indexOf(original)).toBeLessThan(resumed.indexOf(update))
  }),
)

const toolMessage = (output: string) =>
  Schema.decodeUnknownSync(SessionMessage.Assistant)({
    id: "msg_large_tool",
    type: "assistant",
    agent: "build",
    model: { providerID: "test", id: "test" },
    time: { created: 0 },
    content: [
      {
        type: "tool",
        id: "read",
        name: "read",
        time: { created: 0 },
        state: {
          status: "completed",
          input: { path: "results.tsv" },
          structured: {},
          content: [{ type: "text", text: output }],
        },
      },
    ],
  })

it.effect("sends a complete long tool result to the summary when it fits", () =>
  Effect.gen(function* () {
    const current = yield* setupCompaction
    const output = `FIRST_ROW\n${"row,value\n".repeat(600)}LAST_ROW_WITH_REQUIRED_COORDINATES`
    const input = yield* current.input
    expect(
      yield* current.compaction.compactAfterOverflow({
        ...input,
        entries: [{ seq: 1, message: toolMessage(output) }],
      }),
    ).toBe(true)
    expect(JSON.stringify(current.requests[0].messages)).toContain(JSON.stringify(output).slice(1, -1))
  }),
)

it.effect("shortens oversized tool results from both ends while keeping the user brief intact", () =>
  Effect.gen(function* () {
    const current = yield* setupCompaction
    const brief = "Measure the full set of pairs and record missing units as pending."
    yield* current.user(brief)
    const input = yield* current.input
    const output = `FIRST_ROW\n${"row,value\n".repeat(15_000)}LAST_ROW_WITH_REQUIRED_COORDINATES`
    expect(
      yield* current.compaction.compactAfterOverflow({
        ...input,
        entries: [...input.entries, { seq: 100, message: toolMessage(output) }],
      }),
    ).toBe(true)
    const sent = JSON.stringify(current.requests[0].messages)
    expect(sent).toContain(brief)
    expect(sent).toContain("FIRST_ROW")
    expect(sent).toContain("LAST_ROW_WITH_REQUIRED_COORDINATES")
    expect(sent.length).toBeLessThan(output.length)
  }),
)

it.effect("allows a large-context model more than the old 4K summary budget", () =>
  Effect.gen(function* () {
    const current = yield* setupCompaction
    yield* current.synthetic("Earlier conversation. ".repeat(200))
    yield* current.assistant
    const input = yield* current.input
    const large = Model.make({
      id: "large",
      provider: "test",
      route: route.with({ limits: { context: 1_000_000, output: 393_216 } }),
    })
    expect(
      yield* current.compaction.compactAfterOverflow({
        ...input,
        model: large,
        request: LLM.request({ model: large, messages: [], tools: [] }),
      }),
    ).toBe(true)
    expect(current.requests[0].generation?.maxTokens).toBeGreaterThan(4096)
    expect(current.requests[0].generation?.maxTokens).toBeLessThanOrEqual(393_216)
  }),
)
