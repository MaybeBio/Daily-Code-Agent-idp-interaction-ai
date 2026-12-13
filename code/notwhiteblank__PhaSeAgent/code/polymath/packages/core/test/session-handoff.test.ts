import path from "path"
import { describe, expect } from "bun:test"
import { asc, eq } from "drizzle-orm"
import { DateTime, Effect, Exit, Layer, Schema } from "effect"
import { Database } from "@polymath-ai/core/database/database"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { EventV2 } from "@polymath-ai/core/event"
import { EventTable } from "@polymath-ai/core/event/sql"
import { Location } from "@polymath-ai/core/location"
import { ModelV2 } from "@polymath-ai/core/model"
import { ProviderV2 } from "@polymath-ai/core/provider"
import { ProjectV2 } from "@polymath-ai/core/project"
import { ProjectTable } from "@polymath-ai/core/project/sql"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionEvent } from "@polymath-ai/core/session/event"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { SessionInput } from "@polymath-ai/core/session/input"
import { SessionHandoff } from "@polymath-ai/core/session/handoff"
import { SessionMessage } from "@polymath-ai/core/session/message"
import { SessionProjector } from "@polymath-ai/core/session/projector"
import { SessionTable } from "@polymath-ai/core/session/sql"
import { SessionStore } from "@polymath-ai/core/session/store"
import { tmpdir } from "./fixture/tmpdir"
import { testEffect } from "./lib/effect"

const location = Location.Ref.make({ directory: AbsolutePath.make("/project") })
const it = testEffect(
  AppNodeBuilder.build(
    LayerNode.group([SessionV2.node, SessionStore.node, SessionProjector.node, EventV2.node, Database.node]),
    [
      [
        ProjectV2.node,
        Layer.succeed(
          ProjectV2.Service,
          ProjectV2.Service.of({
            resolve: (directory) => Effect.succeed({ id: ProjectV2.ID.global, directory }),
            directories: () => Effect.succeed([]),
            commit: () => Effect.void,
          }),
        ),
      ],
      [SessionExecution.node, SessionExecution.noopLayer],
    ],
  ),
)

const setup = Effect.gen(function* () {
  const sessions = yield* SessionV2.Service
  const events = yield* EventV2.Service
  const db = (yield* Database.Service).db
  const session = yield* sessions.create({ location, faculty: "review" })
  const assistantMessageID = SessionMessage.ID.create()
  yield* events.publish(SessionEvent.Step.Started, {
    sessionID: session.id,
    assistantMessageID,
    agent: "build",
    model: { id: ModelV2.ID.make("model"), providerID: ProviderV2.ID.make("fixture") },
    timestamp: yield* DateTime.now,
  })
  yield* events.publish(SessionEvent.Text.Ended, {
    sessionID: session.id,
    assistantMessageID,
    textID: "evidence",
    text: "Old evidence",
    timestamp: yield* DateTime.now,
  })
  yield* events.publish(SessionEvent.Step.Ended, {
    sessionID: session.id,
    assistantMessageID,
    finish: "stop",
    cost: 0,
    tokens: { input: 0, output: 0, reasoning: 0, cache: { read: 0, write: 0 } },
    timestamp: yield* DateTime.now,
  })
  const input = yield* sessions.prompt({
    sessionID: session.id,
    prompt: { text: "New task", faculty: "research" },
    resume: false,
  })
  const state = SessionHandoff.State.make({
    id: SessionMessage.ID.create(),
    from: "review",
    to: "research",
    policy: "summarize",
    ceremony: true,
    boundarySeq: yield* EventV2.latestSequence(db, session.id),
    inputs: [input.id],
    environments: ["python"],
    time: yield* DateTime.now,
  })
  const row = () =>
    db
      .select()
      .from(SessionTable)
      .where(eq(SessionTable.id, session.id))
      .get()
      .pipe(
        Effect.orDie,
        Effect.map((row) => {
          if (!row) throw new Error("Session missing")
          return row
        }),
      )
  const pending = () =>
    row().pipe(
      Effect.map((row) =>
        row.faculty_handoff ? Schema.decodeUnknownSync(SessionHandoff.State)(row.faculty_handoff) : undefined,
      ),
    )
  return { sessions, events, db, session, input, state, row, pending }
})

describe("durable Faculty handoff projection", () => {
  it.effect("requires the captured target and pending inputs before starting a new boundary", () =>
    Effect.gen(function* () {
      const current = yield* setup
      for (const handoff of [
        { ...current.state, to: "other" },
        { ...current.state, from: "other" },
        { ...current.state, ceremony: false },
      ]) {
        expect(
          Exit.isFailure(
            yield* current.events
              .publish(SessionEvent.Handoff.Started, {
                sessionID: current.session.id,
                handoff,
                timestamp: current.state.time,
              })
              .pipe(Effect.exit),
          ),
        ).toBe(true)
      }
      yield* SessionInput.promote(current.db, current.events, current.session.id, [current.input])
      expect(
        Exit.isFailure(
          yield* current.events
            .publish(SessionEvent.Handoff.Started, {
              sessionID: current.session.id,
              handoff: current.state,
              timestamp: current.state.time,
            })
            .pipe(Effect.exit),
        ),
      ).toBe(true)
      expect(yield* current.pending()).toBeUndefined()
      expect((yield* current.row()).faculty_applied).toBe("review")
    }),
  )

  it.effect("persists pending/prepared failures and atomically completes without hiding promoted inputs", () =>
    Effect.gen(function* () {
      const current = yield* setup
      yield* current.events.publish(SessionEvent.Handoff.Started, {
        sessionID: current.session.id,
        handoff: current.state,
        timestamp: current.state.time,
      })
      expect((yield* current.sessions.get(current.session.id)).faculty).toBe("research")
      expect((yield* current.row()).faculty_applied).toBe("review")
      yield* SessionInput.promote(current.db, current.events, current.session.id, [current.input])
      const late = yield* current.sessions.prompt({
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
      yield* current.events.publish(SessionEvent.Handoff.Failed, {
        sessionID: current.session.id,
        handoffID: current.state.id,
        message: "Provider failed",
        timestamp: yield* DateTime.now,
      })
      expect(yield* current.pending()).toMatchObject({ error: "Provider failed" })
      expect(
        (yield* current.sessions.context(current.session.id)).some((message) => message.type === "compaction"),
      ).toBe(false)
      const prepared = { summary: "A handoff briefing", recent: "Retained tail", notePath: "/handoffs/stable.md" }
      yield* current.events.publish(SessionEvent.Handoff.Prepared, {
        sessionID: current.session.id,
        handoffID: current.state.id,
        prepared,
        timestamp: yield* DateTime.now,
      })
      expect((yield* current.pending())?.error).toBeUndefined()
      yield* current.events.publish(SessionEvent.Handoff.Failed, {
        sessionID: current.session.id,
        handoffID: current.state.id,
        message: "Note unavailable",
        timestamp: yield* DateTime.now,
      })
      expect((yield* current.pending())?.prepared).toEqual(prepared)
      yield* Effect.all(
        [
          SessionHandoff.complete(current.db, current.events, current.session.id, current.state.id),
          SessionHandoff.complete(current.db, current.events, current.session.id, current.state.id),
        ],
        { concurrency: "unbounded" },
      )
      yield* SessionHandoff.complete(current.db, current.events, current.session.id, current.state.id)
      expect(
        (yield* current.sessions.history({ sessionID: current.session.id, limit: 50 })).events.filter(
          (event) => event.type === "session.next.handoff.completed",
        ),
      ).toHaveLength(1)
      expect(yield* current.pending()).toBeUndefined()
      expect((yield* current.row()).faculty_applied).toBe("research")
      expect((yield* current.row()).faculty_completed_handoff).toBe(current.state.id)
      expect((yield* current.sessions.context(current.session.id)).map((message) => message.type)).toEqual([
        "compaction",
        "user",
      ])
      expect((yield* current.sessions.context(current.session.id))[1]).toMatchObject({ text: "New task" })
      expect(
        (yield* current.sessions.messages({ sessionID: current.session.id })).filter(
          (message) => message.type === "compaction",
        ),
      ).toHaveLength(1)
      expect((yield* SessionInput.find(current.db, late.id))?.promotedSeq).toBeUndefined()
      expect((yield* SessionInput.find(current.db, queued.id))?.promotedSeq).toBeUndefined()
    }),
  )

  it.effect("rejects premature completion, conflicting handoffs and isolate tails without losing pending state", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const state = SessionHandoff.State.make({ ...current.state, policy: "isolate" })
      yield* current.events.publish(SessionEvent.Handoff.Started, {
        sessionID: current.session.id,
        handoff: state,
        timestamp: state.time,
      })
      for (const invalid of [
        current.events
          .publish(SessionEvent.Handoff.Completed, {
            sessionID: current.session.id,
            handoffID: state.id,
            timestamp: yield* DateTime.now,
          })
          .pipe(Effect.asVoid),
        current.events
          .publish(SessionEvent.Handoff.Started, {
            sessionID: current.session.id,
            handoff: { ...state, id: SessionMessage.ID.create() },
            timestamp: state.time,
          })
          .pipe(Effect.asVoid),
        current.events
          .publish(SessionEvent.Handoff.Prepared, {
            sessionID: current.session.id,
            handoffID: state.id,
            prepared: { summary: "Briefing", recent: "Must not be retained", notePath: "/note" },
            timestamp: yield* DateTime.now,
          })
          .pipe(Effect.asVoid),
      ])
        expect(Exit.isFailure(yield* invalid.pipe(Effect.exit))).toBe(true)
      expect(yield* current.pending()).toEqual(state)
      yield* current.events.publish(SessionEvent.Handoff.Prepared, {
        sessionID: current.session.id,
        handoffID: state.id,
        prepared: { summary: "Briefing", recent: "", notePath: "/note" },
        timestamp: yield* DateTime.now,
      })
      yield* current.events.publish(SessionEvent.Handoff.Completed, {
        sessionID: current.session.id,
        handoffID: state.id,
        timestamp: yield* DateTime.now,
      })
      expect((yield* current.sessions.context(current.session.id))[0]).toMatchObject({
        type: "compaction",
        recent: "",
        boundarySeq: state.boundarySeq,
      })
    }),
  )

  it.effect("completes carry without a summary or compaction and rejects foreign input boundaries", () =>
    Effect.gen(function* () {
      const current = yield* setup
      const other = yield* current.sessions.create({ location, faculty: "review" })
      const foreign = yield* current.sessions.prompt({
        sessionID: other.id,
        prompt: { text: "Foreign" },
        resume: false,
      })
      expect(
        Exit.isFailure(
          yield* current.events
            .publish(SessionEvent.Handoff.Started, {
              sessionID: current.session.id,
              handoff: { ...current.state, inputs: [foreign.id] },
              timestamp: current.state.time,
            })
            .pipe(Effect.exit),
        ),
      ).toBe(true)
      expect(yield* current.pending()).toBeUndefined()
      yield* current.events.publish(SessionEvent.Handoff.Started, {
        sessionID: current.session.id,
        handoff: { ...current.state, policy: "carry", ceremony: false },
        timestamp: current.state.time,
      })
      yield* current.events.publish(SessionEvent.Handoff.Completed, {
        sessionID: current.session.id,
        handoffID: current.state.id,
        timestamp: yield* DateTime.now,
      })
      expect((yield* current.sessions.context(current.session.id)).map((message) => message.type)).toEqual([
        "assistant",
      ])
      expect((yield* current.row()).faculty_applied).toBe("research")
    }),
  )

  it.effect("replays a prepared handoff into a fresh database and completes it after reopening", () =>
    Effect.gen(function* () {
      const current = yield* setup
      yield* current.events.publish(SessionEvent.Handoff.Started, {
        sessionID: current.session.id,
        handoff: current.state,
        timestamp: current.state.time,
      })
      yield* SessionInput.promote(current.db, current.events, current.session.id, [current.input])
      const prepared = { summary: "Durable briefing", recent: "Tail", notePath: "/stable.md" }
      yield* current.events.publish(SessionEvent.Handoff.Prepared, {
        sessionID: current.session.id,
        handoffID: current.state.id,
        prepared,
        timestamp: yield* DateTime.now,
      })
      const serialized = (yield* current.db
        .select()
        .from(EventTable)
        .where(eq(EventTable.aggregate_id, current.session.id))
        .orderBy(asc(EventTable.seq))
        .all()
        .pipe(Effect.orDie)).map((event) => ({
        id: event.id,
        aggregateID: event.aggregate_id,
        seq: event.seq,
        type: event.type,
        data: event.data,
      }))
      const tmp = yield* Effect.acquireRelease(
        Effect.promise(() => tmpdir()),
        (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
      )
      const target = () =>
        AppNodeBuilder.build(LayerNode.group([Database.node, EventV2.node, SessionProjector.node, SessionStore.node]), [
          [Database.node, Database.layerFromPath(path.join(tmp.path, "handoff.sqlite"))],
        ]).pipe(Layer.fresh)
      yield* Effect.gen(function* () {
        const db = (yield* Database.Service).db
        const events = yield* EventV2.Service
        yield* db
          .insert(ProjectTable)
          .values({ id: ProjectV2.ID.global, worktree: location.directory, sandboxes: [] })
          .run()
          .pipe(Effect.orDie)
        yield* events.replayAll(serialized)
        yield* events.replayAll(serialized)
      }).pipe(Effect.provide(target()))
      yield* Effect.gen(function* () {
        const db = (yield* Database.Service).db
        const events = yield* EventV2.Service
        const store = yield* SessionStore.Service
        const row = yield* db
          .select()
          .from(SessionTable)
          .where(eq(SessionTable.id, current.session.id))
          .get()
          .pipe(Effect.orDie)
        expect(row?.faculty_handoff).toMatchObject({ prepared })
        expect(row?.faculty_applied).toBe("review")
        yield* events.publish(SessionEvent.Handoff.Completed, {
          sessionID: current.session.id,
          handoffID: current.state.id,
          timestamp: yield* DateTime.now,
        })
        expect((yield* store.context(current.session.id)).map((message) => message.type)).toEqual([
          "compaction",
          "user",
        ])
        expect((yield* store.context(current.session.id))[0]).toMatchObject({ summary: prepared.summary })
      }).pipe(Effect.provide(target()))
    }),
  )
})
