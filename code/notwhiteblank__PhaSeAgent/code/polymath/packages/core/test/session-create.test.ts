import { describe, expect } from "bun:test"
import path from "path"
import { DateTime, Effect, Exit, Layer, Schema, Stream } from "effect"
import { AgentV2 } from "@polymath-ai/core/agent"
import { asc, eq } from "drizzle-orm"
import { Database } from "@polymath-ai/core/database/database"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { EventV2 } from "@polymath-ai/core/event"
import { EventTable } from "@polymath-ai/core/event/sql"
import { Location } from "@polymath-ai/core/location"
import { ModelV2 } from "@polymath-ai/core/model"
import { ProjectV2 } from "@polymath-ai/core/project"
import { ProjectTable } from "@polymath-ai/core/project/sql"
import { ProviderV2 } from "@polymath-ai/core/provider"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionV1 } from "@polymath-ai/core/v1/session"
import { Prompt } from "@polymath-ai/core/session/prompt"
import { SessionProjector } from "@polymath-ai/core/session/projector"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { BackgroundJob } from "@polymath-ai/core/background-job"
import { SessionInput } from "@polymath-ai/core/session/input"
import { SessionMessage } from "@polymath-ai/core/session/message"
import { SessionHistory } from "@polymath-ai/core/session/history"
import { SessionEvent } from "@polymath-ai/core/session/event"
import { SessionMessageTable, SessionTable } from "@polymath-ai/core/session/sql"
import { SessionStore } from "@polymath-ai/core/session/store"
import { WorkspaceV2 } from "@polymath-ai/core/workspace"
import { testEffect } from "./lib/effect"
import { tmpdir } from "./fixture/tmpdir"

const projects = Layer.succeed(
  ProjectV2.Service,
  ProjectV2.Service.of({
    resolve: (directory) => Effect.succeed({ id: ProjectV2.ID.global, directory }),
    directories: () => Effect.succeed([]),
    commit: () => Effect.void,
  }),
)
const it = testEffect(
  AppNodeBuilder.build(
    LayerNode.group([
      Database.node,
      EventV2.node,
      SessionProjector.node,
      SessionStore.node,
      BackgroundJob.node,
      SessionV2.node,
    ]),
    [
      [ProjectV2.node, projects],
      [SessionExecution.node, SessionExecution.noopLayer],
    ],
  ),
)
const location = Location.Ref.make({ directory: AbsolutePath.make("/project") })
const id = SessionV2.ID.create()

describe("SessionV2.create", () => {
  it.effect("does not resurrect compacted host feedback when a baseline replacement is blocked", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const events = yield* EventV2.Service
      const db = (yield* Database.Service).db
      const created = yield* session.create({ location })
      yield* session.updateContext({ sessionID: created.id, id: SessionMessage.ID.create(), text: "Old review" })
      yield* events.publish(SessionEvent.Compaction.Ended, {
        sessionID: created.id,
        messageID: SessionMessage.ID.create(),
        timestamp: DateTime.makeUnsafe(1),
        reason: "manual",
        text: "Historical review summarized",
        recent: "",
      })
      yield* session.updateContext({ sessionID: created.id, id: SessionMessage.ID.create(), text: "New review" })
      for (const baseline of [-1, Number.MAX_SAFE_INTEGER]) {
        expect(yield* SessionHistory.loadForRunner(db, created.id, baseline)).toMatchObject([
          { type: "compaction" },
          { type: "system", source: "host", text: "New review" },
        ])
        expect(yield* SessionHistory.loadForRunner(db, created.id, baseline)).toHaveLength(2)
      }
    }),
  )

  it.effect("rolls back host context that races with an occupied durable input ID", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const events = yield* EventV2.Service
      const created = yield* session.create({ location })
      const pending = yield* session.prompt({
        sessionID: created.id,
        prompt: { text: "Admitted user input" },
        resume: false,
      })
      expect(
        Exit.isFailure(
          yield* events
            .publish(SessionEvent.ContextUpdated, {
              sessionID: created.id,
              messageID: pending.id,
              timestamp: DateTime.makeUnsafe(0),
              text: "Conflicting host context",
              source: "host",
            })
            .pipe(Effect.exit),
        ),
      ).toBe(true)
      expect(yield* session.messages({ sessionID: created.id })).toEqual([])
      expect((yield* session.history({ sessionID: created.id, limit: 100 })).events).toMatchObject([
        { type: "session.next.prompt.admitted" },
      ])
    }),
  )

  it.effect("records idempotent host context separately from user input and rejects occupied IDs", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const first = yield* session.create({ location })
      const other = yield* session.create({ location })
      const pending = yield* session.prompt({
        sessionID: first.id,
        prompt: { text: "Original request" },
        resume: false,
      })
      const feedback = {
        sessionID: first.id,
        id: SessionMessage.ID.create(),
        text: "Review found an unfinished stage.",
      }
      yield* session.updateContext(feedback)
      yield* session.updateContext(feedback)
      expect(yield* session.messages({ sessionID: first.id })).toMatchObject([
        { id: feedback.id, type: "system", source: "host", text: feedback.text },
      ])
      expect(yield* session.updateContext({ ...feedback, text: "Changed" }).pipe(Effect.flip)).toBeInstanceOf(
        SessionV2.ContextUpdateError,
      )
      expect(yield* session.updateContext({ ...feedback, sessionID: other.id }).pipe(Effect.flip)).toBeInstanceOf(
        SessionV2.ContextUpdateError,
      )
      expect(yield* session.updateContext({ ...feedback, id: pending.id }).pipe(Effect.flip)).toBeInstanceOf(
        SessionV2.ContextUpdateError,
      )
      expect(
        yield* session.updateContext({ ...feedback, id: SessionMessage.ID.create(), text: "  " }).pipe(Effect.flip),
      ).toBeInstanceOf(SessionV2.ContextUpdateError)
      const db = (yield* Database.Service).db
      expect(yield* SessionInput.find(db, pending.id)).toMatchObject({ prompt: { text: "Original request" } })
      const history = yield* session.history({ sessionID: first.id, limit: 100 })
      expect(history.events.filter((event) => event.type === "session.next.context.updated")).toHaveLength(1)
    }),
  )

  it.effect("deletes a Session forest, durable inputs and event history, while cancelling only its jobs", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const events = yield* EventV2.Service
      const db = (yield* Database.Service).db
      const background = yield* BackgroundJob.Service
      const parent = yield* session.create({ location, faculty: "review" })
      const child = yield* session.create({ location, parentID: parent.id })
      const unrelated = yield* session.create({ location })
      const parentInput = yield* session.prompt({
        sessionID: parent.id,
        prompt: { text: "Pending parent" },
        resume: false,
      })
      const childInput = yield* session.prompt({
        sessionID: child.id,
        prompt: { text: "Child conversation" },
        resume: false,
      })
      yield* SessionInput.promoteSteers(db, events, child.id, Number.MAX_SAFE_INTEGER)
      const owned = yield* background.start({
        type: "test",
        metadata: { parentSessionId: parent.id },
        run: Effect.never,
      })
      const other = yield* background.start({ type: "test", metadata: { sessionId: unrelated.id }, run: Effect.never })
      const deleted: unknown[] = []
      const stop = yield* events.listen((event) =>
        Effect.sync(() => {
          if (Schema.is(SessionV1.Event.Deleted)(event)) deleted.push(event.data.sessionID)
        }),
      )
      yield* Effect.addFinalizer(() => stop)
      yield* session.remove(parent.id)
      expect(deleted).toEqual([child.id, parent.id])
      expect(yield* session.list()).toEqual([unrelated])
      expect((yield* background.get(owned.id))?.status).toBe("cancelled")
      expect((yield* background.get(other.id))?.status).toBe("running")
      expect(yield* db.select().from(EventTable).where(eq(EventTable.aggregate_id, parent.id)).all()).toEqual([])
      expect(yield* SessionInput.find(db, parentInput.id)).toBeUndefined()
      expect(yield* SessionInput.find(db, childInput.id)).toBeUndefined()
      expect(
        yield* db.select().from(SessionMessageTable).where(eq(SessionMessageTable.session_id, child.id)).all(),
      ).toEqual([])
      expect(yield* db.select().from(EventTable).where(eq(EventTable.aggregate_id, child.id)).all()).toEqual([])
      expect(yield* session.get(child.id).pipe(Effect.flip)).toBeInstanceOf(SessionV2.NotFoundError)
      const recreated = yield* session.create({ id: parent.id, location, faculty: null })
      expect(recreated.faculty).toBeNull()
      expect(yield* session.messages({ sessionID: recreated.id })).toEqual([])
    }),
  )

  it.effect("deletes historical parent cycles without recursively reacquiring a held lock", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const db = (yield* Database.Service).db
      const first = yield* session.create({ location })
      const second = yield* session.create({ location })
      yield* db.update(SessionTable).set({ parent_id: second.id }).where(eq(SessionTable.id, first.id)).run()
      yield* db.update(SessionTable).set({ parent_id: first.id }).where(eq(SessionTable.id, second.id)).run()
      const outcomes = yield* Effect.all(
        [session.remove(first.id).pipe(Effect.exit), session.remove(second.id).pipe(Effect.exit)],
        { concurrency: "unbounded" },
      )
      expect(outcomes.filter(Exit.isSuccess)).toHaveLength(1)
      expect(yield* session.list()).toEqual([])
    }),
  )

  it.effect("creates a fresh projected session when the ID is omitted", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service

      const first = yield* session.create({ location })
      const second = yield* session.create({ location })

      expect(second.id).not.toBe(first.id)
      expect(yield* session.list()).toHaveLength(2)
    }),
  )

  it.effect("records a child Session's parent and title in its creation event", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const db = (yield* Database.Service).db
      const parent = yield* session.create({ location })
      const child = yield* session.create({ location, parentID: parent.id, title: "Independent review" })
      expect(child).toMatchObject({ parentID: parent.id, title: "Independent review" })
      expect(yield* session.get(child.id)).toMatchObject({ parentID: parent.id, title: "Independent review" })
      expect(yield* db.select().from(EventTable).where(eq(EventTable.aggregate_id, child.id)).all()).toMatchObject([
        { data: { info: { parentID: parent.id, title: "Independent review" } } },
      ])
    }),
  )

  it.effect("rejects missing parents without recording a child", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const parentID = SessionV2.ID.create()
      const childID = SessionV2.ID.create()
      expect(yield* session.create({ id: childID, parentID, location }).pipe(Effect.flip)).toEqual(
        new SessionV2.NotFoundError({ sessionID: parentID }),
      )
      expect(yield* session.list()).toEqual([])
      const db = (yield* Database.Service).db
      expect(yield* db.select().from(EventTable).where(eq(EventTable.aggregate_id, childID)).all()).toEqual([])
    }),
  )

  it.effect("rejects parent and child Location differences, including explicit workspace identity", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const parent = yield* session.create({ location })
      for (const childLocation of [
        Location.Ref.make({ directory: AbsolutePath.make("/other") }),
        Location.Ref.make({ directory: location.directory, workspaceID: WorkspaceV2.ID.make("wrk_child") }),
      ]) {
        expect(yield* session.create({ parentID: parent.id, location: childLocation }).pipe(Effect.flip)).toEqual(
          new SessionV2.ParentLocationMismatchError({ parentID: parent.id }),
        )
      }
      expect(yield* session.list()).toEqual([parent])
      const explicit = Location.Ref.make({
        directory: location.directory,
        workspaceID: WorkspaceV2.ID.make("wrk_parent"),
      })
      const placedParent = yield* session.create({ location: explicit })
      expect(yield* session.create({ parentID: placedParent.id, location: explicit })).toMatchObject({
        parentID: placedParent.id,
        location: explicit,
      })
      expect(yield* session.create({ parentID: placedParent.id, location }).pipe(Effect.flip)).toBeInstanceOf(
        SessionV2.ParentLocationMismatchError,
      )
    }),
  )

  it.effect("adopts existing identities without replacing or revalidating their parent and title", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const parent = yield* session.create({ location })
      const child = yield* session.create({ location, parentID: parent.id, title: "Original child" })
      expect(
        yield* session.create({
          id: child.id,
          parentID: SessionV2.ID.create(),
          title: "Changed child",
          location: Location.Ref.make({ directory: AbsolutePath.make("/other") }),
        }),
      ).toEqual(child)
    }),
  )

  it.effect("returns the original session when the ID is retried", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const input = { id, location }

      const first = yield* session.create(input)
      const retried = yield* session.create(input)

      expect(retried).toEqual(first)
      expect(yield* session.list()).toEqual([first])
    }),
  )

  it.effect("stores supplied immutable create attributes", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const workspaceID = WorkspaceV2.ID.make("wrk_test")
      const model = ModelV2.Ref.make({
        id: ModelV2.ID.make("sonnet"),
        providerID: ProviderV2.ID.anthropic,
        variant: ModelV2.VariantID.make("fast"),
      })

      expect(
        yield* session.create({
          location: Location.Ref.make({ directory: location.directory, workspaceID }),
          agent: AgentV2.ID.make("build"),
          model,
        }),
      ).toMatchObject({ location: { directory: location.directory, workspaceID }, agent: "build", model })
    }),
  )

  it.effect("returns the existing Session when one ID is reused with different create arguments", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const created = yield* session.create({ id, location })
      const changed = [
        { id, location: Location.Ref.make({ directory: AbsolutePath.make("/other") }) },
        { id, location, agent: AgentV2.ID.make("build") },
        {
          id,
          location,
          model: ModelV2.Ref.make({ id: ModelV2.ID.make("sonnet"), providerID: ProviderV2.ID.anthropic }),
        },
      ]

      for (const input of changed) {
        expect(yield* session.create(input)).toEqual(created)
      }
      expect(yield* session.list()).toHaveLength(1)
    }),
  )

  it.effect("returns one recorded session to concurrent exact retries", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const input = { id, location }

      const created = yield* Effect.all([session.create(input), session.create(input)], { concurrency: "unbounded" })

      expect(created[1]).toEqual(created[0])
      expect(yield* session.list()).toEqual([created[0]])
    }),
  )

  it.effect("returns the current Session projection after updates", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const { db } = yield* Database.Service
      const input = { id, location }
      const created = yield* session.create(input)

      yield* db.update(SessionTable).set({ agent: "build" }).where(eq(SessionTable.id, id)).run().pipe(Effect.orDie)

      expect(yield* session.create(input)).toMatchObject({ id: created.id, agent: "build" })
    }),
  )

  it.effect("returns the current Session projection after projected updates", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const events = yield* EventV2.Service
      const input = { id, location }
      const created = yield* session.create(input)

      yield* events.publish(SessionV1.Event.Updated, {
        sessionID: id,
        info: SessionV1.SessionInfo.make({
          id,
          slug: "updated",
          version: "test",
          projectID: created.projectID,
          directory: created.location.directory,
          title: "updated",
          agent: "build",
          time: { created: 0, updated: 1 },
        }),
      })

      expect(yield* session.create(input)).toMatchObject({ id, agent: "build" })
    }),
  )

  it.effect("persists creation through the existing legacy created event", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const { db } = yield* Database.Service
      const created = yield* session.create({ location })

      expect(
        yield* db.select().from(EventTable).where(eq(EventTable.aggregate_id, created.id)).all().pipe(Effect.orDie),
      ).toMatchObject([{ type: EventV2.versionedType(SessionV1.Event.Created.type, 1) }])
    }),
  )

  it.effect("persists caller-ID creation through the existing created event", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const { db } = yield* Database.Service
      const created = yield* session.create({ id, location })

      expect(
        yield* db.select().from(EventTable).where(eq(EventTable.aggregate_id, created.id)).get().pipe(Effect.orDie),
      ).toMatchObject({
        data: { sessionID: id },
      })
    }),
  )

  it.effect("omits legacy creation rows from the V2 Session event stream", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const events = yield* EventV2.Service
      const { db } = yield* Database.Service
      const created = yield* session.create({ location })
      yield* session.prompt({ sessionID: created.id, prompt: Prompt.make({ text: "Hello" }), resume: false })
      yield* SessionInput.promoteSteers(db, events, created.id, Number.MAX_SAFE_INTEGER)

      expect(
        Array.from(yield* session.events({ sessionID: created.id }).pipe(Stream.take(2), Stream.runCollect)),
      ).toMatchObject([
        { durable: { seq: 1 }, type: "session.next.prompt.admitted", data: { prompt: { text: "Hello" } } },
        { durable: { seq: 2 }, type: "session.next.prompted" },
      ])
    }),
  )

  it.effect("replays a renamed Session and prompt lifecycle into a fresh target database", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const sourceEvents = yield* EventV2.Service
      const sourceDb = (yield* Database.Service).db
      const parent = yield* session.create({ location, title: "Coordinator" })
      const created = yield* session.create({
        id: SessionV2.ID.make("ses_fresh_target_replay"),
        location,
        parentID: parent.id,
      })
      const admitted = yield* session.prompt({
        sessionID: created.id,
        prompt: Prompt.make({ text: "Replay lifecycle", faculty: "review" }),
        resume: false,
      })
      yield* SessionInput.promoteSteers(sourceDb, sourceEvents, created.id, Number.MAX_SAFE_INTEGER)
      const feedbackID = SessionMessage.ID.create()
      yield* session.updateContext({ sessionID: created.id, id: feedbackID, text: "Host review finding" })
      expect(yield* session.rename({ sessionID: created.id, title: "Review evidence" })).toMatchObject({
        title: "Review evidence",
        faculty: "review",
      })
      const serialized = (yield* sourceDb
        .select()
        .from(EventTable)
        .where(eq(EventTable.aggregate_id, created.id))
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
      const targetDatabase = Database.layerFromPath(path.join(tmp.path, "target.sqlite"))
      const parentEvents = (yield* sourceDb
        .select()
        .from(EventTable)
        .where(eq(EventTable.aggregate_id, parent.id))
        .orderBy(asc(EventTable.seq))
        .all()).map((event) => ({
        id: event.id,
        aggregateID: event.aggregate_id,
        seq: event.seq,
        type: event.type,
        data: event.data,
      }))
      const targetLayer = AppNodeBuilder.build(
        LayerNode.group([Database.node, EventV2.node, SessionProjector.node, SessionStore.node]),
        [[Database.node, targetDatabase]],
      )

      yield* Effect.gen(function* () {
        const db = (yield* Database.Service).db
        const events = yield* EventV2.Service
        const store = yield* SessionStore.Service
        yield* db
          .insert(ProjectTable)
          .values({ id: ProjectV2.ID.global, worktree: location.directory, sandboxes: [] })
          .run()
          .pipe(Effect.orDie)

        expect(yield* store.get(created.id)).toBeUndefined()
        yield* events.replayAll(parentEvents)
        expect(yield* events.replayAll(serialized.slice(0, 2))).toBe(created.id)
        expect(yield* store.get(created.id)).toMatchObject({ parentID: parent.id })
        expect(yield* store.get(parent.id)).toMatchObject({ title: "Coordinator", parentID: undefined })
        expect(yield* SessionInput.find(db, admitted.id)).toMatchObject({
          id: admitted.id,
          sessionID: created.id,
          prompt: { text: "Replay lifecycle" },
          delivery: "steer",
          admittedSeq: 1,
        })
        expect(yield* store.context(created.id)).toEqual([])

        expect(yield* events.replayAll(serialized.slice(2))).toBe(created.id)
        expect(yield* store.get(created.id)).toMatchObject({ title: "Review evidence", faculty: "review" })
        expect(yield* SessionInput.find(db, admitted.id)).toMatchObject({
          id: admitted.id,
          sessionID: created.id,
          prompt: { text: "Replay lifecycle" },
          delivery: "steer",
          admittedSeq: 1,
          promotedSeq: 2,
        })
        expect(yield* store.context(created.id)).toMatchObject([
          { id: admitted.id, type: "user", text: "Replay lifecycle" },
          { id: feedbackID, type: "system", source: "host", text: "Host review finding" },
        ])
        expect(
          (yield* db
            .select()
            .from(EventTable)
            .where(eq(EventTable.aggregate_id, created.id))
            .orderBy(asc(EventTable.seq))
            .all()
            .pipe(Effect.orDie)).map((event) => [event.seq, event.type]),
        ).toEqual([
          [0, EventV2.versionedType(SessionV1.Event.Created.type, 1)],
          [1, EventV2.versionedType(SessionEvent.PromptAdmitted.type, 1)],
          [2, EventV2.versionedType(SessionEvent.Prompted.type, 1)],
          [3, EventV2.versionedType(SessionEvent.ContextUpdated.type, 1)],
          [4, EventV2.versionedType(SessionEvent.TitleChanged.type, 1)],
        ])
      }).pipe(Effect.provide(Layer.fresh(targetLayer)))
    }),
  )

  it.effect("does not mask unrelated created projector defects", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const event = yield* EventV2.Service
      const defect = new Error("unrelated projector defect")
      yield* event.project(SessionV1.Event.Created, () => Effect.die(defect))

      expect(yield* session.create({ id, location }).pipe(Effect.catchDefect(Effect.succeed))).toBe(defect)
    }),
  )

  it.effect("reports unfinished Session operations as unavailable", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const created = yield* session.create({ location })
      const unavailable = (
        effect: Effect.Effect<void, SessionV2.NotFoundError | SessionV2.OperationUnavailableError>,
      ) =>
        effect.pipe(
          Effect.flip,
          Effect.map((error) => (error instanceof SessionV2.OperationUnavailableError ? error.operation : "not-found")),
        )

      expect(yield* unavailable(session.shell({ sessionID: created.id, command: "pwd" }))).toBe("shell")
      expect(yield* unavailable(session.skill({ sessionID: created.id, skill: "review" }))).toBe("skill")
    }),
  )

  it.effect("switches the selected agent through the durable Session event", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const created = yield* session.create({ location })

      yield* session.switchAgent({ sessionID: created.id, agent: "plan" })

      expect(yield* session.get(created.id)).toMatchObject({ agent: "plan" })
      expect(
        Array.from(yield* session.events({ sessionID: created.id }).pipe(Stream.take(1), Stream.runCollect)),
      ).toMatchObject([{ type: "session.next.agent.switched", data: { agent: "plan" } }])
    }),
  )

  it.effect("rejects an agent switch for a missing Session", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const missing = SessionV2.ID.make("ses_missing_agent_switch")

      expect(
        yield* session.switchAgent({ sessionID: missing, agent: "plan" }).pipe(
          Effect.flip,
          Effect.map((error) => error._tag),
        ),
      ).toBe("Session.NotFoundError")
    }),
  )

  it.effect("switches the selected model through the durable Session event", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const created = yield* session.create({ location })
      const model = ModelV2.Ref.make({
        id: ModelV2.ID.make("sonnet"),
        providerID: ProviderV2.ID.anthropic,
        variant: ModelV2.VariantID.make("high"),
      })

      yield* session.switchModel({ sessionID: created.id, model })

      expect(yield* session.get(created.id)).toMatchObject({ model })
      expect(
        Array.from(yield* session.events({ sessionID: created.id }).pipe(Stream.take(1), Stream.runCollect)),
      ).toMatchObject([{ type: "session.next.model.switched", data: { model } }])
    }),
  )

  it.effect("ignores a model switch when the selected model is unchanged", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const created = yield* session.create({ location })
      const model = ModelV2.Ref.make({ id: ModelV2.ID.make("sonnet"), providerID: ProviderV2.ID.anthropic })

      yield* session.switchModel({ sessionID: created.id, model })
      yield* session.switchModel({ sessionID: created.id, model })

      const { db } = yield* Database.Service
      expect(
        yield* db.select().from(EventTable).where(eq(EventTable.aggregate_id, created.id)).all().pipe(Effect.orDie),
      ).toHaveLength(2)
      expect(yield* session.get(created.id)).toMatchObject({ model })
    }),
  )

  it.effect("treats an omitted variant as the default variant", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const model = ModelV2.Ref.make({ id: ModelV2.ID.make("sonnet"), providerID: ProviderV2.ID.anthropic })
      const created = yield* session.create({ location, model })

      yield* session.switchModel({
        sessionID: created.id,
        model: ModelV2.Ref.make({ ...model, variant: ModelV2.VariantID.make("default") }),
      })

      const { db } = yield* Database.Service
      expect(
        yield* db.select().from(EventTable).where(eq(EventTable.aggregate_id, created.id)).all().pipe(Effect.orDie),
      ).toHaveLength(1)
    }),
  )

  it.effect("rejects a model switch for a missing Session", () =>
    Effect.gen(function* () {
      const session = yield* SessionV2.Service
      const missing = SessionV2.ID.make("ses_missing_model_switch")

      expect(
        yield* session
          .switchModel({
            sessionID: missing,
            model: ModelV2.Ref.make({ id: ModelV2.ID.make("sonnet"), providerID: ProviderV2.ID.anthropic }),
          })
          .pipe(
            Effect.flip,
            Effect.map((error) => error._tag),
          ),
      ).toBe("Session.NotFoundError")
    }),
  )
})
