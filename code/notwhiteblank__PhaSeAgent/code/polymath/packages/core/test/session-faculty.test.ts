import path from "path"
import { describe, expect } from "bun:test"
import { asc, eq } from "drizzle-orm"
import { DateTime, Effect, Layer, Schema } from "effect"
import { Database } from "@polymath-ai/core/database/database"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { EventV2 } from "@polymath-ai/core/event"
import { EventTable } from "@polymath-ai/core/event/sql"
import { Location } from "@polymath-ai/core/location"
import { ProjectV2 } from "@polymath-ai/core/project"
import { ProjectTable } from "@polymath-ai/core/project/sql"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionEvent } from "@polymath-ai/core/session/event"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { SessionInput } from "@polymath-ai/core/session/input"
import { SessionMessage } from "@polymath-ai/core/session/message"
import { SessionProjector } from "@polymath-ai/core/session/projector"
import { SessionStore } from "@polymath-ai/core/session/store"
import { Prompt } from "@polymath-ai/schema/prompt"
import { PromptInput } from "@polymath-ai/schema/prompt-input"
import { Faculty } from "@polymath-ai/schema/faculty"
import { ConfigFaculty } from "@polymath-ai/core/config/faculty"
import { tmpdir } from "./fixture/tmpdir"
import { testEffect } from "./lib/effect"

const projects = Layer.succeed(
  ProjectV2.Service,
  ProjectV2.Service.of({
    resolve: (directory) => Effect.succeed({ id: ProjectV2.ID.global, directory }),
    directories: () => Effect.succeed([]),
    commit: () => Effect.void,
  }),
)
const nodes = LayerNode.group([SessionV2.node, SessionStore.node, SessionProjector.node, EventV2.node, Database.node])
const it = testEffect(
  AppNodeBuilder.build(nodes, [
    [ProjectV2.node, projects],
    [SessionExecution.node, SessionExecution.noopLayer],
  ]),
)
const location = Location.Ref.make({ directory: AbsolutePath.make("/project") })

describe("durable Faculty selection", () => {
  it.effect("uses one Name schema and preserves omitted, explicit and cleared prompt selections", () =>
    Effect.sync(() => {
      expect(ConfigFaculty.Name).toBe(Faculty.Name)
      const encode = Schema.encodeSync(Prompt)
      expect(encode(Prompt.make({ text: "Task" }))).toEqual({ text: "Task" })
      expect(encode(Prompt.make({ text: "Task", faculty: null }))).toEqual({ text: "Task", faculty: null })
      expect(Schema.decodeUnknownSync(PromptInput.Prompt)({ text: "Task", faculty: "review" })).toMatchObject({
        faculty: "review",
      })
      expect(Schema.decodeUnknownOption(Prompt)({ text: "Task", faculty: "../invalid" })._tag).toBe("None")
    }),
  )

  it.effect("persists unresolved defaults, explicit selection and clear through creation and exact retry", () =>
    Effect.gen(function* () {
      const sessions = yield* SessionV2.Service
      for (const faculty of [undefined, "review", null]) {
        const created = yield* sessions.create({ location, faculty })
        expect(created.faculty).toBe(faculty)
        expect((yield* sessions.get(created.id)).faculty).toBe(faculty)
        expect((yield* sessions.create({ id: created.id, location, faculty: "other" })).faculty).toBe(faculty)
      }
    }),
  )

  it.effect("changes Faculty only on promotion and includes selection in exact retry identity", () =>
    Effect.gen(function* () {
      const sessions = yield* SessionV2.Service
      const events = yield* EventV2.Service
      const db = (yield* Database.Service).db
      const session = yield* sessions.create({ location, faculty: "review" })
      const input = {
        sessionID: session.id,
        prompt: { text: "Research", faculty: "research" },
        delivery: "queue" as const,
        resume: false,
      }
      const admitted = yield* sessions.prompt(input)
      expect((yield* sessions.get(session.id)).faculty).toBe("review")
      expect(yield* sessions.prompt({ ...input, id: admitted.id })).toEqual(admitted)
      for (const faculty of [undefined, "review", null]) {
        expect(
          yield* sessions.prompt({ ...input, id: admitted.id, prompt: { ...input.prompt, faculty } }).pipe(Effect.flip),
        ).toMatchObject({ _tag: "Session.PromptConflictError" })
      }
      expect(yield* SessionInput.promoteSteers(db, events, session.id, Number.MAX_SAFE_INTEGER)).toBe(0)
      expect((yield* sessions.get(session.id)).faculty).toBe("review")
      expect(yield* SessionInput.promoteNextQueued(db, events, session.id)).toBe(true)
      expect((yield* sessions.get(session.id)).faculty).toBe("research")
      expect(yield* sessions.message({ sessionID: session.id, messageID: admitted.id })).toMatchObject({
        type: "user",
        faculty: "research",
        text: "Research",
      })
      const cleared = yield* sessions.prompt({
        sessionID: session.id,
        prompt: { text: "Bare", faculty: null },
        resume: false,
      })
      yield* SessionInput.promoteSteers(db, events, session.id, Number.MAX_SAFE_INTEGER)
      expect((yield* sessions.get(session.id)).faculty).toBeNull()
      expect((yield* SessionInput.find(db, cleared.id))?.prompt.faculty).toBeNull()
      yield* sessions.prompt({ sessionID: session.id, prompt: { text: "Keep selection" }, resume: false })
      yield* SessionInput.promoteSteers(db, events, session.id, Number.MAX_SAFE_INTEGER)
      expect((yield* sessions.get(session.id)).faculty).toBeNull()
    }),
  )

  it.effect("replays selection and clear with pending inputs into a fresh database and survives reopening", () =>
    Effect.gen(function* () {
      const sessions = yield* SessionV2.Service
      const events = yield* EventV2.Service
      const db = (yield* Database.Service).db
      const session = yield* sessions.create({ location, faculty: null })
      yield* events.publish(SessionEvent.FacultySelected, {
        sessionID: session.id,
        faculty: "review",
        timestamp: yield* DateTime.now,
      })
      const pending = yield* sessions.prompt({
        sessionID: session.id,
        prompt: { text: "Later", faculty: "research" },
        delivery: "queue",
        resume: false,
      })
      yield* events.publish(SessionEvent.FacultySelected, {
        sessionID: session.id,
        faculty: null,
        timestamp: yield* DateTime.now,
      })
      const serialized = (yield* db
        .select()
        .from(EventTable)
        .where(eq(EventTable.aggregate_id, session.id))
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
          [Database.node, Database.layerFromPath(path.join(tmp.path, "replay.sqlite"))],
        ]).pipe(Layer.fresh)
      yield* Effect.gen(function* () {
        const db = (yield* Database.Service).db
        const events = yield* EventV2.Service
        const store = yield* SessionStore.Service
        yield* db
          .insert(ProjectTable)
          .values({ id: ProjectV2.ID.global, worktree: location.directory, sandboxes: [] })
          .run()
          .pipe(Effect.orDie)
        yield* events.replayAll(serialized)
        expect((yield* store.get(session.id))?.faculty).toBeNull()
        expect((yield* SessionInput.find(db, pending.id))?.promotedSeq).toBeUndefined()
        expect((yield* SessionInput.find(db, pending.id))?.prompt.faculty).toBe("research")
        yield* events.replayAll(serialized)
        expect((yield* store.get(session.id))?.faculty).toBeNull()
      }).pipe(Effect.provide(target()))
      yield* Effect.gen(function* () {
        const store = yield* SessionStore.Service
        const db = (yield* Database.Service).db
        const events = yield* EventV2.Service
        expect((yield* store.get(session.id))?.faculty).toBeNull()
        yield* SessionInput.promoteNextQueued(db, events, session.id)
        expect((yield* store.get(session.id))?.faculty).toBe("research")
        expect((yield* store.message(SessionMessage.ID.make(pending.id)))?.message).toMatchObject({
          faculty: "research",
        })
      }).pipe(Effect.provide(target()))
    }),
  )
})
