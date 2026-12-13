export * as SessionProjector from "./projector"

import { and, asc, desc, eq, gt, lte, or, sql } from "drizzle-orm"
import { DateTime, Effect, Layer, Schema } from "effect"
import { Database } from "../database/database"
import { EventV2 } from "../event"
import { EventTable } from "../event/sql"
import { makeGlobalNode } from "../effect/app-node"
import { SessionEvent } from "./event"
import { SessionV1 } from "../v1/session"
import { WorkspaceTable } from "../control-plane/workspace.sql"
import { SessionMessage } from "./message"
import { SessionMessageUpdater } from "./message-updater"
import { SessionInput } from "./input"
import { WorkspaceV2 } from "../workspace"
import {
  MessageTable,
  PartTable,
  SessionContextEpochTable,
  SessionInputTable,
  SessionMessageTable,
  SessionTable,
} from "./sql"
import type { DeepMutable } from "../schema"
import { SessionHandoff } from "@polymath-ai/schema/session-handoff"

type DatabaseService = Database.Interface["db"]

const decodeMessage = Schema.decodeUnknownSync(SessionMessage.Message)
const encodeMessage = Schema.encodeSync(SessionMessage.Message)

export class SessionAlreadyProjected extends Error {}

type Usage = {
  cost: number
  tokens: {
    input: number
    output: number
    reasoning: number
    cache: { read: number; write: number }
  }
}

function usage(part: (typeof SessionV1.Event.PartUpdated.Type)["data"]["part"] | unknown): Usage | undefined {
  if (typeof part !== "object" || part === null) return undefined
  const value = part as Record<string, unknown>
  if (value.type !== "step-finish") return undefined
  if (!("cost" in value) || !("tokens" in value)) return undefined
  return { cost: value.cost as Usage["cost"], tokens: value.tokens as Usage["tokens"] }
}

function sessionRow(info: SessionV1.SessionInfo): typeof SessionTable.$inferInsert {
  return {
    id: info.id,
    project_id: info.projectID,
    workspace_id: info.workspaceID ?? null,
    parent_id: info.parentID,
    slug: info.slug,
    directory: info.directory,
    path: info.path,
    title: info.title,
    agent: info.agent,
    faculty: info.faculty ?? null,
    faculty_selected: info.facultySelected ?? (info.faculty !== undefined ? true : undefined),
    name: info.name,
    model: info.model,
    version: info.version,
    share_url: info.share?.url,
    summary_additions: info.summary?.additions,
    summary_deletions: info.summary?.deletions,
    summary_files: info.summary?.files,
    summary_diffs: info.summary?.diffs ? [...info.summary.diffs] : undefined,
    metadata: info.metadata,
    cost: info.cost ?? 0,
    tokens_input: (info.tokens ?? { input: 0 }).input,
    tokens_output: (info.tokens ?? { output: 0 }).output,
    tokens_reasoning: (info.tokens ?? { reasoning: 0 }).reasoning,
    tokens_cache_read: (info.tokens ?? { cache: { read: 0 } }).cache.read,
    tokens_cache_write: (info.tokens ?? { cache: { write: 0 } }).cache.write,
    revert: info.revert ? { ...info.revert, messageID: SessionMessage.ID.make(info.revert.messageID) } : null,
    permission: info.permission ? [...info.permission] : undefined,
    time_created: info.time.created,
    time_updated: info.time.updated,
    time_compacting: info.time.compacting,
    time_archived: info.time.archived,
  }
}

function messageData(
  info: (typeof SessionV1.Event.MessageUpdated.Type)["data"]["info"],
): typeof MessageTable.$inferInsert.data {
  const { id: _, sessionID: __, ...rest } = info
  return rest as DeepMutable<typeof rest>
}

function partData(part: (typeof SessionV1.Event.PartUpdated.Type)["data"]["part"]): typeof PartTable.$inferInsert.data {
  const { id: _, messageID: __, sessionID: ___, ...rest } = part
  return rest as DeepMutable<typeof rest>
}

function applyUsage(
  db: DatabaseService,
  sessionID: (typeof SessionV1.Event.MessageUpdated.Type)["data"]["sessionID"],
  value: Usage,
  sign = 1,
) {
  return db
    .update(SessionTable)
    .set({
      cost: sql`${SessionTable.cost} + ${value.cost * sign}`,
      tokens_input: sql`${SessionTable.tokens_input} + ${value.tokens.input * sign}`,
      tokens_output: sql`${SessionTable.tokens_output} + ${value.tokens.output * sign}`,
      tokens_reasoning: sql`${SessionTable.tokens_reasoning} + ${value.tokens.reasoning * sign}`,
      tokens_cache_read: sql`${SessionTable.tokens_cache_read} + ${value.tokens.cache.read * sign}`,
      tokens_cache_write: sql`${SessionTable.tokens_cache_write} + ${value.tokens.cache.write * sign}`,
      time_updated: sql`${SessionTable.time_updated}`,
    })
    .where(eq(SessionTable.id, sessionID))
    .run()
    .pipe(Effect.orDie)
}

function run(db: DatabaseService, event: SessionEvent.Event) {
  return Effect.gen(function* () {
    const decodeRow = (row: typeof SessionMessageTable.$inferSelect) =>
      decodeMessage({ ...row.data, id: row.id, type: row.type })
    const updateMessage = (message: SessionMessage.Message) => {
      if (event.durable === undefined) return Effect.die("Durable Session event is missing aggregate sequence")
      const encoded = encodeMessage(message)
      const { id, type, ...data } = encoded
      return db
        .update(SessionMessageTable)
        .set({ type, time_created: DateTime.toEpochMillis(message.time.created), data })
        .where(
          and(
            eq(SessionMessageTable.id, SessionMessage.ID.make(id)),
            eq(SessionMessageTable.session_id, event.data.sessionID),
          ),
        )
        .run()
        .pipe(Effect.orDie)
    }
    const appendMessage = (message: SessionMessage.Message) => insertMessage(db, event, message)
    const adapter: SessionMessageUpdater.Adapter = {
      getCurrentAssistant() {
        return Effect.gen(function* () {
          // A newer turn supersedes stale incomplete rows; never resume an older assistant projection.
          const row = yield* db
            .select()
            .from(SessionMessageTable)
            .where(
              and(eq(SessionMessageTable.session_id, event.data.sessionID), eq(SessionMessageTable.type, "assistant")),
            )
            .orderBy(desc(SessionMessageTable.seq))
            .limit(1)
            .get()
            .pipe(Effect.orDie)
          if (!row) return
          const message = decodeRow(row)
          return message.type === "assistant" && !message.time.completed ? message : undefined
        })
      },
      getAssistant(messageID) {
        return Effect.gen(function* () {
          const row = yield* db
            .select()
            .from(SessionMessageTable)
            .where(
              and(
                eq(SessionMessageTable.id, messageID),
                eq(SessionMessageTable.session_id, event.data.sessionID),
                eq(SessionMessageTable.type, "assistant"),
              ),
            )
            .get()
            .pipe(Effect.orDie)
          if (!row) return
          const message = decodeRow(row)
          return message.type === "assistant" ? message : undefined
        })
      },
      getCurrentShell(callID) {
        return Effect.gen(function* () {
          const rows = yield* db
            .select()
            .from(SessionMessageTable)
            .where(and(eq(SessionMessageTable.session_id, event.data.sessionID), eq(SessionMessageTable.type, "shell")))
            .orderBy(desc(SessionMessageTable.seq))
            .all()
            .pipe(Effect.orDie)
          return rows
            .map(decodeRow)
            .find((message): message is SessionMessage.Shell => message.type === "shell" && message.callID === callID)
        })
      },
      updateAssistant: updateMessage,
      updateShell: updateMessage,
      appendMessage,
    }
    yield* SessionMessageUpdater.update(adapter, event)
  })
}

function insertMessage(db: DatabaseService, event: SessionEvent.Event, message: SessionMessage.Message) {
  if (event.durable === undefined) return Effect.die("Durable Session event is missing aggregate sequence")
  const encoded = encodeMessage(message)
  const { id, type, ...data } = encoded
  const insert = db
    .insert(SessionMessageTable)
    .values({
      id: SessionMessage.ID.make(id),
      session_id: event.data.sessionID,
      type,
      seq: event.durable.seq,
      time_created: DateTime.toEpochMillis(message.time.created),
      data,
    })
    .run()
    .pipe(Effect.orDie)
  if (message.type !== "system" || message.source !== "host") return insert
  return Effect.gen(function* () {
    // Check inside the event transaction as another Session can admit this ID.
    if (yield* SessionInput.find(db, message.id))
      return yield* Effect.die(new SessionInput.LifecycleConflict({ id: message.id }))
    const existing = yield* db
      .select({ id: SessionMessageTable.id })
      .from(SessionMessageTable)
      .where(eq(SessionMessageTable.id, message.id))
      .get()
      .pipe(Effect.orDie)
    if (existing) return yield* Effect.die(new SessionInput.LifecycleConflict({ id: message.id }))
    yield* insert
  })
}

function initializeApplied(db: DatabaseService, event: SessionEvent.Event, faculty: string | null) {
  return db
    .update(SessionTable)
    .set({
      faculty_applied: faculty,
      faculty_applied_selected: true,
      faculty_applied_seq: event.durable?.seq ?? -1,
    })
    .where(and(eq(SessionTable.id, event.data.sessionID), eq(SessionTable.faculty_applied_selected, false)))
    .run()
    .pipe(Effect.orDie)
}

// Replay Faculty selection only to the surviving transcript boundary, including
// earlier committed reverts. A discarded handoff must never retry deleted inputs.
function facultyAtBoundary(db: DatabaseService, sessionID: string, boundarySeq: number) {
  return Effect.gen(function* () {
    const rows = yield* db
      .select()
      .from(EventTable)
      .where(and(eq(EventTable.aggregate_id, sessionID), lte(EventTable.seq, boundarySeq)))
      .orderBy(asc(EventTable.seq))
      .all()
      .pipe(Effect.orDie)
    type Selection = {
      faculty: string | null | undefined
      applied: string | null | undefined
      appliedSeq: number
      completed: SessionMessage.ID | null
    }
    const initial: Selection = { faculty: undefined, applied: undefined, appliedSeq: -1, completed: null }
    const boundaries = new Map<string, number>()
    const handoffs = new Map<string, SessionHandoff.State>()
    const snapshots: Array<{ seq: number; selection: Selection }> = []
    return rows.reduce((selection, row) => {
      const is = (definition: EventV2.Definition) =>
        row.type === EventV2.versionedType(definition.type, definition.durable!.version)
      const messageID = is(SessionEvent.Step.Started)
        ? row.data.assistantMessageID
        : is(SessionEvent.Handoff.Completed)
          ? row.data.handoffID
          : [
                SessionEvent.Prompted,
                SessionEvent.ContextUpdated,
                SessionEvent.Synthetic,
                SessionEvent.Shell.Started,
                SessionEvent.Compaction.Ended,
              ].some(is)
            ? row.data.messageID
            : undefined
      if (typeof messageID === "string" && !boundaries.has(messageID)) boundaries.set(messageID, row.seq)
      const next = (() => {
        if (is(SessionV1.Event.Created)) {
          const info = Schema.decodeUnknownSync(SessionV1.Event.Created.data)(row.data).info
          const faculty = info.faculty ?? (info.facultySelected ? null : undefined)
          return { faculty, applied: faculty, appliedSeq: row.seq, completed: null }
        }
        if (is(SessionEvent.Handoff.Started)) {
          const state = Schema.decodeUnknownSync(SessionEvent.Handoff.Started.data)(row.data).handoff
          handoffs.set(state.id, state)
        }
        if (is(SessionEvent.Handoff.Completed)) {
          const state = handoffs.get(Schema.decodeUnknownSync(SessionEvent.Handoff.Completed.data)(row.data).handoffID)
          if (state) return { faculty: state.to, applied: state.to, appliedSeq: row.seq, completed: state.id }
        }
        const faculty = is(SessionEvent.FacultySelected)
          ? Schema.decodeUnknownSync(SessionEvent.FacultySelected.data)(row.data).faculty
          : is(SessionEvent.Prompted)
            ? Schema.decodeUnknownSync(SessionEvent.Prompted.data)(row.data).prompt.faculty
            : undefined
        if (faculty !== undefined)
          return {
            ...selection,
            faculty,
            ...(selection.applied === undefined ? { applied: faculty, appliedSeq: row.seq } : {}),
          }
        if (is(SessionEvent.RevertEvent.Committed)) {
          const cut = boundaries.get(
            Schema.decodeUnknownSync(SessionEvent.RevertEvent.Committed.data)(row.data).messageID,
          )
          return snapshots.findLast((snapshot) => snapshot.seq <= (cut ?? -1))?.selection ?? initial
        }
        return selection
      })()
      if (next !== selection) snapshots.push({ seq: row.seq, selection: next })
      return next
    }, initial)
  })
}

function projectHandoff(
  db: DatabaseService,
  event:
    | typeof SessionEvent.Handoff.Started.Type
    | typeof SessionEvent.Handoff.Prepared.Type
    | typeof SessionEvent.Handoff.Failed.Type
    | typeof SessionEvent.Handoff.Completed.Type,
) {
  return Effect.gen(function* () {
    const row = yield* db
      .select()
      .from(SessionTable)
      .where(eq(SessionTable.id, event.data.sessionID))
      .get()
      .pipe(Effect.orDie)
    if (!row || event.durable === undefined) return yield* Effect.die("Handoff requires a durable Session")
    const pending = row.faculty_handoff
      ? Schema.decodeUnknownSync(SessionHandoff.State)(row.faculty_handoff)
      : undefined
    if (event.type === "session.next.handoff.started") {
      const state = event.data.handoff
      if (row.faculty_completed_handoff === state.id) return
      if (pending) {
        if (JSON.stringify(row.faculty_handoff) === JSON.stringify(Schema.encodeSync(SessionHandoff.State)(state)))
          return
        return yield* Effect.die("Another Faculty handoff is already pending")
      }
      if (
        state.prepared !== undefined ||
        state.error !== undefined ||
        state.from === state.to ||
        state.from !== row.faculty_applied ||
        state.boundarySeq >= event.durable.seq ||
        new Set(state.inputs).size !== state.inputs.length ||
        (state.ceremony && (state.policy === "carry" || state.from === null || state.to === null))
      )
        return yield* Effect.die("Invalid Faculty handoff boundary")
      const inputs = yield* Effect.forEach(state.inputs, (id) =>
        Effect.gen(function* () {
          const input = yield* SessionInput.find(db, id)
          if (
            !input ||
            input.sessionID !== event.data.sessionID ||
            input.admittedSeq > state.boundarySeq ||
            input.promotedSeq !== undefined
          )
            return yield* Effect.die("Handoff input does not belong to its captured boundary")
          return input
        }),
      )
      const selected = inputs.findLast((input) => input.prompt.faculty !== undefined)
      if (selected && selected.prompt.faculty !== state.to)
        return yield* Effect.die("Handoff target does not match its captured inputs")
      const assistant = yield* db
        .select({ id: SessionMessageTable.id })
        .from(SessionMessageTable)
        .where(
          and(
            eq(SessionMessageTable.session_id, row.id),
            eq(SessionMessageTable.type, "assistant"),
            gt(SessionMessageTable.seq, row.faculty_applied_seq),
            lte(SessionMessageTable.seq, state.boundarySeq),
          ),
        )
        .limit(1)
        .get()
        .pipe(Effect.orDie)
      if (
        state.ceremony !==
        (state.policy !== "carry" && state.from !== null && state.to !== null && assistant !== undefined)
      )
        return yield* Effect.die("Handoff ceremony does not match its prior Faculty history")
      yield* db
        .update(SessionTable)
        .set({
          faculty_handoff: Schema.encodeSync(SessionHandoff.State)(state),
          faculty: state.to,
          faculty_selected: true,
          faculty_applied_selected: true,
          time_updated: DateTime.toEpochMillis(event.data.timestamp),
        })
        .where(eq(SessionTable.id, row.id))
        .run()
        .pipe(Effect.orDie)
      return
    }
    if (!pending && row.faculty_completed_handoff === event.data.handoffID) return
    if (!pending || pending.id !== event.data.handoffID) return yield* Effect.die("Faculty handoff is not pending")
    if (event.type === "session.next.handoff.completed") {
      if (pending.ceremony && !pending.prepared) return yield* Effect.die("Faculty handoff summary is not prepared")
      if (pending.prepared)
        yield* insertMessage(
          db,
          event,
          SessionMessage.Compaction.make({
            id: pending.id,
            type: "compaction",
            reason: "manual",
            summary: pending.prepared.summary,
            recent: pending.prepared.recent,
            boundarySeq: pending.boundarySeq,
            time: { created: event.data.timestamp },
          }),
        )
      yield* db
        .update(SessionTable)
        .set({
          faculty_handoff: null,
          faculty_applied: pending.to,
          faculty_applied_selected: true,
          faculty_applied_seq: event.durable.seq,
          faculty_completed_handoff: pending.id,
          time_updated: DateTime.toEpochMillis(event.data.timestamp),
        })
        .where(eq(SessionTable.id, row.id))
        .run()
        .pipe(Effect.orDie)
      return
    }
    if (event.type === "session.next.handoff.prepared") {
      if (
        !pending.ceremony ||
        !event.data.prepared.summary.trim() ||
        (pending.policy === "isolate" && event.data.prepared.recent.length > 0)
      )
        return yield* Effect.die("Invalid Faculty handoff summary")
      if (pending.prepared && JSON.stringify(pending.prepared) !== JSON.stringify(event.data.prepared))
        return yield* Effect.die("Faculty handoff summary was already prepared")
    }
    yield* db
      .update(SessionTable)
      .set({
        faculty_handoff: Schema.encodeSync(SessionHandoff.State)({
          ...pending,
          ...(event.type === "session.next.handoff.prepared"
            ? { prepared: event.data.prepared, error: undefined }
            : { error: event.data.message }),
        }),
        time_updated: DateTime.toEpochMillis(event.data.timestamp),
      })
      .where(eq(SessionTable.id, row.id))
      .run()
      .pipe(Effect.orDie)
  })
}

const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const events = yield* EventV2.Service
    const { db } = yield* Database.Service
    yield* events.project(SessionV1.Event.Created, (event) =>
      Effect.gen(function* () {
        const stored = yield* db
          .insert(SessionTable)
          .values({
            ...sessionRow(event.data.info),
            faculty_applied: event.data.info.faculty ?? null,
            faculty_applied_selected: event.data.info.facultySelected === true || event.data.info.faculty !== undefined,
            faculty_applied_seq: event.durable?.seq ?? -1,
          })
          .onConflictDoNothing()
          .returning({ sessionID: SessionTable.id })
          .get()
          .pipe(Effect.orDie)
        if (!stored) return yield* Effect.die(new SessionAlreadyProjected())
        if (event.data.info.workspaceID) {
          yield* db
            .update(WorkspaceTable)
            .set({ time_used: Date.now() })
            .where(eq(WorkspaceTable.id, event.data.info.workspaceID))
            .run()
            .pipe(Effect.orDie)
        }
      }),
    )
    yield* events.project(SessionV1.Event.Updated, (event) =>
      db
        .update(SessionTable)
        .set(sessionRow(event.data.info))
        .where(eq(SessionTable.id, event.data.sessionID))
        .run()
        .pipe(Effect.orDie),
    )
    yield* events.project(SessionEvent.TitleChanged, (event) =>
      db
        .update(SessionTable)
        .set({ title: event.data.title, time_updated: DateTime.toEpochMillis(event.data.timestamp) })
        .where(eq(SessionTable.id, event.data.sessionID))
        .run()
        .pipe(Effect.orDie),
    )
    yield* events.project(SessionEvent.Moved, (event) =>
      Effect.gen(function* () {
        yield* db
          .update(SessionTable)
          .set({
            directory: event.data.location.directory,
            path: event.data.subdirectory,
            workspace_id: event.data.location.workspaceID ? WorkspaceV2.ID.make(event.data.location.workspaceID) : null,
            time_updated: DateTime.toEpochMillis(event.data.timestamp),
          })
          .where(eq(SessionTable.id, event.data.sessionID))
          .run()
          .pipe(Effect.orDie)
      }),
    )
    yield* events.project(SessionV1.Event.Deleted, (event) =>
      db.delete(SessionTable).where(eq(SessionTable.id, event.data.sessionID)).run().pipe(Effect.orDie),
    )
    yield* events.project(SessionV1.Event.MessageUpdated, (event) =>
      Effect.gen(function* () {
        const time_created = event.data.info.time.created
        const id = event.data.info.id
        const sessionID = event.data.info.sessionID
        const data = messageData(event.data.info)
        yield* db
          .insert(MessageTable)
          .values({ id, session_id: sessionID, time_created, data })
          .onConflictDoUpdate({ target: MessageTable.id, set: { data } })
          .run()
          .pipe(Effect.orDie)
      }),
    )
    yield* events.project(SessionV1.Event.MessageRemoved, (event) =>
      Effect.gen(function* () {
        const rows = yield* db
          .select()
          .from(PartTable)
          .where(and(eq(PartTable.message_id, event.data.messageID), eq(PartTable.session_id, event.data.sessionID)))
          .all()
          .pipe(Effect.orDie)
        for (const row of rows) {
          const previous = usage(row.data)
          if (previous) yield* applyUsage(db, event.data.sessionID, previous, -1)
        }
        yield* db
          .delete(MessageTable)
          .where(and(eq(MessageTable.id, event.data.messageID), eq(MessageTable.session_id, event.data.sessionID)))
          .run()
          .pipe(Effect.orDie)
      }),
    )
    yield* events.project(SessionV1.Event.PartRemoved, (event) =>
      Effect.gen(function* () {
        const row = yield* db
          .select()
          .from(PartTable)
          .where(and(eq(PartTable.id, event.data.partID), eq(PartTable.session_id, event.data.sessionID)))
          .get()
          .pipe(Effect.orDie)
        const previous = row && usage(row.data)
        if (previous) yield* applyUsage(db, event.data.sessionID, previous, -1)
        yield* db
          .delete(PartTable)
          .where(and(eq(PartTable.id, event.data.partID), eq(PartTable.session_id, event.data.sessionID)))
          .run()
          .pipe(Effect.orDie)
      }),
    )
    yield* events.project(SessionV1.Event.PartUpdated, (event) =>
      Effect.gen(function* () {
        const id = event.data.part.id
        const messageID = event.data.part.messageID
        const sessionID = event.data.part.sessionID
        const data = partData(event.data.part)
        const row = yield* db.select().from(PartTable).where(eq(PartTable.id, id)).get().pipe(Effect.orDie)
        yield* db
          .insert(PartTable)
          .values({ id, message_id: messageID, session_id: sessionID, time_created: event.data.time, data })
          .onConflictDoUpdate({ target: PartTable.id, set: { data } })
          .run()
          .pipe(Effect.orDie)
        const previous = row && usage(row.data)
        const next = usage(event.data.part)
        if (previous) yield* applyUsage(db, row.session_id, previous, -1)
        if (next) yield* applyUsage(db, sessionID, next)
      }),
    )
    yield* events.project(SessionEvent.AgentSwitched, (event) =>
      db
        .update(SessionTable)
        .set({ agent: event.data.agent, time_updated: DateTime.toEpochMillis(event.data.timestamp) })
        .where(eq(SessionTable.id, event.data.sessionID))
        .run()
        .pipe(Effect.orDie, Effect.andThen(run(db, event))),
    )
    yield* events.project(SessionEvent.FacultySelected, (event) =>
      db
        .update(SessionTable)
        .set({
          faculty: event.data.faculty,
          faculty_selected: true,
          time_updated: DateTime.toEpochMillis(event.data.timestamp),
        })
        .where(eq(SessionTable.id, event.data.sessionID))
        .run()
        .pipe(Effect.orDie, Effect.andThen(initializeApplied(db, event, event.data.faculty))),
    )
    yield* events.project(SessionEvent.Handoff.Started, (event) => projectHandoff(db, event))
    yield* events.project(SessionEvent.Handoff.Prepared, (event) => projectHandoff(db, event))
    yield* events.project(SessionEvent.Handoff.Failed, (event) => projectHandoff(db, event))
    yield* events.project(SessionEvent.Handoff.Completed, (event) => projectHandoff(db, event))
    yield* events.project(SessionEvent.ModelSwitched, (event) =>
      Effect.gen(function* () {
        yield* db
          .update(SessionTable)
          .set({ model: event.data.model, time_updated: DateTime.toEpochMillis(event.data.timestamp) })
          .where(eq(SessionTable.id, event.data.sessionID))
          .run()
          .pipe(Effect.orDie)
        yield* run(db, event)
      }),
    )
    yield* events.project(SessionEvent.Prompted, (event) =>
      Effect.gen(function* () {
        if (event.durable === undefined) return yield* Effect.die("Durable Session event is missing aggregate sequence")
        yield* SessionInput.projectPrompted(db, {
          id: event.data.messageID,
          sessionID: event.data.sessionID,
          prompt: event.data.prompt,
          delivery: event.data.delivery,
          timeCreated: event.data.timestamp,
          promotedSeq: event.durable.seq,
        })
        if (event.data.prompt.faculty !== undefined) {
          yield* db
            .update(SessionTable)
            .set({
              faculty: event.data.prompt.faculty,
              faculty_selected: true,
              time_updated: DateTime.toEpochMillis(event.data.timestamp),
            })
            .where(eq(SessionTable.id, event.data.sessionID))
            .run()
            .pipe(Effect.orDie)
          yield* initializeApplied(db, event, event.data.prompt.faculty)
        }
        if (event.data.prompt.model !== undefined) {
          yield* db
            .update(SessionTable)
            .set({ model: event.data.prompt.model })
            .where(eq(SessionTable.id, event.data.sessionID))
            .run()
            .pipe(Effect.orDie)
        }
        yield* run(db, event)
      }),
    )
    yield* events.project(SessionEvent.PromptAdmitted, (event) =>
      Effect.gen(function* () {
        if (event.durable === undefined) return yield* Effect.die("Durable Session event is missing aggregate sequence")
        yield* SessionInput.projectAdmitted(db, {
          admittedSeq: event.durable.seq,
          id: event.data.messageID,
          sessionID: event.data.sessionID,
          prompt: event.data.prompt,
          delivery: event.data.delivery,
          timeCreated: event.data.timestamp,
        })
      }),
    )
    yield* events.project(SessionEvent.ContextUpdated, (event) => run(db, event))
    yield* events.project(SessionEvent.Synthetic, (event) => run(db, event))
    yield* events.project(SessionEvent.Shell.Started, (event) => run(db, event))
    yield* events.project(SessionEvent.Shell.Ended, (event) => run(db, event))
    yield* events.project(SessionEvent.Step.Started, (event) => run(db, event))
    yield* events.project(SessionEvent.Step.Ended, (event) => run(db, event))
    yield* events.project(SessionEvent.Step.Failed, (event) => run(db, event))
    yield* events.project(SessionEvent.Text.Started, (event) => run(db, event))
    yield* events.project(SessionEvent.Text.Ended, (event) => run(db, event))
    yield* events.project(SessionEvent.Tool.Input.Started, (event) => run(db, event))
    yield* events.project(SessionEvent.Tool.Input.Ended, (event) => run(db, event))
    yield* events.project(SessionEvent.Tool.Called, (event) => run(db, event))
    yield* events.project(SessionEvent.Tool.Progress, (event) => run(db, event))
    yield* events.project(SessionEvent.Tool.Success, (event) => run(db, event))
    yield* events.project(SessionEvent.Tool.Failed, (event) => run(db, event))
    yield* events.project(SessionEvent.Reasoning.Started, (event) => run(db, event))
    yield* events.project(SessionEvent.Reasoning.Ended, (event) => run(db, event))
    // yield* events.project(SessionEvent.Retried, (event) => run(db, event))
    yield* events.project(SessionEvent.Compaction.Ended, (event) => run(db, event))
    yield* events.project(SessionEvent.RevertEvent.Staged, (event) =>
      db
        .update(SessionTable)
        .set({
          revert: { ...event.data.revert, files: event.data.revert.files ? [...event.data.revert.files] : undefined },
          time_updated: DateTime.toEpochMillis(event.data.timestamp),
        })
        .where(eq(SessionTable.id, event.data.sessionID))
        .run()
        .pipe(Effect.orDie, Effect.asVoid),
    )
    yield* events.project(SessionEvent.RevertEvent.Cleared, (event) =>
      db
        .update(SessionTable)
        .set({ revert: null, time_updated: DateTime.toEpochMillis(event.data.timestamp) })
        .where(eq(SessionTable.id, event.data.sessionID))
        .run()
        .pipe(Effect.orDie, Effect.asVoid),
    )
    yield* events.project(SessionEvent.RevertEvent.Committed, (event) =>
      Effect.gen(function* () {
        const boundary = yield* db
          .select({ seq: SessionMessageTable.seq })
          .from(SessionMessageTable)
          .where(
            and(
              eq(SessionMessageTable.session_id, event.data.sessionID),
              eq(SessionMessageTable.id, event.data.messageID),
            ),
          )
          .get()
          .pipe(Effect.orDie)
        if (!boundary) return yield* Effect.die(`Revert boundary message not found: ${event.data.messageID}`)
        yield* db
          .delete(SessionMessageTable)
          .where(
            and(eq(SessionMessageTable.session_id, event.data.sessionID), gt(SessionMessageTable.seq, boundary.seq)),
          )
          .run()
          .pipe(Effect.orDie)
        yield* db
          .delete(SessionInputTable)
          .where(
            and(
              eq(SessionInputTable.session_id, event.data.sessionID),
              or(gt(SessionInputTable.admitted_seq, boundary.seq), gt(SessionInputTable.promoted_seq, boundary.seq)),
            ),
          )
          .run()
          .pipe(Effect.orDie)
        const faculty = yield* facultyAtBoundary(db, event.data.sessionID, boundary.seq)
        yield* db
          .delete(SessionContextEpochTable)
          .where(eq(SessionContextEpochTable.session_id, event.data.sessionID))
          .run()
          .pipe(Effect.orDie)
        yield* db
          .update(SessionTable)
          .set({
            revert: null,
            faculty: faculty.faculty ?? null,
            faculty_selected: faculty.faculty !== undefined,
            faculty_applied: faculty.applied ?? null,
            faculty_applied_selected: faculty.applied !== undefined,
            faculty_applied_seq: faculty.appliedSeq,
            faculty_completed_handoff: faculty.completed,
            faculty_handoff: null,
            time_updated: DateTime.toEpochMillis(event.data.timestamp),
          })
          .where(eq(SessionTable.id, event.data.sessionID))
          .run()
          .pipe(Effect.orDie)
      }),
    )
  }),
)

export const node = makeGlobalNode({ name: "session-projector", layer, deps: [EventV2.node, Database.node] })
