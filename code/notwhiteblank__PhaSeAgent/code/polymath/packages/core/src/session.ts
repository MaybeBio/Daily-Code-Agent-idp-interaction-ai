export * as SessionV2 from "./session"
export * from "./session/schema"

import { DateTime, Effect, Layer, Schema, Context, Stream } from "effect"
import { ListAnchor } from "@polymath-ai/schema/session"
import { and, asc, desc, eq, gt, inArray, like, lt, or, sql, type SQL } from "drizzle-orm"
import { ProjectV2 } from "./project"
import { WorkspaceV2 } from "./workspace"
import { ModelV2 } from "./model"
import { Location } from "./location"
import { SessionMessage } from "./session/message"
import { Prompt } from "./session/prompt"
import { PromptInput } from "@polymath-ai/schema/prompt-input"
import { EventV2 } from "./event"
import { Database } from "./database/database"
import { SessionProjector } from "./session/projector"
import { SessionMessageTable, SessionTable } from "./session/sql"
import { SessionSchema } from "./session/schema"
import { AbsolutePath, PositiveInt, RelativePath } from "./schema"
import { AgentV2 } from "./agent"
import { SessionV1 } from "./v1/session"
import { InstallationVersion } from "./installation/version"
import { Slug } from "./util/slug"
import { ProjectTable } from "./project/sql"
import path from "path"
import { fromRow, legacyFromRow } from "./session/info"
import { BackgroundJob } from "./background-job"
import { ShellJob } from "./shell-job"
import { SessionRunner } from "./session/runner/index"
import { SessionStore } from "./session/store"
import { SessionExecution } from "./session/execution"
import { makeGlobalNode } from "./effect/app-node"
import { LocationServiceMap } from "./location-service-map"
import { MessageDecodeError, NotFoundError } from "./session/error"
import { KeyedMutex } from "./effect/keyed-mutex"
import { SessionEvent } from "./session/event"
import { SessionInput } from "./session/input"
import { Snapshot } from "./snapshot"
import { SessionRevert } from "./session/revert"
import { Revert } from "@polymath-ai/schema/revert"
import { FSUtil } from "./fs-util"
import { SessionDurable } from "@polymath-ai/schema/durable-event-manifest"

export const RevertState = Revert.State
export type RevertState = Revert.State

// get project -> project.locations
//
// get all sessions
//

// - by project
//   - by subpath
// - by workspace (home is special)

export { ListAnchor }

const ListInputBase = {
  workspaceID: WorkspaceV2.ID.pipe(Schema.optional),
  search: Schema.String.pipe(Schema.optional),
  limit: PositiveInt.pipe(Schema.optional),
  order: Schema.Literals(["asc", "desc"]).pipe(Schema.optional),
  anchor: ListAnchor.pipe(Schema.optional),
}

const ListDirectoryInput = Schema.Struct({
  ...ListInputBase,
  directory: AbsolutePath,
})

const ListProjectInput = Schema.Struct({
  ...ListInputBase,
  project: ProjectV2.ID,
  subpath: RelativePath.pipe(Schema.optional),
})

const ListAllInput = Schema.Struct(ListInputBase)

export const ListInput = Schema.Union([ListDirectoryInput, ListProjectInput, ListAllInput])
export type ListInput = typeof ListInput.Type

type CreateInput = {
  id?: SessionSchema.ID
  parentID?: SessionSchema.ID
  title?: string
  agent?: AgentV2.ID
  faculty?: string | null
  permissions?: SessionSchema.Info["permissions"]
  model?: ModelV2.Ref
  location: Location.Ref
}

type CompactInput = {
  sessionID: SessionSchema.ID
  prompt?: Prompt
}

export class OperationUnavailableError extends Schema.TaggedErrorClass<OperationUnavailableError>()(
  "Session.OperationUnavailableError",
  {
    operation: Schema.Literals(["move", "shell", "skill", "switchAgent", "compact", "wait"]),
  },
) {}

export class ParentLocationMismatchError extends Schema.TaggedErrorClass<ParentLocationMismatchError>()(
  "Session.ParentLocationMismatchError",
  { parentID: SessionSchema.ID },
) {
  override get message() {
    return `Child Session must use the same Location as parent ${this.parentID}`
  }
}

export class ContextUpdateError extends Schema.TaggedErrorClass<ContextUpdateError>()("Session.ContextUpdateError", {
  message: Schema.String,
}) {}

export { ContextSnapshotDecodeError, MessageDecodeError, NotFoundError } from "./session/error"

export const PromptConflictError = SessionInput.PromptConflictError
export type PromptConflictError = SessionInput.PromptConflictError
export const MessageNotFoundError = SessionRevert.MessageNotFoundError
export type MessageNotFoundError = SessionRevert.MessageNotFoundError

export type Error =
  | NotFoundError
  | MessageDecodeError
  | OperationUnavailableError
  | PromptConflictError
  | ParentLocationMismatchError

export interface Interface {
  readonly list: (input?: ListInput) => Effect.Effect<SessionSchema.Info[]>
  readonly create: (
    input: CreateInput,
  ) => Effect.Effect<SessionSchema.Info, NotFoundError | ParentLocationMismatchError>
  readonly get: (sessionID: SessionSchema.ID) => Effect.Effect<SessionSchema.Info, NotFoundError>
  readonly rename: (input: {
    sessionID: SessionSchema.ID
    title: string
  }) => Effect.Effect<SessionSchema.Info, NotFoundError>
  readonly remove: (sessionID: SessionSchema.ID) => Effect.Effect<void, NotFoundError>
  readonly messages: (input: {
    sessionID: SessionSchema.ID
    limit?: number
    order?: "asc" | "desc"
    cursor?: {
      id: SessionMessage.ID
      direction: "previous" | "next"
    }
  }) => Effect.Effect<SessionMessage.Message[], NotFoundError | MessageDecodeError>
  readonly message: (input: {
    sessionID: SessionSchema.ID
    messageID: SessionMessage.ID
  }) => Effect.Effect<SessionMessage.Message | undefined>
  readonly context: (
    sessionID: SessionSchema.ID,
  ) => Effect.Effect<SessionMessage.Message[], NotFoundError | MessageDecodeError>
  readonly updateContext: (input: {
    sessionID: SessionSchema.ID
    id: SessionMessage.ID
    text: string
  }) => Effect.Effect<void, NotFoundError | ContextUpdateError>
  readonly events: (input: {
    sessionID: SessionSchema.ID
    after?: number
  }) => Stream.Stream<SessionEvent.DurableEvent, NotFoundError>
  readonly history: (input: {
    sessionID: SessionSchema.ID
    after?: number
    limit: number
  }) => Effect.Effect<{ events: ReadonlyArray<SessionEvent.DurableEvent>; hasMore: boolean }, NotFoundError>
  readonly switchAgent: (input: { sessionID: SessionSchema.ID; agent: string }) => Effect.Effect<void, NotFoundError>
  readonly switchModel: (input: {
    sessionID: SessionSchema.ID
    model: ModelV2.Ref
  }) => Effect.Effect<void, NotFoundError>
  readonly prompt: (input: {
    id?: SessionMessage.ID
    sessionID: SessionSchema.ID
    prompt: PromptInput.Prompt
    delivery?: SessionInput.Delivery
    resume?: boolean
  }) => Effect.Effect<SessionInput.Admitted, NotFoundError | PromptConflictError>
  readonly shell: (input: {
    id?: EventV2.ID
    sessionID: SessionSchema.ID
    command: string
    resume?: boolean
  }) => Effect.Effect<void, OperationUnavailableError>
  readonly skill: (input: {
    id?: EventV2.ID
    sessionID: SessionSchema.ID
    skill: string
    resume?: boolean
  }) => Effect.Effect<void, OperationUnavailableError>
  readonly compact: (input: CompactInput) => Effect.Effect<void, NotFoundError | OperationUnavailableError>
  readonly wait: (id: SessionSchema.ID) => Effect.Effect<void, NotFoundError | SessionRunner.RunError>
  readonly active: Effect.Effect<ReadonlySet<SessionSchema.ID>>
  readonly resume: (sessionID: SessionSchema.ID) => Effect.Effect<void, NotFoundError | SessionRunner.RunError>
  readonly interrupt: (sessionID: SessionSchema.ID) => Effect.Effect<void>
  readonly revert: {
    readonly stage: (input: {
      sessionID: SessionSchema.ID
      messageID: SessionMessage.ID
      files?: boolean
    }) => Effect.Effect<Revert.State, NotFoundError | MessageNotFoundError | Snapshot.Error>
    readonly clear: (sessionID: SessionSchema.ID) => Effect.Effect<void, NotFoundError | Snapshot.Error>
    readonly commit: (sessionID: SessionSchema.ID) => Effect.Effect<void, NotFoundError>
  }
}

export class Service extends Context.Service<Service, Interface>()("@polymath/v2/Session") {}

const layer = Layer.effect(
  Service,
  Effect.gen(function* () {
    const database = yield* Database.Service
    const db = database.db
    const events = yield* EventV2.Service
    const projects = yield* ProjectV2.Service
    const execution = yield* SessionExecution.Service
    const store = yield* SessionStore.Service
    const locations = yield* LocationServiceMap.Service
    const locks = KeyedMutex.makeUnsafe<SessionSchema.ID>()
    const background = yield* BackgroundJob.Service
    const shellJobs = yield* ShellJob.Service
    const decodeMessage = Schema.decodeUnknownEffect(SessionMessage.Message)
    const isDurableSessionEvent = Schema.is(SessionEvent.Durable)
    const decode = (row: typeof SessionMessageTable.$inferSelect) =>
      decodeMessage({ ...row.data, id: row.id, type: row.type }).pipe(
        Effect.mapError(
          () =>
            new MessageDecodeError({
              sessionID: SessionSchema.ID.make(row.session_id),
              messageID: SessionMessage.ID.make(row.id),
            }),
        ),
      )

    const result = Service.of({
      create: Effect.fn("V2Session.create")(function* (input) {
        const sessionID = input.id ?? SessionSchema.ID.create()
        return yield* locks.withLock(sessionID)(
          Effect.gen(function* () {
            const recorded = yield* store.get(sessionID)
            if (recorded) return recorded
            if (input.parentID !== undefined) {
              const parent = yield* result.get(input.parentID)
              if (
                parent.location.directory !== input.location.directory ||
                parent.location.workspaceID !== input.location.workspaceID
              )
                return yield* new ParentLocationMismatchError({ parentID: input.parentID })
            }
            const project = yield* projects.resolve(input.location.directory)
            yield* db
              .insert(ProjectTable)
              .values({ id: project.id, worktree: project.directory, vcs: project.vcs?.type, sandboxes: [] })
              .onConflictDoNothing()
              .run()
              .pipe(Effect.orDie)
            const now = Date.now()
            const info = SessionV1.SessionInfo.make({
              id: sessionID,
              slug: Slug.create(),
              version: InstallationVersion,
              projectID: project.id,
              directory: input.location.directory,
              path: path.relative(project.directory, input.location.directory).replaceAll("\\", "/"),
              workspaceID: input.location.workspaceID ? WorkspaceV2.ID.make(input.location.workspaceID) : undefined,
              parentID: input.parentID,
              title: input.title ?? `New session - ${new Date(now).toISOString()}`,
              agent: input.agent,
              faculty: input.faculty ?? undefined,
              facultySelected: input.faculty === undefined ? undefined : true,
              permission: input.permissions?.map((rule) => ({
                permission: rule.action,
                pattern: rule.resource,
                action: rule.effect,
              })),
              model: input.model
                ? {
                    id: ModelV2.ID.make(input.model.id),
                    providerID: input.model.providerID,
                    variant: input.model.variant,
                  }
                : undefined,
              cost: 0,
              tokens: { input: 0, output: 0, reasoning: 0, cache: { read: 0, write: 0 } },
              time: { created: now, updated: now },
            })
            const projected = yield* events
              .publish(SessionV1.Event.Created, { sessionID, info }, { location: input.location })
              .pipe(
                Effect.as({ type: "created" } as const),
                Effect.catchDefect((defect) => {
                  if (!(defect instanceof SessionProjector.SessionAlreadyProjected)) {
                    return Effect.die(defect)
                  }
                  // Concurrent creation lost the projection race. The existing Session identity wins.
                  return store
                    .get(sessionID)
                    .pipe(
                      Effect.flatMap((session) =>
                        session ? Effect.succeed({ type: "existing", session } as const) : Effect.die(defect),
                      ),
                    )
                }),
              )
            if (projected.type === "existing") return projected.session
            // TODO: Restore recorded sessions onto replacement synchronized workspaces in a future API slice.
            return yield* result.get(sessionID).pipe(Effect.orDie)
          }),
        )
      }),
      get: Effect.fn("V2Session.get")(function* (sessionID) {
        const session = yield* store.get(sessionID)
        if (!session) return yield* new NotFoundError({ sessionID })
        return session
      }),
      list: Effect.fn("V2Session.list")(function* (input = {}) {
        const direction = input.anchor?.direction ?? "next"
        const requestedOrder = input.order ?? "desc"
        const order = direction === "previous" ? (requestedOrder === "asc" ? "desc" : "asc") : requestedOrder
        const sortColumn = SessionTable.time_created
        const conditions: SQL[] = []
        if ("directory" in input) conditions.push(eq(SessionTable.directory, input.directory))
        if (input.workspaceID) conditions.push(eq(SessionTable.workspace_id, input.workspaceID))
        if ("project" in input) conditions.push(eq(SessionTable.project_id, input.project))
        if (input.search) conditions.push(like(SessionTable.title, `%${input.search}%`))
        if (input.anchor) {
          conditions.push(
            order === "asc"
              ? or(
                  gt(sortColumn, input.anchor.time),
                  and(eq(sortColumn, input.anchor.time), gt(SessionTable.id, input.anchor.id)),
                )!
              : or(
                  lt(sortColumn, input.anchor.time),
                  and(eq(sortColumn, input.anchor.time), lt(SessionTable.id, input.anchor.id)),
                )!,
          )
        }
        const query = db
          .select()
          .from(SessionTable)
          .where(conditions.length > 0 ? and(...conditions) : undefined)
          .orderBy(
            order === "asc" ? asc(sortColumn) : desc(sortColumn),
            order === "asc" ? asc(SessionTable.id) : desc(SessionTable.id),
          )
        const rows = yield* (input.limit === undefined ? query.all() : query.limit(input.limit).all()).pipe(
          Effect.orDie,
        )
        return (direction === "previous" ? rows.toReversed() : rows).map((row) => fromRow(row))
      }),
      messages: Effect.fn("V2Session.messages")(function* (input) {
        yield* result.get(input.sessionID)
        const direction = input.cursor?.direction ?? "next"
        const requestedOrder = input.order ?? "desc"
        const order = direction === "previous" ? (requestedOrder === "asc" ? "desc" : "asc") : requestedOrder
        const anchor = input.cursor
          ? yield* db
              .select({ seq: SessionMessageTable.seq })
              .from(SessionMessageTable)
              .where(
                and(eq(SessionMessageTable.session_id, input.sessionID), eq(SessionMessageTable.id, input.cursor.id)),
              )
              .get()
              .pipe(Effect.orDie)
          : undefined
        if (input.cursor && !anchor) return []
        const boundary = anchor
          ? order === "asc"
            ? gt(SessionMessageTable.seq, anchor.seq)
            : lt(SessionMessageTable.seq, anchor.seq)
          : undefined
        const where = boundary
          ? and(eq(SessionMessageTable.session_id, input.sessionID), boundary)
          : eq(SessionMessageTable.session_id, input.sessionID)
        const query = db
          .select()
          .from(SessionMessageTable)
          .where(where)
          .orderBy(order === "asc" ? asc(SessionMessageTable.seq) : desc(SessionMessageTable.seq))
        const rows = yield* (input.limit === undefined ? query.all() : query.limit(input.limit).all()).pipe(
          Effect.orDie,
        )
        return yield* Effect.forEach(direction === "previous" ? rows.toReversed() : rows, decode)
      }),
      message: Effect.fn("V2Session.message")(function* (input) {
        const stored = yield* store.message(input.messageID)
        return stored?.sessionID === input.sessionID ? stored.message : undefined
      }),
      context: Effect.fn("V2Session.context")(function* (sessionID) {
        yield* result.get(sessionID)
        return yield* store.context(sessionID)
      }),
      updateContext: Effect.fn("V2Session.updateContext")(
        function* (input) {
          yield* result.get(input.sessionID)
          if (!input.text.trim()) return yield* new ContextUpdateError({ message: "Context text must not be empty" })
          const stored = yield* store.message(input.id)
          if (stored) {
            if (
              stored.sessionID === input.sessionID &&
              stored.message.type === "system" &&
              stored.message.source === "host" &&
              stored.message.text === input.text
            )
              return
            return yield* new ContextUpdateError({ message: `Context message ID conflicts: ${input.id}` })
          }
          if (yield* SessionInput.find(db, input.id))
            return yield* new ContextUpdateError({ message: `Context message ID conflicts: ${input.id}` })
          if ((yield* execution.active).has(input.sessionID))
            return yield* new ContextUpdateError({ message: "Context updates require an idle Session" })
          yield* events
            .publish(SessionEvent.ContextUpdated, {
              sessionID: input.sessionID,
              messageID: input.id,
              timestamp: yield* DateTime.now,
              text: input.text,
              source: "host",
            })
            .pipe(
              Effect.catchDefect((defect) =>
                defect instanceof SessionInput.LifecycleConflict
                  ? new ContextUpdateError({ message: `Context message ID conflicts: ${input.id}` })
                  : Effect.die(defect),
              ),
            )
        },
        (effect, input) => locks.withLock(input.sessionID)(effect),
      ),
      events: (input) =>
        Stream.unwrap(
          result
            .get(input.sessionID)
            .pipe(Effect.as(events.durable({ aggregateID: input.sessionID, after: input.after }))),
        ).pipe(Stream.filter((event): event is SessionEvent.DurableEvent => isDurableSessionEvent(event))),
      history: Effect.fn("V2Session.history")(function* (input) {
        yield* result.get(input.sessionID)
        return yield* EventV2.readAggregate(db, {
          ...input,
          aggregateID: input.sessionID,
          manifest: SessionDurable,
        })
      }),
      prompt: Effect.fn("V2Session.prompt")(
        (input) =>
          Effect.uninterruptible(
            Effect.gen(function* () {
              yield* result.get(input.sessionID)
              const prompt = resolvePrompt(input.prompt)
              const messageID = input.id ?? SessionMessage.ID.create()
              const delivery = input.delivery ?? "steer"
              const admitted = yield* SessionInput.admitExact(db, events, {
                id: messageID,
                sessionID: input.sessionID,
                prompt,
                delivery,
              })
              if (input.resume !== false) yield* execution.wake(admitted.sessionID)
              return admitted
            }),
          ),
        (effect, input) => locks.withLock(input.sessionID)(effect),
      ),
      rename: Effect.fn("V2Session.rename")(
        function* (input) {
          const current = yield* result.get(input.sessionID)
          if (current.title === input.title) return current
          yield* events.publish(SessionEvent.TitleChanged, {
            ...input,
            timestamp: yield* DateTime.now,
          })
          return yield* result.get(input.sessionID)
        },
        (effect, input) => locks.withLock(input.sessionID)(effect),
      ),
      remove: Effect.fn("V2Session.remove")(function* (sessionID) {
        yield* result.get(sessionID)
        // UNION deduplicates malformed historical parent cycles as well as ordinary descendants.
        const descendants = yield* db
          .all<{ id: SessionSchema.ID }>(
            sql`
          WITH RECURSIVE descendants(id) AS (
            SELECT id FROM session WHERE id = ${sessionID}
            UNION
            SELECT session.id FROM session JOIN descendants ON session.parent_id = descendants.id
          ) SELECT id FROM descendants
        `,
          )
          .pipe(Effect.orDie)
        yield* descendants
          .map((row) => row.id)
          .sort()
          .reduceRight(
            (effect, id) => locks.withLock(id)(effect),
            Effect.gen(function* () {
              yield* result.get(sessionID)
              const rows = yield* db
                .select()
                .from(SessionTable)
                .where(
                  inArray(
                    SessionTable.id,
                    descendants.map((row) => row.id),
                  ),
                )
                .all()
                .pipe(Effect.orDie)
              yield* Effect.forEach(rows, (row) => execution.interrupt(row.id), {
                concurrency: "unbounded",
                discard: true,
              })
              const targets = new Set<string>(rows.map((row) => row.id))
              yield* Effect.forEach([...targets], (id) => shellJobs.cancelSession(id), { discard: true })
              yield* Effect.forEach(
                (yield* background.list()).filter(
                  (job) =>
                    job.status === "running" &&
                    [
                      job.id,
                      job.metadata?.sessionId,
                      job.metadata?.parentSessionId,
                      job.metadata?.sessionID,
                      job.metadata?.parentSessionID,
                    ].some((id) => typeof id === "string" && targets.has(id)),
                ),
                (job) => background.cancel(job.id),
                { concurrency: "unbounded", discard: true },
              )
              yield* Effect.forEach(
                [...rows.filter((row) => row.id !== sessionID), ...rows.filter((row) => row.id === sessionID)],
                (row) =>
                  Effect.gen(function* () {
                    const current = yield* db
                      .select()
                      .from(SessionTable)
                      .where(eq(SessionTable.id, row.id))
                      .get()
                      .pipe(Effect.orDie)
                    if (!current) return
                    yield* events.publish(SessionV1.Event.Deleted, { sessionID: row.id, info: legacyFromRow(current) })
                    yield* events.remove(row.id)
                  }),
                { discard: true },
              )
            }),
          )
      }, Effect.uninterruptible),
      shell: Effect.fn("V2Session.shell")(function* () {
        return yield* new OperationUnavailableError({ operation: "shell" })
      }),
      skill: Effect.fn("V2Session.skill")(function* () {
        return yield* new OperationUnavailableError({ operation: "skill" })
      }),
      switchAgent: Effect.fn("V2Session.switchAgent")(
        function* (input) {
          yield* result.get(input.sessionID)
          yield* events.publish(SessionEvent.AgentSwitched, {
            sessionID: input.sessionID,
            messageID: SessionMessage.ID.create(),
            timestamp: yield* DateTime.now,
            agent: input.agent,
          })
        },
        (effect, input) => locks.withLock(input.sessionID)(effect),
      ),
      switchModel: Effect.fn("V2Session.switchModel")(
        function* (input) {
          const session = yield* result.get(input.sessionID)
          if (
            session.model?.providerID === input.model.providerID &&
            session.model.id === input.model.id &&
            (session.model.variant ?? "default") === (input.model.variant ?? "default")
          )
            return
          yield* events.publish(SessionEvent.ModelSwitched, {
            sessionID: input.sessionID,
            messageID: SessionMessage.ID.create(),
            timestamp: yield* DateTime.now,
            model: input.model,
          })
        },
        (effect, input) => locks.withLock(input.sessionID)(effect),
      ),
      compact: Effect.fn("V2Session.compact")(function* (input) {
        yield* result.get(input.sessionID)
        return yield* new OperationUnavailableError({ operation: "compact" })
      }),
      wait: Effect.fn("V2Session.wait")(function* (sessionID) {
        yield* result.get(sessionID)
        yield* execution.wait(sessionID)
      }),
      active: execution.active,
      resume: Effect.fn("V2Session.resume")(function* (sessionID) {
        const join = yield* locks.withLock(sessionID)(
          Effect.gen(function* () {
            yield* result.get(sessionID)
            return yield* execution.begin(sessionID)
          }),
        )
        yield* join
      }),
      interrupt: Effect.fn("V2Session.interrupt")(function* (sessionID) {
        const descendants = yield* db
          .all<{ id: SessionSchema.ID }>(
            sql`
          WITH RECURSIVE descendants(id) AS (
            SELECT id FROM session WHERE id = ${sessionID}
            UNION
            SELECT session.id FROM session JOIN descendants ON session.parent_id = descendants.id
          ) SELECT id FROM descendants
        `,
          )
          .pipe(Effect.orDie)
        // An idle child can still own compute. Explicit interruption, unlike a wait limit,
        // stops both session execution and its managed processes.
        for (const id of new Set([sessionID, ...descendants.map((row) => row.id)])) {
          yield* locks.withLock(id)(
            Effect.uninterruptible(
              Effect.gen(function* () {
                yield* execution.interrupt(id)
                yield* shellJobs.cancelSession(id)
              }),
            ),
          )
        }
      }),
      revert: {
        stage: Effect.fn("V2Session.revert.stage")(
          function* (input) {
            const session = yield* result.get(input.sessionID)
            return yield* SessionRevert.stage({ session, messageID: input.messageID, files: input.files }).pipe(
              Effect.provideService(Database.Service, database),
              Effect.provideService(EventV2.Service, events),
              Effect.provide(locations.get(session.location)),
            )
          },
          (effect, input) => locks.withLock(input.sessionID)(effect),
        ),
        clear: Effect.fn("V2Session.revert.clear")(
          function* (sessionID) {
            const session = yield* result.get(sessionID)
            yield* SessionRevert.clear(session).pipe(
              Effect.provideService(EventV2.Service, events),
              Effect.provide(locations.get(session.location)),
            )
          },
          (effect, sessionID) => locks.withLock(sessionID)(effect),
        ),
        commit: Effect.fn("V2Session.revert.commit")(
          function* (sessionID) {
            const session = yield* result.get(sessionID)
            yield* SessionRevert.commit(session).pipe(Effect.provideService(EventV2.Service, events))
          },
          (effect, sessionID) => locks.withLock(sessionID)(effect),
        ),
      },
    })

    return result
  }),
)

const resolvePrompt = (input: PromptInput.Prompt) =>
  Prompt.make({
    text: input.text,
    faculty: input.faculty,
    model: input.model,
    agents: input.agents,
    files: input.files?.map((file) => {
      const dataMime = file.uri.match(/^data:([^;,]+)[;,]/i)?.[1]
      const target = URL.canParse(file.uri) ? new URL(file.uri).pathname : (file.name ?? file.uri)
      return {
        ...file,
        mime: dataMime ?? (target.endsWith("/") ? "application/x-directory" : FSUtil.mimeType(target)),
      }
    }),
  })

export const node = makeGlobalNode({
  service: Service,
  layer: layer.pipe(Layer.orDie),
  deps: [
    Database.node,
    EventV2.node,
    ProjectV2.node,
    SessionExecution.node,
    SessionStore.node,
    BackgroundJob.node,
    ShellJob.node,
    LocationServiceMap.node,
    SessionProjector.node,
  ],
})
