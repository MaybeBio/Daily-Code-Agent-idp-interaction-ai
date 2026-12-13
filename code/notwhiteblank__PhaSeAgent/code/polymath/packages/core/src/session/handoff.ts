export * as SessionHandoff from "./handoff"
export { State, Prepared } from "@polymath-ai/schema/session-handoff"

import path from "path"
import { and, desc, eq, gt, lte } from "drizzle-orm"
import { DateTime, Effect, Schema, Stream } from "effect"
import { LLM, LLMEvent, Message, type LLMError, type LLMRequest } from "@polymath-ai/llm"
import { State, type Prepared } from "@polymath-ai/schema/session-handoff"
import { Database } from "../database/database"
import { EventV2 } from "../event"
import { SessionEvent } from "./event"
import { SessionMessage } from "./message"
import { SessionSchema } from "./schema"
import { SessionTable } from "./sql"
import { SessionMessageTable } from "./sql"
import { SessionInput } from "./input"
import { SessionHistory } from "./history"
import { SessionCompaction } from "./compaction"
import type { SessionPolicy } from "./policy"
import type { SessionRunnerModel } from "./runner/model"
import type { Config } from "../config"
import type { Environment } from "../environment"
import type { FSUtil } from "../fs-util"
import type { Global } from "../global"
import type { Location } from "../location"
import { Token } from "../util/token"

export class ConflictError extends Schema.TaggedErrorClass<ConflictError>()("Session.Handoff.ConflictError", {
  sessionID: SessionSchema.ID,
  handoffID: SessionMessage.ID,
}) {}

export class FailedError extends Schema.TaggedErrorClass<FailedError>()("Session.Handoff.FailedError", {
  sessionID: SessionSchema.ID,
  handoffID: SessionMessage.ID,
  phase: Schema.Literals(["summary", "note"]),
  message: Schema.String,
}) {}

type Dependencies = {
  readonly db: Database.Interface["db"]
  readonly events: EventV2.Interface
  readonly llm: { readonly stream: (request: LLMRequest) => Stream.Stream<LLMEvent, LLMError> }
  readonly models: SessionRunnerModel.Interface
  readonly fs: FSUtil.Interface
  readonly global: Global.Interface
  readonly location: Location.Interface
  readonly environments: Environment.Interface
  readonly config: readonly Config.Entry[]
}

export const make = (dependencies: Dependencies) => {
  const begin = Effect.fn("SessionHandoff.begin")(function* (input: {
    readonly session: SessionSchema.Info
    readonly policy: SessionPolicy.Selection
    readonly inputs: ReadonlyArray<SessionInput.Admitted>
    readonly boundarySeq: number
  }) {
    const current = yield* read(dependencies.db, input.session.id)
    if (current.pending) return current.pending
    const target = input.policy.faculty?.name ?? null
    if (current.applied === undefined || current.applied === target) return
    const assistant = yield* dependencies.db
      .select()
      .from(SessionMessageTable)
      .where(
        and(
          eq(SessionMessageTable.session_id, input.session.id),
          eq(SessionMessageTable.type, "assistant"),
          gt(SessionMessageTable.seq, current.appliedSeq),
          lte(SessionMessageTable.seq, input.boundarySeq),
        ),
      )
      .orderBy(desc(SessionMessageTable.seq))
      .limit(1)
      .get()
      .pipe(Effect.orDie)
    const message = assistant
      ? Schema.decodeUnknownSync(SessionMessage.Assistant)({ ...assistant.data, id: assistant.id, type: "assistant" })
      : undefined
    const policy = input.policy.faculty?.context ?? "carry"
    const state = State.make({
      id: SessionMessage.ID.create(),
      from: current.applied,
      to: target,
      policy,
      ceremony: policy !== "carry" && current.applied !== null && target !== null && message !== undefined,
      boundarySeq: input.boundarySeq,
      inputs: input.inputs.map((entry) => entry.id),
      model: message?.model,
      description: input.policy.faculty?.description,
      contextNeeds: input.policy.faculty?.context_needs,
      environments: input.policy.faculty?.environments ?? [],
      time: yield* DateTime.now,
    })
    yield* dependencies.events.publish(SessionEvent.Handoff.Started, {
      sessionID: input.session.id,
      handoff: state,
      timestamp: state.time,
    })
    return state
  })

  const finish = Effect.fn("SessionHandoff.finish")(function* (session: SessionSchema.Info, state: State) {
    const inputs = yield* Effect.forEach(state.inputs, (id) =>
      Effect.gen(function* () {
        const input = yield* SessionInput.find(dependencies.db, id)
        if (!input || input.sessionID !== session.id)
          return yield* new ConflictError({ sessionID: session.id, handoffID: state.id })
        return input
      }),
    )
    yield* SessionInput.promote(
      dependencies.db,
      dependencies.events,
      session.id,
      inputs.filter((input) => input.promotedSeq === undefined),
    )
    if (!state.ceremony) return yield* complete(dependencies.db, dependencies.events, session.id, state.id)
    const target = state.to
    if (target === null) return yield* new ConflictError({ sessionID: session.id, handoffID: state.id })
    const prepared =
      state.prepared ??
      (yield* Effect.gen(function* () {
        const model = yield* dependencies.models.resolve({ ...session, model: state.model })
        const entries = (yield* SessionHistory.entriesForRunner(dependencies.db, session.id, -1)).filter(
          (entry) => entry.seq <= state.boundarySeq,
        )
        const selected = SessionCompaction.prepareHandoff({
          entries,
          config: dependencies.config,
          policy: state.policy,
          target: {
            from: state.from ?? undefined,
            to: target,
            targetDescription: state.description,
            targetContextNeeds: state.contextNeeds,
            targetEnvironmentNames: state.environments,
          },
        })
        const inventory = yield* dependencies.environments.status(state.environments)
        const environment = inventory
          .map((item) => `${item.name} (${item.manifest ? "installed" : "missing"}; ${item.path})`)
          .join(", ")
        const prompt = `${selected.prompt}${environment ? `\n\n目标 faculty 环境：${environment}` : ""}`
        const output = Math.min(model.route.defaults.limits?.output ?? 4096, 4096)
        const limit = model.route.defaults.limits?.context
        if (limit !== undefined && Token.estimate(prompt) > limit - output)
          return yield* Effect.fail(new Error("Handoff summary exceeds the selected model's context limit"))
        const chunks: string[] = []
        yield* dependencies.llm
          .stream(
            LLM.request({
              model,
              http: {
                headers: {
                  "x-session-affinity": session.id,
                  "X-Session-Id": session.id,
                  "X-Session-Purpose": "faculty-handoff",
                },
              },
              messages: [Message.user(prompt)],
              tools: [],
              generation: { maxTokens: output },
            }),
          )
          .pipe(
            Stream.runForEach((event) => {
              if (LLMEvent.is.providerError(event)) return Effect.fail(new Error(event.message))
              if (LLMEvent.is.textDelta(event)) chunks.push(event.text)
              return Effect.void
            }),
          )
        const text = chunks.join("").trim()
        if (!text) return yield* Effect.fail(new Error("Handoff provider returned an empty summary"))
        const summary = environment
          ? `${text.replace(/^目标 faculty 环境：.*$/gm, "").trim()}\n\n目标 faculty 环境：${environment}`
          : text
        const base = dependencies.location.vcs
          ? path.join(dependencies.location.project.directory, ".polymath", "handoffs")
          : path.join(dependencies.global.data, "handoffs")
        const prepared = {
          summary,
          recent: selected.recent,
          notePath: path.join(
            base,
            encodeURIComponent(session.id),
            `${DateTime.formatIso(state.time).replace(/[:.]/g, "-")}-${state.from ?? "init"}-to-${state.to}-${state.id}.md`,
          ),
        }
        yield* dependencies.events.publish(SessionEvent.Handoff.Prepared, {
          sessionID: session.id,
          handoffID: state.id,
          prepared,
          timestamp: yield* DateTime.now,
        })
        return prepared
      }).pipe(
        Effect.mapError(
          (error) =>
            new FailedError({ sessionID: session.id, handoffID: state.id, phase: "summary", message: error.message }),
        ),
      ))
    yield* writeNote(dependencies.fs, session.id, state, prepared).pipe(
      Effect.mapError(
        (error) =>
          new FailedError({ sessionID: session.id, handoffID: state.id, phase: "note", message: error.message }),
      ),
    )
    yield* complete(dependencies.db, dependencies.events, session.id, state.id)
  })
  return {
    begin,
    finish: (session: SessionSchema.Info, state: State) =>
      finish(session, state).pipe(
        Effect.tapError((error) =>
          Effect.gen(function* () {
            yield* dependencies.events.publish(SessionEvent.Handoff.Failed, {
              sessionID: session.id,
              handoffID: state.id,
              message: error.message,
              timestamp: yield* DateTime.now,
            })
          }),
        ),
      ),
  }
}

function writeNote(fs: FSUtil.Interface, sessionID: SessionSchema.ID, state: State, prepared: Prepared) {
  const note = [
    "---",
    `session: ${JSON.stringify(sessionID)}`,
    `handoff: ${JSON.stringify(state.id)}`,
    `from: ${JSON.stringify(state.from)}`,
    `to: ${JSON.stringify(state.to)}`,
    `policy: ${JSON.stringify(state.policy)}`,
    `inputs: ${JSON.stringify(state.inputs)}`,
    "---",
    "",
    prepared.summary,
    "",
  ].join("\n")
  return Effect.gen(function* () {
    if ((yield* fs.readFileStringSafe(prepared.notePath)) === note) return
    yield* fs.ensureDir(path.dirname(prepared.notePath))
    yield* Effect.acquireUseRelease(
      Effect.sync(() => `${prepared.notePath}.${crypto.randomUUID()}.tmp`),
      (temporary) =>
        fs.writeWithDirs(temporary, note, 0o600).pipe(Effect.andThen(fs.rename(temporary, prepared.notePath))),
      (temporary) => fs.remove(temporary, { force: true }).pipe(Effect.ignore),
    )
  })
}

export const read = Effect.fn("SessionHandoff.read")(function* (
  db: Database.Interface["db"],
  sessionID: SessionSchema.ID,
) {
  const row = yield* db.select().from(SessionTable).where(eq(SessionTable.id, sessionID)).get().pipe(Effect.orDie)
  if (!row) return yield* Effect.die(`Session not found: ${sessionID}`)
  return {
    applied: row.faculty_applied_selected ? row.faculty_applied : undefined,
    appliedSeq: row.faculty_applied_seq,
    completed: row.faculty_completed_handoff ?? undefined,
    pending: row.faculty_handoff ? Schema.decodeUnknownSync(State)(row.faculty_handoff) : undefined,
  }
})

/** Serialized drains own completion; the durable identity also reconciles concurrent exact completion retries. */
export const complete = Effect.fn("SessionHandoff.complete")(function* (
  db: Database.Interface["db"],
  events: EventV2.Interface,
  sessionID: SessionSchema.ID,
  handoffID: SessionMessage.ID,
) {
  const current = yield* read(db, sessionID)
  if (current.completed === handoffID) return
  if (current.pending?.id !== handoffID) return yield* new ConflictError({ sessionID, handoffID })
  yield* events
    .publish(
      SessionEvent.Handoff.Completed,
      { sessionID, handoffID, timestamp: yield* DateTime.now },
      {
        id: EventV2.ID.make(`evt_handoff_completed_${handoffID}`),
      },
    )
    .pipe(
      Effect.catchDefect((defect) =>
        defect instanceof EventV2.InvalidDurableEventError
          ? read(db, sessionID).pipe(
              Effect.flatMap((stored) => (stored.completed === handoffID ? Effect.void : Effect.die(defect))),
            )
          : Effect.die(defect),
      ),
    )
})
