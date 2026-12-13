export * as ShellJob from "./shell-job"

import fs from "node:fs/promises"
import path from "node:path"
import { createHash, randomUUID } from "node:crypto"
import { Cause, Context, Effect, Exit, Layer, Schema, Semaphore } from "effect"
import { BackgroundJob } from "./background-job"
import { makeGlobalNode } from "./effect/app-node"
import { Global } from "./global"

export const Owner = Schema.Struct({ sessionID: Schema.String, location: Schema.String })
export type Owner = typeof Owner.Type
export const Info = Schema.Struct({
  id: Schema.String,
  owner: Owner,
  digest: Schema.String,
  workdir: Schema.String,
  status: Schema.Literals(["running", "completed", "failed", "timed_out", "cancelled", "interrupted"]),
  started_at: Schema.Number,
  completed_at: Schema.optional(Schema.Number),
  exit: Schema.optional(Schema.Number),
  output: Schema.optional(Schema.String),
  truncated: Schema.optional(Schema.Boolean),
  error: Schema.optional(Schema.String),
})
export type Info = typeof Info.Type
export type Result = { exit?: number; output: string; truncated: boolean; timeout?: boolean }
export type Start = {
  owner: Owner
  messageID: string
  callID: string
  workdir: string
  /** All execution-affecting inputs, including shell and deadline. Stored as a digest only. */
  identity: string
  run: Effect.Effect<Result, unknown>
}

export interface Interface {
  readonly start: (input: Start) => Effect.Effect<Info, Error>
  readonly get: (owner: Owner, id: string) => Effect.Effect<Info, Error>
  readonly list: (owner: Owner) => Effect.Effect<Info[], Error>
  readonly wait: (owner: Owner, id: string, timeout?: number) => Effect.Effect<Info, Error>
  readonly cancel: (owner: Owner, id: string) => Effect.Effect<Info, Error>
  readonly cancelSession: (sessionID: string) => Effect.Effect<void>
}
export class Service extends Context.Service<Service, Interface>()("@polymath/ShellJob") {}

const hash = (input: string) => createHash("sha256").update(input).digest("hex")
const io = <A>(run: () => Promise<A>) =>
  Effect.tryPromise({ try: run, catch: (error) => (error instanceof Error ? error : new Error(String(error))) })

/** Durable observation and ownership only. BackgroundJob/AppProcess remain the execution boundary. */
export const make = Effect.gen(function* () {
  const global = yield* Global.Service
  const background = yield* BackgroundJob.Service
  const directory = path.join(global.state, "shell-jobs")
  const lock = Semaphore.makeUnsafe(1)
  const cancelling = new Set<string>()
  const live = new Set<string>()
  const decode = Schema.decodeUnknownSync(Info)
  const recorded = new Set(yield* io(async () => {
    try {
      return (await fs.readdir(directory)).filter((name) => /^shell_[a-f0-9]{64}\.json$/.test(name))
    } catch (error) {
      if ((error as NodeJS.ErrnoException).code === "ENOENT") return []
      throw error
    }
  }).pipe(Effect.orDie))
  const file = (id: string) => path.join(directory, `${id}.json`)
  const read = (id: string) =>
    io(async () => {
      if (!/^shell_[a-f0-9]{64}$/.test(id)) throw new Error("Invalid shell job handle")
      try {
        return decode(JSON.parse(await fs.readFile(file(id), "utf8")))
      } catch (error) {
        if ((error as NodeJS.ErrnoException).code === "ENOENT") return undefined
        throw error
      }
    })
  const save = (info: Info) =>
    io(async () => {
      await fs.mkdir(directory, { recursive: true, mode: 0o700 })
      const temporary = `${file(info.id)}.${randomUUID()}.tmp`
      try {
        await fs.writeFile(temporary, JSON.stringify(info), { mode: 0o600, flag: "wx" })
        await fs.rename(temporary, file(info.id))
      } finally {
        await fs.rm(temporary, { force: true })
      }
      return info
    })
  const owned = Effect.fn("ShellJob.owned")(function* (owner: Owner, id: string) {
    const info = yield* read(id)
    if (!info || info.owner.sessionID !== owner.sessionID || info.owner.location !== owner.location)
      return yield* Effect.fail(new Error("Shell job not found for this session and Location"))
    return info
  })
  const reconcile = Effect.fn("ShellJob.reconcile")(function* (info: Info) {
    if (info.status !== "running" || live.has(info.id) || (yield* background.get(info.id))?.status === "running")
      return info
    // No process IDs are trusted or reattached after restart. Never replay a command here.
    return yield* save({
      ...info,
      status: "interrupted",
      completed_at: Date.now(),
      error: "Execution ownership was lost; inspect checkpoints before a new authorized run.",
    })
  })
  const get: Interface["get"] = (owner, id) =>
    lock.withPermit(
      Effect.gen(function* () {
        return yield* reconcile(yield* owned(owner, id))
      }),
    )
  const list: Interface["list"] = (owner) =>
    lock.withPermit(
      Effect.gen(function* () {
        const rows = yield* Effect.forEach(
          [...recorded],
          (name) => read(name.slice(0, -5)),
        )
        return yield* Effect.forEach(
          rows.filter((row): row is Info => row !== undefined &&
            row.owner.sessionID === owner.sessionID && row.owner.location === owner.location),
          reconcile,
        )
      }),
    )
  const start: Interface["start"] = (input) =>
    lock.withPermit(
      Effect.uninterruptible(
        Effect.gen(function* () {
          const id = `shell_${hash(JSON.stringify([input.owner.sessionID, input.owner.location, input.messageID, input.callID]))}`
          const digest = hash(input.identity)
          const previous = yield* read(id)
          if (previous) {
            if (previous.digest !== digest)
              return yield* Effect.fail(
                new Error("Shell job invocation conflicts with its original inputs; command was not replayed"),
              )
            return yield* reconcile(previous)
          }
          const initial: Info = {
            id,
            owner: input.owner,
            digest,
            workdir: input.workdir,
            status: "running",
            started_at: Date.now(),
          }
          yield* save(initial)
          recorded.add(`${id}.json`)
          live.add(id)
          const run = input.run.pipe(
            Effect.interruptible,
            // AppProcess.run closes its process scope before this finalizer records a terminal state.
            Effect.onExit((exit) =>
              lock.withPermit(
                Effect.gen(function* () {
                  const info: Info = Exit.isSuccess(exit)
                    ? {
                        ...initial,
                        status: exit.value.timeout ? "timed_out" : exit.value.exit === 0 ? "completed" : "failed",
                        ...exit.value,
                        completed_at: Date.now(),
                      }
                    : {
                        ...initial,
                        status: Cause.hasInterruptsOnly(exit.cause)
                          ? cancelling.has(id)
                            ? "cancelled"
                            : "interrupted"
                          : "failed",
                        error: Cause.hasInterruptsOnly(exit.cause)
                          ? "Execution interrupted"
                          : String(Cause.squash(exit.cause)),
                        completed_at: Date.now(),
                      }
                  yield* save(info).pipe(Effect.orDie, Effect.ensuring(Effect.sync(() => live.delete(id))))
                }),
              ),
            ),
            Effect.map((result) => result.output),
          )
          yield* background.start({
            id,
            type: "shell",
            metadata: { sessionID: input.owner.sessionID, location: input.owner.location },
            run,
          })
          return initial
        }),
      ),
    )
  const wait: Interface["wait"] = Effect.fn("ShellJob.wait")(function* (owner, id, timeout) {
    const info = yield* get(owner, id)
    if (info.status !== "running") return info
    yield* background.wait({ id, timeout })
    return yield* get(owner, id)
  })
  const cancel: Interface["cancel"] = Effect.fn("ShellJob.cancel")(function* (owner, id) {
    const info = yield* get(owner, id)
    if (info.status !== "running") return info
    return yield* Effect.uninterruptible(
      Effect.gen(function* () {
        cancelling.add(id)
        try {
          yield* background.cancel(id)
          return yield* get(owner, id)
        } finally {
          cancelling.delete(id)
        }
      }),
    )
  })
  const cancelSession: Interface["cancelSession"] = Effect.fn("ShellJob.cancelSession")(function* (sessionID) {
    for (const info of yield* background.list()) {
      if (
        info.type !== "shell" ||
        info.status !== "running" ||
        info.metadata?.sessionID !== sessionID ||
        typeof info.metadata.location !== "string"
      )
        continue
      yield* cancel({ sessionID, location: info.metadata.location }, info.id).pipe(Effect.orDie)
    }
  })
  return Service.of({ start, get, list, wait, cancel, cancelSession })
})

export const node = makeGlobalNode({
  service: Service,
  layer: Layer.effect(Service, make),
  deps: [Global.node, BackgroundJob.node],
})
