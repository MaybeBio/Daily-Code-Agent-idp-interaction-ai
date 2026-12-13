import { expect } from "bun:test"
import fs from "node:fs/promises"
import { realpathSync } from "node:fs"
import path from "node:path"
import { Deferred, Effect, Exit, Fiber, Layer, Scope } from "effect"
import { ChildProcess } from "effect/unstable/process"
import { BackgroundJob } from "@polymath-ai/core/background-job"
import { ShellJob } from "@polymath-ai/core/shell-job"
import { ShellJobContext } from "@polymath-ai/core/shell-job-context"
import { SystemContext } from "@polymath-ai/core/system-context"
import { Global } from "@polymath-ai/core/global"
import { AppProcess } from "@polymath-ai/core/process"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { tmpdir } from "./fixture/tmpdir"
import { it } from "./lib/effect"

const owner = { sessionID: "session", location: "location" }
const fixture = <A, E, R>(
  body: (directory: string) => Effect.Effect<A, E, R | ShellJob.Service | AppProcess.Service | BackgroundJob.Service>,
) =>
  Effect.acquireUseRelease(
    Effect.promise(() => tmpdir()),
    (tmp) =>
      body(realpathSync(tmp.path)).pipe(
        Effect.provide(
          AppNodeBuilder.build(LayerNode.group([ShellJob.node, AppProcess.node, BackgroundJob.node]), [
            [Global.node, Global.layerWith({ state: path.join(tmp.path, "state") })],
          ]),
        ),
      ),
    (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
  )

const start = (run: ShellJob.Start["run"], callID = "call"): ShellJob.Start => ({
  owner,
  messageID: "message",
  callID,
  identity: callID,
  workdir: "/test",
  run,
})
const result = { exit: 0, output: "done", truncated: false }

it.live("host context refresh exposes a failed job after compaction without leaking foreign jobs or output", () =>
  fixture(() => Effect.gen(function* () {
    const jobs = yield* ShellJob.Service
    const latch = yield* Deferred.make<void>()
    const job = yield* jobs.start(start(Deferred.await(latch).pipe(Effect.as({ exit: 7, output: "untrusted-output", truncated: false }))))
    yield* jobs.start({ ...start(Effect.succeed(result), "foreign"), owner: { ...owner, sessionID: "foreign" } })
    const context = ShellJobContext.make(jobs, owner)
    const initial = yield* SystemContext.initialize(context)
    expect(initial.baseline).toContain(job.id)
    expect(initial.baseline).toContain('"running"')
    expect((yield* jobs.list(owner)).length).toBe(1)
    yield* Deferred.succeed(latch, undefined)
    yield* jobs.wait(owner, job.id)
    const update = yield* SystemContext.reconcile(context, initial.snapshot)
    expect(update._tag).toBe("Updated")
    if (update._tag !== "Updated") return
    expect(update.text).toContain('"failed"')
    expect(update.text).toContain('"exit":7')
    expect(update.text).not.toContain("untrusted-output")
    expect((yield* jobs.list({ ...owner, location: "other" })).length).toBe(0)
  })),
)

it.live("managed work survives caller scope, wait limit and interrupted waiter", () =>
  fixture(() =>
    Effect.gen(function* () {
      const jobs = yield* ShellJob.Service
      const latch = yield* Deferred.make<void>()
      const job = yield* Effect.scoped(jobs.start(start(Deferred.await(latch).pipe(Effect.as(result)))))
      expect((yield* jobs.wait(owner, job.id, 1)).status).toBe("running")
      const waiter = yield* jobs.wait(owner, job.id).pipe(Effect.forkChild)
      yield* Fiber.interrupt(waiter)
      expect((yield* jobs.get(owner, job.id)).status).toBe("running")
      yield* Deferred.succeed(latch, undefined)
      expect(yield* jobs.wait(owner, job.id)).toMatchObject({ status: "completed", exit: 0, output: "done" })
    }),
  ),
)

it.live("concurrent retries and terminal retries execute once; conflicting input cannot replay", () =>
  fixture(() =>
    Effect.gen(function* () {
      const jobs = yield* ShellJob.Service
      let count = 0
      const input = start(
        Effect.sync(() => {
          count++
          return result
        }),
      )
      const copies = yield* Effect.forEach([1, 2, 3], () => jobs.start(input), { concurrency: "unbounded" })
      expect(new Set(copies.map((row) => row.id)).size).toBe(1)
      const done = yield* jobs.wait(owner, copies[0]!.id)
      expect((yield* jobs.start(input)).status).toBe("completed")
      expect(count).toBe(1)
      expect(Exit.isFailure(yield* jobs.start({ ...input, identity: "changed" }).pipe(Effect.exit))).toBe(true)
      expect(count).toBe(1)
      expect(done.output).toBe("done")
    }),
  ),
)

it.live("handles are bound to both session and Location", () =>
  fixture(() =>
    Effect.gen(function* () {
      const jobs = yield* ShellJob.Service
      const job = yield* jobs.start(start(Effect.succeed(result)))
      for (const other of [
        { ...owner, sessionID: "other" },
        { ...owner, location: "other" },
      ]) {
        for (const operation of [jobs.get(other, job.id), jobs.wait(other, job.id), jobs.cancel(other, job.id)])
          expect(Exit.isFailure(yield* operation.pipe(Effect.exit))).toBe(true)
      }
      expect((yield* jobs.wait(owner, job.id)).status).toBe("completed")
    }),
  ),
)

it.live("exit failure, timeout and execution error remain distinct from success", () =>
  fixture(() =>
    Effect.gen(function* () {
      const jobs = yield* ShellJob.Service
      for (const [call, run, status] of [
        ["nonzero", Effect.succeed({ ...result, exit: 7 }), "failed"],
        ["deadline", Effect.succeed({ output: "timeout", truncated: false, timeout: true }), "timed_out"],
        ["spawn-error", Effect.fail(new Error("unable to spawn")), "failed"],
      ] as const) {
        const job = yield* jobs.start(start(run, call))
        expect((yield* jobs.wait(owner, job.id)).status).toBe(status)
      }
    }),
  ),
)

it.live("cancel waits for cleanup and leaves other jobs alive; session stop also cleans idle jobs", () =>
  fixture(() =>
    Effect.gen(function* () {
      const jobs = yield* ShellJob.Service
      let cleaned = false
      const a = yield* jobs.start(
        start(
          Effect.never.pipe(
            Effect.ensuring(
              Effect.sleep(20).pipe(
                Effect.andThen(
                  Effect.sync(() => {
                    cleaned = true
                  }),
                ),
              ),
            ),
          ),
          "a",
        ),
      )
      const b = yield* jobs.start(start(Effect.never, "b"))
      expect((yield* jobs.cancel(owner, a.id)).status).toBe("cancelled")
      expect(cleaned).toBe(true)
      expect((yield* jobs.get(owner, b.id)).status).toBe("running")
      yield* jobs.cancelSession(owner.sessionID)
      expect((yield* jobs.get(owner, b.id)).status).toBe("cancelled")
    }),
  ),
)

it.live("host scope closure records interruption; a restarted registry never replays an orphan", () =>
  fixture((directory) =>
    Effect.gen(function* () {
      const scope = yield* Scope.make()
      const background = yield* BackgroundJob.make.pipe(Scope.provide(scope))
      const make = ShellJob.make.pipe(
        Effect.provideService(BackgroundJob.Service, background),
        Effect.provide(Global.layerWith({ state: path.join(directory, "restart") })),
      )
      const jobs = yield* make
      const input = start(Effect.never)
      const job = yield* jobs.start(input)
      yield* Scope.close(scope, Exit.void)
      expect((yield* jobs.get(owner, job.id)).status).toBe("interrupted")
      // Simulate an abrupt restart: a persisted running record, no owning process registry.
      const filename = path.join(directory, "restart", "shell-jobs", `${job.id}.json`)
      yield* Effect.promise(async () => {
        const record = JSON.parse(await fs.readFile(filename, "utf8"))
        record.status = "running"
        await fs.writeFile(filename, JSON.stringify(record))
      })
      const freshBackground = yield* BackgroundJob.make
      const recovered = yield* ShellJob.make.pipe(
        Effect.provideService(BackgroundJob.Service, freshBackground),
        Effect.provide(Global.layerWith({ state: path.join(directory, "restart") })),
      )
      let count = 0
      expect(
        (yield* recovered.start({
          ...input,
          run: Effect.sync(() => {
            count++
            return result
          }),
        })).status,
      ).toBe("interrupted")
      expect(count).toBe(0)
    }),
  ),
)

it.live("concurrent cancellation and waiting join the same real cleanup", () =>
  fixture(() =>
    Effect.gen(function* () {
      const jobs = yield* ShellJob.Service
      const cleanupStarted = yield* Deferred.make<void>()
      const cleanupRelease = yield* Deferred.make<void>()
      const job = yield* jobs.start(
        start(
          Effect.never.pipe(
            Effect.ensuring(
              Deferred.succeed(cleanupStarted, undefined).pipe(Effect.andThen(Deferred.await(cleanupRelease))),
            ),
          ),
        ),
      )
      const first = yield* jobs.cancel(owner, job.id).pipe(Effect.forkChild)
      yield* Deferred.await(cleanupStarted)
      const second = yield* jobs.cancel(owner, job.id).pipe(Effect.forkChild)
      const waiter = yield* jobs.wait(owner, job.id).pipe(Effect.forkChild)
      expect(first.pollUnsafe()).toBeUndefined()
      expect(second.pollUnsafe()).toBeUndefined()
      expect(waiter.pollUnsafe()).toBeUndefined()
      yield* Deferred.succeed(cleanupRelease, undefined)
      for (const fiber of [first, second, waiter]) expect((yield* Fiber.join(fiber)).status).toBe("cancelled")
    }),
  ),
)

it.live("real sandbox command remains alive after launch returns and exits with real output", () =>
  fixture((directory) =>
    Effect.gen(function* () {
      const jobs = yield* ShellJob.Service
      const process = yield* AppProcess.Service
      const runner = path.resolve(import.meta.dir, "../../../../services/task-shell/runner.py")
      const cache = path.join(directory, "cache"),
        temporary = path.join(directory, "tmp")
      const workspace = path.join(directory, "workspace")
      yield* Effect.promise(async () => {
        await fs.mkdir(cache)
        await fs.mkdir(temporary)
        await fs.mkdir(workspace)
        await fs.writeFile(
          path.join(directory, "profile.json"),
          JSON.stringify({ version: 1, bwrap: "/usr/bin/bwrap", workspace, cache, temporary }),
        )
      })
      const command = ChildProcess.make(
        "python3",
        [runner, path.join(directory, "profile.json"), "-c", "sleep 0.3; echo survived > completed.txt; echo finished"],
        { cwd: workspace, detached: true },
      )
      const run = process
        .run(command, { combineOutput: true, maxOutputBytes: 1024 })
        .pipe(Effect.map((row) => ({ exit: row.exitCode, output: row.output!.toString(), truncated: false })))
      const job = yield* Effect.scoped(jobs.start(start(run)))
      expect((yield* jobs.get(owner, job.id)).status).toBe("running")
      const done = yield* jobs.wait(owner, job.id)
      expect(done).toMatchObject({ status: "completed", exit: 0, output: "finished\n" })
      expect(yield* Effect.promise(() => fs.readFile(path.join(workspace, "completed.txt"), "utf8"))).toBe("survived\n")
    }),
  ),
)
