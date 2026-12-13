import { expect } from "bun:test"
import fs from "node:fs/promises"
import path from "node:path"
import { Effect, Layer } from "effect"
import { Config } from "@polymath-ai/core/config"
import { Global } from "@polymath-ai/core/global"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Location } from "@polymath-ai/core/location"
import { PermissionV2 } from "@polymath-ai/core/permission"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { BashTool } from "@polymath-ai/core/tool/bash"
import { BashJobTool } from "@polymath-ai/core/tool/bash-job"
import { ToolRegistry } from "@polymath-ai/core/tool/registry"
import { ToolOutputStore } from "@polymath-ai/core/tool-output-store"
import { location } from "./fixture/location"
import { tmpdir } from "./fixture/tmpdir"
import { it } from "./lib/effect"
import { settleTool, toolIdentity } from "./lib/tool"

const sessionID = SessionV2.ID.make("ses_managed_shell_test")
const invocation = (name: string, input: unknown, id: string, session = sessionID) => ({
  sessionID: session,
  ...toolIdentity,
  call: { type: "tool-call" as const, name, input, id },
})
const fixture = <A, E>(
  body: (
    registry: ToolRegistry.Interface,
    directory: string,
    requests: PermissionV2.AssertInput[],
  ) => Effect.Effect<A, E>,
  deny = false,
) =>
  Effect.acquireUseRelease(
    Effect.promise(() => tmpdir()),
    (tmp) => {
      const requests: PermissionV2.AssertInput[] = []
      const permission = Layer.succeed(
        PermissionV2.Service,
        PermissionV2.Service.of({
          assert: (input) =>
            Effect.sync(() => {
              requests.push(input)
            }).pipe(Effect.andThen(deny ? Effect.fail(new PermissionV2.BlockedError({ rules: [] })) : Effect.void)),
          ask: () => Effect.die("unused"),
          reply: () => Effect.die("unused"),
          get: () => Effect.die("unused"),
          forSession: () => Effect.die("unused"),
          list: () => Effect.die("unused"),
        }),
      )
      return ToolRegistry.Service.use((registry) => body(registry, tmp.path, requests)).pipe(
        Effect.provide(
          AppNodeBuilder.build(
            LayerNode.group([ToolRegistry.node, ToolRegistry.toolsNode, BashTool.node, BashJobTool.node]),
            [
              [Location.node, Layer.succeed(Location.Service, location({ directory: AbsolutePath.make(tmp.path) }))],
              [PermissionV2.node, permission],
              [Config.node, Layer.succeed(Config.Service, { entries: () => Effect.succeed([]) })],
              [Global.node, Global.layerWith({ state: path.join(tmp.path, "state") })],
              [ToolOutputStore.node, ToolOutputStore.nodeWithoutConfig],
            ],
          ),
        ),
      )
    },
    (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
  )
const handle = (settled: Effect.Success<ReturnType<typeof settleTool>>) => {
  const output = settled.output?.structured as { job?: { id: string } }
  expect(output.job?.id).toMatch(/^shell_[a-f0-9]+$/)
  return output.job!.id
}

it.live("canonical Bash launch and control retain real execution, approval metadata and owner boundaries", () =>
  fixture((registry, _directory, requests) =>
    Effect.gen(function* () {
      const id = handle(
        yield* settleTool(
          registry,
          invocation("bash", { command: "sleep 0.2; echo actual-result", background: true, timeout: 900000 }, "start"),
        ),
      )
      expect(requests[0]).toMatchObject({ action: "bash", metadata: { background: true, timeout: 900000 } })
      const other = yield* settleTool(
        registry,
        invocation("bash_job", { id, action: "cancel" }, "other", SessionV2.ID.make("ses_other")),
      )
      expect(other.result.type).toBe("error")
      const waiting = yield* settleTool(
        registry,
        invocation("bash_job", { id, action: "wait", wait_ms: 1 }, "short-wait"),
      )
      expect(waiting.output?.structured).toMatchObject({ status: "running" })
      const done = yield* settleTool(registry, invocation("bash_job", { id, action: "wait" }, "wait"))
      expect(done.output?.structured).toMatchObject({ id, status: "completed", exit: 0 })
      expect(JSON.stringify(done.result)).toContain("actual-result")
      expect(done.output?.structured).not.toHaveProperty("owner")
    }),
  ),
)

it.live("rejected background launch creates neither process nor output", () =>
  fixture(
    (registry, directory) =>
      Effect.gen(function* () {
        const rejected = yield* settleTool(
          registry,
          invocation("bash", { command: "touch must-not-exist", background: true }, "denied"),
        )
        expect(rejected.result.type).toBe("error")
        expect(yield* Effect.promise(() => awaitExists(path.join(directory, "must-not-exist")))).toBe(false)
      }),
    true,
  ),
)

const awaitExists = (filename: string) =>
  fs.access(filename).then(
    () => true,
    () => false,
  )

it.live("real exit failure and deadline do not become successful jobs", () =>
  fixture((registry) =>
    Effect.gen(function* () {
      for (const [call, command, timeout, status] of [
        ["failure", "echo failed; exit 9", 5000, "failed"],
        ["timeout", "sleep 30", 25, "timed_out"],
      ] as const) {
        const id = handle(yield* settleTool(registry, invocation("bash", { command, timeout, background: true }, call)))
        const done = yield* settleTool(registry, invocation("bash_job", { id, action: "wait" }, `${call}-wait`))
        expect(done.output?.structured).toMatchObject({ status })
      }
    }),
  ),
)

it.live("cancel returns only after the actual shell process exits", () =>
  fixture((registry, directory) =>
    Effect.gen(function* () {
      const id = handle(
        yield* settleTool(
          registry,
          invocation("bash", { command: "echo $$ > shell.pid; sleep 30", background: true }, "cancel-start"),
        ),
      )
      const pidfile = path.join(directory, "shell.pid")
      yield* Effect.promise(async () => {
        for (let attempt = 0; attempt < 100 && !(await awaitExists(pidfile)); attempt++) await Bun.sleep(10)
      })
      const pid = Number(yield* Effect.promise(() => fs.readFile(pidfile, "utf8")))
      const cancelled = yield* settleTool(registry, invocation("bash_job", { id, action: "cancel" }, "cancel"))
      expect(cancelled.output?.structured).toMatchObject({ status: "cancelled" })
      let alive = false
      try {
        process.kill(pid, 0)
        alive = true
      } catch {}
      expect(alive).toBe(false)
    }),
  ),
)
