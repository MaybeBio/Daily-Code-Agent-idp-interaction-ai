import fs from "fs/promises"
import os from "os"
import path from "path"
import { run } from "@polymath-ai/tui"
import { TuiConfig } from "@polymath-ai/tui/config"
import { Effect } from "effect"
import { ConfigPhaseagent } from "@polymath-ai/core/config/phaseagent"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { Global } from "@polymath-ai/core/global"
import { createEmbeddedTransport, type EmbeddedTransport } from "./services/embedded"

export interface RunTuiOptions {
  readonly faculty?: string
  readonly scratch?: boolean
  readonly tag?: string
  readonly sessionID?: string
  readonly auto?: boolean
  readonly fullAuto?: boolean
  readonly sandbox?: string
}

export function runTui(
  options?: RunTuiOptions,
  transportOverride?: Partial<EmbeddedTransport> & { readonly url: string },
) {
  const config = TuiConfig.resolve({}, { terminalSuspend: false })
  return Effect.scoped(
    Effect.gen(function* () {
      const directory = options?.scratch
        ? process.env.PHASEAGENT_SCRATCH_DIR?.trim() ||
          (yield* Effect.promise(() => fs.mkdtemp(path.join(os.tmpdir(), "phaseagent-scratch-"))))
        : process.env.PHASEAGENT_CWD?.trim() || process.cwd()
      if (options?.scratch && !process.env.PHASEAGENT_SCRATCH_DIR) {
        process.env.PHASEAGENT_SCRATCH_DIR = directory
      }
      if (!process.env.POLYMATH_DB || !process.env.POLYMATH_LOG_FILE) {
        const projectRoot = options?.scratch
          ? undefined
          : yield* Effect.promise(() => ConfigPhaseagent.findProjectRoot(directory))
        const runtimeRoot = projectRoot ? path.join(projectRoot, ".phaseagent") : options?.scratch ? directory : Global.Path.state
        if (!process.env.POLYMATH_DB) {
          process.env.POLYMATH_DB = path.join(runtimeRoot, "state", "polymath.db")
        }
        if (!process.env.POLYMATH_LOG_FILE) {
          process.env.POLYMATH_LOG_FILE = path.join(runtimeRoot, "logs", "runtime.log")
        }
      }
      const transport = transportOverride ?? (yield* createEmbeddedTransport())
      return yield* run({
        url: transport.url,
        headers: transport.headers,
        fetch: transport.fetch ?? gracefulFetch,
        args: {
          ...(options?.faculty ? { faculty: options.faculty } : {}),
          ...(options?.sessionID ? { sessionID: options.sessionID } : {}),
          ...(options?.auto ? { auto: true } : {}),
          ...(options?.fullAuto ? { fullAuto: true } : {}),
          ...(options?.sandbox
            ? { sandbox: options.sandbox as "read-only" | "default" | "auto" | "auto-full" | "full-access" }
            : {}),
        },
        directory,
        config,
        pluginHost: {
          async start(input) {
            input.runtime.setupSlots(input.api)
          },
          async dispose() {},
        },
      }).pipe(Effect.provide(AppNodeBuilder.build(Global.node)))
    }),
  )
}

const legacyDefaults: Record<string, unknown> = {
  "/config/providers": { providers: [], default: {} },
  "/provider": { all: [], default: {}, connected: [] },
  "/agent": [],
  "/config": {},
}

const gracefulFetch = Object.assign(
  async (input: RequestInfo | URL, init?: RequestInit) => {
    const response = await fetch(input, init)
    if (response.status !== 404) return response
    const fallback = legacyDefaults[new URL(input instanceof Request ? input.url : input).pathname]
    if (fallback === undefined) return response
    return Response.json(fallback)
  },
  { preconnect: fetch.preconnect },
)
