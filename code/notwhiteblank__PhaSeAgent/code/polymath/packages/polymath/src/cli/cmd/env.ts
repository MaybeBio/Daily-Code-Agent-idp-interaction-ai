import { EOL } from "os"
import { Effect } from "effect"
import * as prompts from "@clack/prompts"
import { cmd } from "./cmd"
import { effectCmd, fail } from "../effect-cmd"

const EnvStatusCommand = effectCmd({
  command: "status [name]",
  describe: "show environment status and miniforge configuration",
  builder: (yargs) =>
    yargs.positional("name", {
      type: "string",
      describe: "faculty name (default: all known environments)",
    }),
  handler: Effect.fn("Cli.env.status")(function* (args) {
    const { Config } = yield* Effect.promise(() => import("../../config/config"))
    const { Faculty } = yield* Effect.promise(() => import("../../faculty"))
    const { FacultyEnv } = yield* Effect.promise(() => import("../../faculty/env"))
    const cfg = yield* Config.Service.use((svc) => svc.get())
    const miniforge = cfg.miniforge?.path
    if (miniforge) process.stdout.write(`miniforge: ${miniforge}` + EOL)

    const svc = yield* FacultyEnv.Service
    if (args.name !== undefined) {
      const faculty = yield* Faculty.Service.use((svc) => svc.get(args.name))
      if (!faculty) return yield* fail(`faculty "${args.name}" not found`)
      const statuses = yield* svc.status(faculty)
      if (statuses.length === 0) {
        process.stdout.write(`faculty "${args.name}" declares no environments` + EOL)
        return undefined
      }
      process.stdout.write("env  path  state" + EOL)
      for (const item of statuses) {
        process.stdout.write(`${item.env}  ${item.path}  ${item.manifest ? "installed" : "missing"}` + EOL)
      }
      return undefined
    }

    const all = yield* svc.all()
    if (all.length === 0) {
      process.stdout.write("no environments installed" + EOL)
      return undefined
    }
    process.stdout.write("env  path" + EOL)
    for (const item of all) {
      process.stdout.write(`${item.env}  ${item.path}` + EOL)
    }
    return undefined
  }),
})

const EnvRemoveCommand = effectCmd({
  command: "remove <name>",
  describe: "remove an environment directory",
  builder: (yargs) =>
    yargs
      .positional("name", { type: "string", describe: "environment name" })
      .option("yes", { type: "boolean", alias: ["y"], describe: "skip confirmation" }),
  handler: Effect.fn("Cli.env.remove")(function* (args) {
    const { FacultyEnv } = yield* Effect.promise(() => import("../../faculty/env"))
    if (args.yes !== true) {
      const ok = yield* Effect.promise(async () => {
        if (!process.stdout.isTTY) return false
        const result = await prompts.confirm({
          message: `Delete environment "${args.name}"?`,
          initialValue: false,
        })
        return !prompts.isCancel(result) && result === true
      })
      if (!ok) return yield* fail("cancelled")
    }
    yield* FacultyEnv.Service.use((svc) => svc.remove(args.name))
    process.stdout.write(`Removed ${args.name}` + EOL)
    return undefined
  }),
})

const EnvInitCommand = effectCmd({
  command: "init",
  describe: "detect a local miniforge install and save it to config",
  builder: (yargs) => yargs.option("yes", { type: "boolean", alias: ["y"], describe: "use the first detected candidate" }),
  handler: Effect.fn("Cli.env.init")(function* (args) {
    const { Config } = yield* Effect.promise(() => import("../../config/config"))
    const { Detect } = yield* Effect.promise(() => import("../../faculty/env/detect"))
    const candidates = yield* Detect.detect()
    if (candidates.length === 0) {
      return yield* fail("no miniforge install detected; install miniforge or use `polymath miniforge <path>`")
    }

    let selected = candidates[0]
    if (!args.yes && candidates.length > 1) {
      const result = yield* Effect.promise(async () =>
        prompts.select({
          message: "Multiple miniforge installs detected. Which one?",
          options: candidates.map((candidate) => ({
            value: candidate.path,
            label: `${candidate.path} (${candidate.source})`,
          })),
        }),
      )
      if (prompts.isCancel(result)) return yield* fail("cancelled")
      selected = candidates.find((candidate) => candidate.path === result) ?? candidates[0]
    }

    const cfg = yield* Config.Service.use((svc) => svc.getGlobal())
    yield* Config.Service.use((svc) => svc.updateGlobal({ ...cfg, miniforge: { path: selected.path } }))
    process.stdout.write(`miniforge configured: ${selected.path}` + EOL)
    return undefined
  }),
})

const MiniforgeSetCommand = effectCmd({
  command: "miniforge <path>",
  describe: "set the miniforge install path directly",
  builder: (yargs) =>
    yargs.positional("path", { type: "string", describe: "path to the miniforge root" }),
  handler: Effect.fn("Cli.miniforge")(function* (args) {
    const { Config } = yield* Effect.promise(() => import("../../config/config"))
    const path = args.path
    if (!path) return yield* fail("miniforge path is required")
    const cfg = yield* Config.Service.use((svc) => svc.getGlobal())
    yield* Config.Service.use((svc) => svc.updateGlobal({ ...cfg, miniforge: { path } }))
    process.stdout.write(`miniforge configured: ${path}` + EOL)
    return undefined
  }),
})

const EnvCommandGroup = cmd({
  command: "env",
  describe: "manage faculty environments",
  builder: (yargs) => yargs.command(EnvStatusCommand).command(EnvRemoveCommand).command(EnvInitCommand).demandCommand(),
  async handler() {},
})

export const EnvCommand = EnvCommandGroup
export const MiniforgeCommand = MiniforgeSetCommand
