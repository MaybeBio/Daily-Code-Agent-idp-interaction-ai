export * as Environment from "./environment"

import fsSync from "fs"
import path from "path"
import { Context, Effect, Layer, Schema } from "effect"
import { Config } from "./config"
import { makeLocationNode } from "./effect/app-node"
import { FSUtil } from "./fs-util"
import { Global } from "./global"

export const Name = Schema.String.check(Schema.isPattern(/^[A-Za-z0-9][A-Za-z0-9._-]*$/))

export type Tier = "global" | "project" | "scratch"

export interface Status {
  readonly name: string
  readonly tier: Tier
  readonly path: string
  readonly exists: boolean
  readonly manifest: string | undefined
}

export interface WrapOptions {
  readonly phaseagentHome?: string
  readonly projectID?: string
  readonly tier?: Tier
  readonly mambaPath?: string
  readonly rcFile?: string
  readonly prefix?: string
  readonly rLibsUser?: string
}

export interface WrappedCommand {
  readonly command: string
  readonly prefix: string
  readonly tier: Tier
  readonly env: Record<string, string>
}

export class InvalidNameError extends Schema.TaggedErrorClass<InvalidNameError>()("Environment.InvalidNameError", {
  name: Schema.String,
}) {}

export interface Interface {
  readonly home: string
  readonly manager: string | undefined
  readonly status: (
    names?: ReadonlyArray<string>,
    projectID?: string,
  ) => Effect.Effect<ReadonlyArray<Status>, InvalidNameError>
  readonly remove: (
    name: string,
    options?: { readonly tier?: Tier; readonly projectID?: string },
  ) => Effect.Effect<void, InvalidNameError | FSUtil.Error>
  readonly wrapCommand: (
    command: string,
    envName: string,
    options?: WrapOptions,
  ) => Effect.Effect<WrappedCommand, InvalidNameError>
}

export class Service extends Context.Service<Service, Interface>()("@polymath/Environment") {}

export function resolveHome(homeDir = Global.Path.home, phaseagentHome = process.env.PHASEAGENT_HOME) {
  const trimmed = phaseagentHome?.trim()
  if (trimmed) return path.resolve(trimmed)
  return path.join(homeDir, ".local", "share", "phaseagent")
}

export function resolvePaths(phaseagentHome?: string, projectID?: string) {
  const home = resolveHome(Global.Path.home, phaseagentHome)
  const miniforge = path.join(home, "miniforge")
  return {
    home,
    miniforge,
    rcFile: path.join(miniforge, ".condarc"),
    pkgs: path.join(home, "pkgs"),
    globalEnvs: path.join(home, "envs"),
    projectEnvs: projectID ? path.join(home, "project-envs", projectID) : undefined,
    scratchEnvs: path.join(home, "scratch-envs"),
  }
}

function shellQuote(value: string) {
  return `'${value.replaceAll("'", `'\\''`)}'`
}

function resolvePrefixSync(envName: string, options: WrapOptions) {
  const paths = resolvePaths(options.phaseagentHome, options.projectID)
  if (options.prefix) return { tier: options.tier ?? ("global" as const), prefix: options.prefix }
  if (options.tier === "scratch") return { tier: "scratch" as const, prefix: path.join(paths.scratchEnvs, envName) }
  if (options.tier === "project" && paths.projectEnvs)
    return { tier: "project" as const, prefix: path.join(paths.projectEnvs, envName) }
  if (options.tier === "global") return { tier: "global" as const, prefix: path.join(paths.globalEnvs, envName) }

  const scratchPrefix = path.join(paths.scratchEnvs, envName)
  if (fsSync.existsSync(scratchPrefix)) return { tier: "scratch" as const, prefix: scratchPrefix }
  if (paths.projectEnvs) {
    const projectPrefix = path.join(paths.projectEnvs, envName)
    if (fsSync.existsSync(projectPrefix)) return { tier: "project" as const, prefix: projectPrefix }
  }
  return { tier: "global" as const, prefix: path.join(paths.globalEnvs, envName) }
}

export function wrapCommand(command: string, envName: string, options: WrapOptions = {}): WrappedCommand {
  if (!Schema.is(Name)(envName)) throw new InvalidNameError({ name: envName })
  const paths = resolvePaths(options.phaseagentHome, options.projectID)
  const resolved = resolvePrefixSync(envName, options)
  const mamba = options.mambaPath ?? path.join(paths.miniforge, "bin", "mamba")
  const rcFile = options.rcFile ?? paths.rcFile
  const defaultRLib = path.join(resolved.prefix, "r-lib")
  const rLibsUser = options.rLibsUser ?? (fsSync.existsSync(defaultRLib) ? defaultRLib : path.join(resolved.prefix, "lib", "R", "library"))

  const deepcoilCandidates = [
    process.env.DEEPCOIL_ENV_PREFIX?.trim(),
    path.join(paths.home, "resources", "phasepred", "envs", "deepcoil"),
    process.env.PHASEAGENT_APP_DIR
      ? path.join(process.env.PHASEAGENT_APP_DIR, "PhaSePred", ".external_envs", "deepcoil")
      : undefined,
  ].filter((candidate): candidate is string => Boolean(candidate))
  const deepcoilPrefix = deepcoilCandidates.find((candidate) => fsSync.existsSync(candidate))
  const mobidbCandidate = path.join(resolved.prefix, "opt", "mobidb-lite-src")
  const mobidbSrc = process.env.IDR_MOBIDBLITE_SRC?.trim() || (fsSync.existsSync(mobidbCandidate) ? mobidbCandidate : undefined)

  const appDir = process.env.PHASEAGENT_APP_DIR?.trim() || undefined
  const condensateRes =
    process.env.PHASEAGENT_CONDENSATE_RESOURCES?.trim() ||
    (appDir ? path.join(appDir, "resources", "condensate-tools.json") : undefined)
  const condensateFallback =
    appDir ? path.join(appDir, "resources", "execution", "condensate-tools.json") : undefined
  const resolvedCondensate = [condensateRes, condensateFallback].find(
    (candidate): candidate is string => Boolean(candidate && fsSync.existsSync(candidate)),
  )
  const cacheRoot = "/tmp/phaseagent-cache"
  const env: Record<string, string> = {
    PHASEAGENT_HOME: paths.home,
    ...(appDir ? { PHASEAGENT_APP_DIR: appDir } : {}),
    ...(resolvedCondensate ? { PHASEAGENT_CONDENSATE_RESOURCES: resolvedCondensate } : {}),
    MAMBA_ROOT_PREFIX: paths.miniforge,
    CONDA_PKGS_DIRS: paths.pkgs,
    CONDA_REGISTER_ENVS: "false",
    CONDARC: rcFile,
    MAMBARC: rcFile,
    PIP_CONFIG_FILE: "/dev/null",
    PYTHONNOUSERSITE: "1",
    XDG_CACHE_HOME: cacheRoot,
    MPLCONFIGDIR: `${cacheRoot}/matplotlib`,
    NUMBA_CACHE_DIR: `${cacheRoot}/numba`,
    R_USER_CACHE_DIR: `${cacheRoot}/R`,
    XDG_DATA_HOME: path.join(paths.home, "resources"),
    PHASEAGENT_RESOURCES_ROOT: path.join(paths.home, "resources"),
    PHASEAGENT_DATALAKE_ROOT: path.join(paths.home, "resources", "datalake"),
    ...(deepcoilPrefix ? { DEEPCOIL_ENV_PREFIX: deepcoilPrefix } : {}),
    ...(mobidbSrc ? { IDR_MOBIDBLITE_SRC: mobidbSrc } : {}),
    R_LIBS_USER: rLibsUser,
  }

  const exports = Object.entries(env)
    .map(([key, value]) => `${key}=${shellQuote(value)}`)
    .join(" ")
  const innerShell = fsSync.existsSync("/bin/bash") ? "/bin/bash" : "/bin/sh"
  const cacheInit = `mkdir -p ${shellQuote(`${cacheRoot}/mamba/proc`)} ${shellQuote(`${cacheRoot}/matplotlib`)} ${shellQuote(`${cacheRoot}/numba`)} ${shellQuote(`${cacheRoot}/R`)}`
  const wrapped = `${cacheInit} && ${exports} ${shellQuote(mamba)} run -p ${shellQuote(resolved.prefix)} ${innerShell} -c ${shellQuote(command)}`

  return {
    command: wrapped,
    prefix: resolved.prefix,
    tier: resolved.tier,
    env,
  }
}

const layer = Layer.effect(
  Service,
  Effect.gen(function* () {
    const fs = yield* FSUtil.Service
    const global = yield* Global.Service
    const config = yield* Config.Service
    const home = resolveHome(global.home)
    const paths = resolvePaths(home)
    const configured = Config.latest(yield* config.entries(), "miniforge")?.path
    const expanded = configured?.startsWith("~/") ? path.join(global.home, configured.slice(2)) : configured
    const manager = expanded ?? path.join(paths.miniforge, "bin", "mamba")

    const resolveTierRoot = (tier: Tier, projectID?: string) => {
      if (tier === "scratch") return paths.scratchEnvs
      if (tier === "project" && projectID) return path.join(home, "project-envs", projectID)
      return paths.globalEnvs
    }

    const contained = Effect.fn("Environment.contained")(function* (baseRoot: string, filepath: string, name: string) {
      if (!(yield* fs.existsSafe(filepath))) return
      const [base, target] = yield* Effect.all([fs.realPath(baseRoot), fs.realPath(filepath)]).pipe(
        Effect.mapError(() => new InvalidNameError({ name })),
      )
      if (!FSUtil.contains(base, target)) return yield* new InvalidNameError({ name })
    })

    const resolveForRead = Effect.fn("Environment.resolveForRead")(function* (name: string, projectID?: string) {
      if (!Schema.is(Name)(name)) return yield* new InvalidNameError({ name })
      const tiers: Array<readonly [Tier, string]> = [
        ["scratch", paths.scratchEnvs],
        ...(projectID ? ([["project", path.join(home, "project-envs", projectID)]] as const) : []),
        ["global", paths.globalEnvs],
      ]
      for (const [tier, root] of tiers) {
        const candidate = path.join(root, name)
        if (yield* fs.isDir(candidate)) return { tier, root, directory: candidate }
      }
      return { tier: "global" as const, root: paths.globalEnvs, directory: path.join(paths.globalEnvs, name) }
    })

    return Service.of({
      home,
      manager,
      status: Effect.fn("Environment.status")(function* (names, projectID) {
        const selected =
          names ??
          (yield* fs.readDirectoryEntries(paths.globalEnvs).pipe(Effect.catch(() => Effect.succeed([]))))
            .filter((entry) => entry.type === "directory")
            .map((entry) => entry.name)
            .toSorted()
        return yield* Effect.forEach(
          selected,
          (name) =>
            Effect.gen(function* () {
              const resolved = yield* resolveForRead(name, projectID)
              yield* contained(resolved.root, resolved.directory, name)
              yield* contained(resolved.root, path.join(resolved.directory, ".env-manifest.md"), name)
              return {
                name,
                tier: resolved.tier,
                path: resolved.directory,
                exists: yield* fs.isDir(resolved.directory),
                manifest: yield* fs
                  .readFileStringSafe(path.join(resolved.directory, ".env-manifest.md"))
                  .pipe(Effect.catch(() => Effect.succeed(undefined))),
              }
            }),
          { concurrency: "unbounded" },
        )
      }),
      remove: Effect.fn("Environment.remove")(function* (name, options) {
        if (!Schema.is(Name)(name)) return yield* new InvalidNameError({ name })
        const root = resolveTierRoot(options?.tier ?? "global", options?.projectID)
        const directory = path.join(root, name)
        if (!(yield* fs.existsSafe(directory))) return
        // Shared environment removal must not follow a link outside its owning root.
        yield* contained(root, directory, name)
        yield* fs.remove(directory, { recursive: true, force: true })
      }),
      wrapCommand: Effect.fn("Environment.wrapCommand")(function* (command, envName, options) {
        if (!Schema.is(Name)(envName)) return yield* new InvalidNameError({ name: envName })
        return wrapCommand(command, envName, {
          phaseagentHome: home,
          mambaPath: manager,
          ...options,
        })
      }),
    })
  }),
)

export const node = makeLocationNode({ service: Service, layer, deps: [FSUtil.node, Global.node, Config.node] })
