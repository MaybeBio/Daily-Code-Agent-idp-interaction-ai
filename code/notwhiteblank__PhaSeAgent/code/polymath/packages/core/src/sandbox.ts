export * as Sandbox from "./sandbox"

import fs from "fs"
import os from "os"
import path from "path"
import { Schema } from "effect"

export const Mode = Schema.Literals(["read-only", "default", "auto", "auto-full", "full-access"]).annotate({
  identifier: "Sandbox.Mode",
})
export type Mode = typeof Mode.Type

const runtimeModes = new Map<string, Mode>()

export function setRuntimeMode(scope: string, mode: Mode): void {
  runtimeModes.set(scope, mode)
}

export function getRuntimeMode(scope?: string): Mode | undefined {
  if (!scope) return undefined
  return runtimeModes.get(scope)
}

export function clearRuntimeMode(scope?: string): void {
  if (!scope) {
    runtimeModes.clear()
    return
  }
  runtimeModes.delete(scope)
}

export function resolveRuntimeMode(input: {
  sessionID?: string
  parentSessionID?: string
  directory?: string
  fallback?: Mode
}): Mode {
  if (input.sessionID) {
    const mode = runtimeModes.get(input.sessionID)
    if (mode) return mode
  }
  if (input.parentSessionID) {
    const mode = runtimeModes.get(input.parentSessionID)
    if (mode) return mode
  }
  if (input.directory) {
    const mode = runtimeModes.get(input.directory)
    if (mode) return mode
  }
  const globalMode = runtimeModes.get("global")
  if (globalMode) return globalMode
  return input.fallback ?? "default"
}

export interface WrapInput {
  readonly mode: Mode
  readonly command: string
  readonly projectRoot: string
  readonly workdir?: string
  readonly scratchDirs?: ReadonlyArray<string>
  readonly phaseagentHome?: string
  readonly appDir?: string
  readonly officialEnvDirs?: ReadonlyArray<string>
  readonly extraReadOnlyDirs?: ReadonlyArray<string>
  readonly shell?: string
  readonly bwrapPath?: string
}

export interface WrappedCommand {
  readonly ok: true
  readonly wrapped: boolean
  readonly mode: Mode
  readonly executable: string
  readonly args: ReadonlyArray<string>
  readonly command: string
  readonly cwd: string
}

export interface WrapError {
  readonly ok: false
  readonly mode: Mode
  readonly code: "BWRAP_NOT_FOUND" | "ISOLATED_ACCESS"
  readonly message: string
}

export type WrapResult = WrappedCommand | WrapError

const defaultShell = () =>
  process.platform === "win32"
    ? (process.env.COMSPEC ?? "cmd.exe")
    : fs.existsSync("/bin/bash")
      ? "/bin/bash"
      : "/bin/sh"

const defaultPhaseagentHome = () =>
  process.env.PHASEAGENT_HOME ?? path.join(os.homedir(), ".local", "share", "phaseagent")

function contains(root: string, target: string) {
  const relative = path.relative(root, target)
  return relative !== ".." && !relative.startsWith(`..${path.sep}`) && !path.isAbsolute(relative)
}

export function isIsolatedRound(projectRoot: string) {
  return Boolean(process.env.PHASEAGENT_ISOLATED_ROUND &&
    path.resolve(process.env.PHASEAGENT_ISOLATED_ROUND) === path.resolve(projectRoot))
}

export function isolatedReadOnlyPaths(phaseagentHome = defaultPhaseagentHome(), appDir = process.env.PHASEAGENT_APP_DIR) {
  return [
    "/usr", "/bin", "/sbin", "/lib", "/lib64", "/etc/ld.so.cache", "/etc/resolv.conf",
    "/etc/hosts", "/etc/nsswitch.conf", "/etc/ssl", "/etc/pki", "/etc/alternatives",
    ...["envs", "resources", "skills", "miniforge/bin", "miniforge/lib", "miniforge/share", "miniforge/.condarc"].map((entry) =>
      path.resolve(phaseagentHome, entry),
    ),
    ...(appDir ? [
      "skills", "resources", "PhaSePred/.external_envs/deepcoil", "PhaSePred/data/raw/external/phasepred_web",
    ].map((entry) =>
      path.resolve(appDir, entry),
    ) : []),
  ]
}

export function protectedRunPaths(projectRoot: string) {
  return [
    path.join(projectRoot, ".phaseagent", "traces"),
    ...(isIsolatedRound(projectRoot) ? [
      path.join(projectRoot, ".phaseagent"),
      path.join(projectRoot, "inputs"),
    ] : []),
  ]
}

export function hiddenPaths(projectRoot: string, appDir = process.env.PHASEAGENT_APP_DIR) {
  const app = appDir ? path.resolve(appDir) : undefined
  const cases = app ? path.join(app, "cases") : undefined
  const localState = process.env.PHASEAGENT_RUNTIME_STATE_DIR
  const hidden = [
    ...(app && cases ? [cases, ...["runs", "instances", "doc", "archive", ".git"].map((name) => path.join(app, name))] : []),
    ...(localState ? [path.resolve(localState)] : []),
  ]
  // A bind below an empty cases mount restores only the active case.
  return hidden.filter((dir) => !contains(dir, projectRoot) || (dir === cases && dir !== projectRoot))
}

export function hostEnvironmentPaths(phaseagentHome = defaultPhaseagentHome(), canonical = false) {
  const home = os.homedir()
  const entries = [
    ...["miniforge3", "miniconda3", "anaconda3", ".conda", ".cache"].map((entry) => path.join(home, entry)),
    path.join(path.dirname(phaseagentHome), "conda"),
  ]
  const targets = entries.flatMap((entry) => {
    try {
      const resolved = fs.realpathSync(entry)
      return canonical ? [resolved] : [entry, resolved]
    } catch {
      return canonical ? [] : [entry]
    }
  })
  return [...new Set(targets)].filter((entry) => !contains(entry, phaseagentHome) &&
    !targets.some((parent) => parent !== entry && contains(parent, entry) && !contains(parent, phaseagentHome)))
}

export function sharedReadOnlyPaths(phaseagentHome = defaultPhaseagentHome(), appDir = process.env.PHASEAGENT_APP_DIR) {
  return [
    ...["resources", "data", "datalake", "skills", "envs", "faculties", "config.json"].map((name) =>
      path.resolve(phaseagentHome, name),
    ),
    ...(appDir
      ? ["resources", "data", "datalake", "skills", "PhaSePred", "phaseagent"].map((name) => path.resolve(appDir, name))
      : []),
    ...(process.env.PHASEAGENT_DATALAKE_ROOT ? [path.resolve(process.env.PHASEAGENT_DATALAKE_ROOT)] : []),
  ]
}

export function findBubblewrap(explicitPath?: string): string | undefined {
  if (explicitPath) {
    return fs.existsSync(explicitPath) ? explicitPath : undefined
  }
  return Bun.which("bwrap") ?? undefined
}

export function checkAvailability(explicitPath?: string) {
  const executable = findBubblewrap(explicitPath)
  return {
    available: Boolean(executable),
    executable,
  }
}

export function buildBwrapArgs(input: Omit<WrapInput, "bwrapPath">): ReadonlyArray<string> {
  const shell = input.shell ?? defaultShell()
  const workdir = path.resolve(input.workdir ?? input.projectRoot)
  const rawProjectRoot = path.resolve(input.projectRoot)
  // Never bind filesystem root "/" as a writable project directory when outside a git/project root.
  const projectRoot = rawProjectRoot === path.parse(rawProjectRoot).root ? workdir : rawProjectRoot
  const phaseagentHome = path.resolve(input.phaseagentHome ?? defaultPhaseagentHome())
  const officialEnvs = input.officialEnvDirs?.length
    ? input.officialEnvDirs.map((dir) => path.resolve(dir))
    : [path.join(phaseagentHome, "envs")]

  // Mount host filesystem read-only as the base layer, mount /proc and /tmp before projectRoot so /tmp/* projects are not shadowed.
  const isolated = isIsolatedRound(projectRoot)
  const args: string[] = [
    ...(isolated ? [] : ["--ro-bind", "/", "/"]),
    "--proc", "/proc", "--tmpfs", "/tmp",
  ]
  if (isolated) {
    for (const entry of isolatedReadOnlyPaths(phaseagentHome, input.appDir)) {
      if (fs.existsSync(entry)) args.push("--ro-bind", entry, entry)
    }
  }
  const hidden = isolated ? [] : [
    ...hiddenPaths(projectRoot, input.appDir),
    ...hostEnvironmentPaths(phaseagentHome, true).filter((entry) => !contains(entry, projectRoot)),
  ]
  // Masks containing the project must precede its bind. Other masks follow it,
  // including when the application repository itself is the work directory.
  for (const dir of hidden) {
    if (contains(dir, projectRoot) && fs.existsSync(dir)) args.push("--tmpfs", dir)
  }

  if (input.mode === "read-only") {
    args.push("--ro-bind", projectRoot, projectRoot)
  }

  if (input.mode === "default" || input.mode === "auto" || input.mode === "auto-full") {
    args.push("--bind", projectRoot, projectRoot)
    if (!isolated && fs.existsSync(phaseagentHome)) {
      const hostCache = path.join(phaseagentHome, "cache")
      try {
        fs.mkdirSync(hostCache, { recursive: true })
        args.push("--bind", hostCache, "/tmp/phaseagent-cache")
      } catch {
        // Fall back to ephemeral /tmp/phaseagent-cache if phaseagentHome is not writable on host.
      }
    }
    const writableScratch = input.scratchDirs ?? []
    for (const dir of writableScratch) {
      const resolved = path.resolve(dir)
      if (!fs.existsSync(resolved) || (isolated && !contains(projectRoot, resolved))) continue
      args.push("--bind", resolved, resolved)
    }
  }
  for (const dir of hidden) {
    if (!contains(dir, projectRoot) && fs.existsSync(dir)) args.push("--tmpfs", dir)
  }

  // Bind /dev and essential host character devices after directory binds so no mount shadows /dev with nodev.
  args.push("--dev", "/dev")
  for (const dev of ["/dev/urandom", "/dev/random", "/dev/null", "/dev/zero"]) {
    if (fs.existsSync(dev)) {
      args.push("--dev-bind", dev, dev)
    }
  }
  try {
    for (const entry of fs.readdirSync("/dev")) {
      if (entry.startsWith("nvidia")) {
        const nvidiaDev = path.join("/dev", entry)
        args.push("--dev-bind", nvidiaDev, nvidiaDev)
      }
    }
  } catch {
    // Ignore if /dev enumeration is restricted
  }
  if (fs.existsSync("/dev/dri")) {
    args.push("--dev-bind", "/dev/dri", "/dev/dri")
  }
  args.push("--unshare-pid", "--die-with-parent")

  // Re-bind official environment pools and extra RO dirs as read-only after writable binds to prevent mutation.
  for (const envDir of officialEnvs) {
    if (!fs.existsSync(envDir)) continue
    args.push("--ro-bind", envDir, envDir)
  }
  for (const dir of new Set(isolated ? [] : [
    ...sharedReadOnlyPaths(phaseagentHome, input.appDir),
    ...(input.extraReadOnlyDirs ?? []),
  ])) {
    const resolved = path.resolve(dir)
    if (!fs.existsSync(resolved) || officialEnvs.includes(resolved)) continue
    if (hidden.some((mask) => contains(resolved, mask) || contains(mask, resolved))) continue
    args.push("--ro-bind", resolved, resolved)
  }
  for (const protectedPath of protectedRunPaths(projectRoot)) {
    if (fs.existsSync(protectedPath)) args.push("--ro-bind", protectedPath, protectedPath)
  }

  args.push("--chdir", workdir, "--", shell, "-c", input.command)
  return args
}

export function wrapCommand(input: WrapInput): WrapResult {
  const shell = input.shell ?? defaultShell()
  const cwd = path.resolve(input.workdir ?? input.projectRoot)

  if (input.mode === "full-access") {
    if (isIsolatedRound(input.projectRoot))
      return { ok: false, mode: input.mode, code: "ISOLATED_ACCESS", message: "Isolated rounds require the sandbox." }
    return {
      ok: true,
      wrapped: false,
      mode: input.mode,
      executable: shell,
      args: ["-c", input.command],
      command: input.command,
      cwd,
    }
  }

  const bwrap = findBubblewrap(input.bwrapPath)
  if (!bwrap) {
    return {
      ok: false,
      mode: input.mode,
      code: "BWRAP_NOT_FOUND",
      message: `bubblewrap (bwrap) binary not found; cannot enforce '${input.mode}' OS sandbox boundary.`,
    }
  }

  return {
    ok: true,
    wrapped: true,
    mode: input.mode,
    executable: bwrap,
    args: buildBwrapArgs(input),
    command: input.command,
    cwd,
  }
}
