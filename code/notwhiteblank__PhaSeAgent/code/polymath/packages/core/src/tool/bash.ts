export * as BashTool from "./bash"

import fsSync from "fs"
import path from "path"
import { ToolFailure } from "@polymath-ai/llm"
import { Duration, Effect, Layer, Schema } from "effect"
import { ChildProcess } from "effect/unstable/process"
import { Config } from "../config"
import { ConfigPhaseagent } from "../config/phaseagent"
import { makeLocationNode } from "../effect/app-node"
import { Environment } from "../environment"
import { FSUtil } from "../fs-util"
import { LocationMutation } from "../location-mutation"
import { AppProcess } from "../process"
import { PermissionV2 } from "../permission"
import { Location } from "../location"
import { Sandbox } from "../sandbox"
import { SessionStore } from "../session/store"
import { ShellJob } from "../shell-job"
import { PositiveInt } from "../schema"
import { ToolRegistry } from "./registry"
import { Tool } from "./tool"
import { Tools } from "./tools"

export const name = "bash"
export const DEFAULT_TIMEOUT_MS = 2 * 60 * 1_000
export const MAX_TIMEOUT_MS = 10 * 60 * 1_000
export const MAX_CAPTURE_BYTES = 1024 * 1024

export const JobOutput = Schema.Struct({
  id: ShellJob.Info.fields.id,
  status: ShellJob.Info.fields.status,
  started_at: ShellJob.Info.fields.started_at,
  completed_at: ShellJob.Info.fields.completed_at,
  exit: ShellJob.Info.fields.exit,
  truncated: ShellJob.Info.fields.truncated,
  error: ShellJob.Info.fields.error,
})
export const jobOwner = (context: Tool.Context, location: Location.Interface): ShellJob.Owner => ({
  sessionID: context.sessionID,
  location: JSON.stringify([
    location.directory,
    location.workspaceID ?? null,
    location.project.id,
    location.project.directory,
  ]),
})

export const Input = Schema.Struct({
  command: Schema.String.annotate({ description: "Shell command string to execute" }),
  workdir: Schema.String.pipe(Schema.optional).annotate({
    description:
      "Working directory. Defaults to the active Faculty's configured workdir, otherwise the Location. Explicit relative paths resolve from the Location.",
  }),
  env: Schema.String.pipe(Schema.optional).annotate({
    description:
      "Optional authorized PhaSeAgent environment pool name (e.g., llps-cpu, bio-core) to execute the command inside.",
  }),
  background: Schema.Boolean.pipe(Schema.optional).annotate({
    description:
      "Run the foreground command as a host-managed job; returns a handle for bash_job. Do not add nohup, setsid, or &.",
  }),
  timeout: PositiveInt.pipe(Schema.optional).annotate({
    description: `Total execution timeout in milliseconds. Foreground defaults to ${DEFAULT_TIMEOUT_MS}, maximum ${MAX_TIMEOUT_MS}. Background has no default deadline; set timeout explicitly when needed.`,
  }),
})

const StructuredOutput = Schema.Struct({
  exit: Schema.Number.pipe(Schema.optional),
  truncated: Schema.Boolean,
  timeout: Schema.Boolean.pipe(Schema.optional),
  job: JobOutput.pipe(Schema.optional),
})

const Output = Schema.Struct({
  ...StructuredOutput.fields,
  output: Schema.String,
  warnings: Schema.Array(Schema.String).pipe(Schema.optional),
})

type Output = typeof Output.Type

const defaultShell = () =>
  process.platform === "win32" ? (process.env.COMSPEC ?? "cmd.exe") : fsSync.existsSync("/bin/bash") ? "/bin/bash" : "/bin/sh"

const modelOutput = (output: Output) => {
  if (output.job)
    return `Managed shell job ${output.job.id}: ${output.job.status}. Await this computation with bash_job {"action":"wait","id":"${output.job.id}"}; omit wait_ms to await actual completion. Do not start a sleep/tail job to observe it. Starting a job does not mean the calculation completed.`
  const warnings = output.warnings?.length
    ? `\n\nWarnings:\n${output.warnings.map((warning) => `- ${warning}`).join("\n")}`
    : ""
  if (output.timeout) return `${warnings.trimStart()}${warnings ? "\n\n" : ""}Command timed out before completion.`
  return `${warnings.trimStart()}${warnings ? "\n\n" : ""}Command exited with code ${output.exit}.`
}

const isTimeout = (error: AppProcess.AppProcessError) =>
  error.cause instanceof Error && error.cause.message === "Timed out"

/**
 * Minimal V2 core shell boundary. Keep parity debt visible without pulling the
 * legacy shell runtime into core.
 */
// TODO: Port tree-sitter bash / PowerShell parser-based approval reduction.
// TODO: Port BashArity reusable command-prefix approvals.
// TODO: Replace token-based command-argument external-directory advisories with parser-based detection.
// TODO: Restore PowerShell and cmd-specific invocation/path handling on Windows.
// TODO: Add plugin shell.env environment augmentation once V2 plugin hooks exist.
// TODO: Add durable/live progress metadata streaming for long-running commands once V2 tool invocation progress context is wired.
// TODO: Add HTTP background-job observation only after durable status, restart recovery, and authorization are defined.
// TODO: Revisit process-group cleanup and platform coverage with shell-specific tests if current AppProcess semantics do not fully cover it.
// TODO: Revisit binary output handling if stdout/stderr decoding is text-only.
// TODO: Stream full shell output into managed storage while retaining only a bounded in-memory preview.

const shellTokens = (command: string) => command.match(/(?:[^\s"']+|"[^"]*"|'[^']*')+/g) ?? []
const unquote = (value: string) => value.replace(/^(['"])(.*)\1$/, "$2")
const externalCommandDirectories = Effect.fn("BashTool.externalCommandDirectories")(function* (
  fs: FSUtil.Interface,
  command: string,
  cwd: string,
) {
  const directories = new Set<string>()
  for (const token of shellTokens(command)) {
    const value = unquote(token).replace(/[;,|&]+$/, "")
    if (!path.isAbsolute(value)) continue
    const resolved = yield* fs.resolve(value)
    if (FSUtil.contains(cwd, resolved)) continue
    directories.add(yield* fs.resolve(path.dirname(resolved)))
  }
  return [...directories]
})

const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const tools = yield* Tools.Service
    const mutation = yield* LocationMutation.Service
    const fs = yield* FSUtil.Service
    const appProcess = yield* AppProcess.Service
    const config = yield* Config.Service
    const permission = yield* PermissionV2.Service
    const jobs = yield* ShellJob.Service
    const location = yield* Location.Service
    const sessions = yield* SessionStore.Service

    yield* tools
      .register({
        [name]: Tool.make({
          description: `Execute one shell command through the configured shell and its sandbox. The active Location is the default working directory. Relative workdir values resolve from that Location. The active sandbox controls external directory access. Foreground timeout defaults to ${DEFAULT_TIMEOUT_MS} ms, maximum ${MAX_TIMEOUT_MS} ms. For longer calculations use background:true and keep the calculation in the foreground of its shell: the host retains execution and returns a job handle. Use bash_job wait to await real completion without sleep/poll loops. Shell-detached children (nohup, setsid, &) may die when the command's sandbox PID namespace closes; they are not managed jobs. A launched process or shell exit alone does not prove research outputs are complete. Background jobs have no default deadline, stop on explicit session interruption or host shutdown, and are never automatically replayed after restart. PhaSeAgent environments: pass env="<pool>" (e.g., env: "llps-cpu") to run domain/scientific commands and inspect pools with faculty_env(action="status"); never run conda activate or source activate, never scan personal host directories for legacy Conda environments, and never run pip install or conda install inside official read-only environment pools.`,
          input: Input,
          output: Output,
          structured: StructuredOutput,
          toStructuredOutput: ({ output }) => ({
            truncated: output.truncated,
            ...(output.exit === undefined ? {} : { exit: output.exit }),
            ...(output.timeout === undefined ? {} : { timeout: output.timeout }),
            ...(output.job === undefined ? {} : { job: output.job }),
          }),
          toModelOutput: ({ output }) => [
            { type: "text", text: output.output },
            { type: "text", text: modelOutput(output) },
          ],
          execute: (input, context) =>
            Effect.gen(function* () {
              if (!input.background && input.timeout !== undefined && input.timeout > MAX_TIMEOUT_MS)
                return yield* Effect.fail(
                  new Error(
                    `Foreground timeout cannot exceed ${MAX_TIMEOUT_MS}; use background:true for longer calculations`,
                  ),
                )
              const source = {
                type: "tool" as const,
                messageID: context.assistantMessageID,
                callID: context.toolCallID,
              }
              const entries = yield* config.entries()
              const shell = Config.latest(entries, "shell") ?? defaultShell()
              const projectRoot =
                (yield* Effect.promise(() => ConfigPhaseagent.findProjectRoot(location.directory))) ?? location.directory
              const session = yield* sessions.get(context.sessionID)
              const faculty = context.policy?.faculty
              const environment = input.env ?? faculty?.default_environment
              const authorizedEnvs = faculty?.environments
              if (
                environment &&
                (input.env === undefined || authorizedEnvs?.length) &&
                !authorizedEnvs?.includes(environment)
              ) {
                return yield* Effect.fail(new Error(`Environment "${environment}" is not authorized for this Faculty`))
              }
              const sandboxMode = Sandbox.resolveRuntimeMode({
                sessionID: context.sessionID,
                parentSessionID: session?.parentID,
                directory: projectRoot,
                fallback: Config.latest(entries, "sandbox"),
              })
              const permissionMode: PermissionV2.ModeContext = {
                mode: sandboxMode,
                projectRoot,
                authorizedEnvs: context.policy?.faculty?.environments,
              }

              const defaultWorkdir = input.workdir === undefined ? context.policy?.workdir : undefined
              const scratch = defaultWorkdir !== undefined && context.policy?.faculty?.workdir?.policy === "scratch"
              if (scratch) {
                yield* permission.assert({
                  action: name,
                  resources: [input.command],
                  save: [input.command],
                  metadata: {
                    workdir: defaultWorkdir,
                    background: input.background === true,
                    timeout: input.timeout ?? (input.background ? null : DEFAULT_TIMEOUT_MS),
                    ...(environment ? { env: environment } : {}),
                  },
                  sessionID: context.sessionID,
                  agent: context.agent,
                  policy: context.policy,
                  mode: permissionMode,
                  source,
                })
                const directory = yield* mutation.resolve({ path: defaultWorkdir, kind: "directory" })
                if (directory.externalDirectory)
                  yield* permission.assert({
                    action: "external_directory",
                    resources: [path.join(directory.canonical, "*").replaceAll("\\", "/")],
                    sessionID: context.sessionID,
                    agent: context.agent,
                    policy: context.policy,
                    source,
                  })
                yield* fs.ensureDir(directory.canonical)
              }
              const target = yield* mutation.resolve({
                path: input.workdir ?? context.policy?.workdir ?? ".",
                kind: "directory",
              })
              const external = target.externalDirectory
              if (external)
                yield* permission.assert({
                  ...LocationMutation.externalDirectoryPermission(external),
                  sessionID: context.sessionID,
                  agent: context.agent,
                  policy: context.policy,
                  source,
                })
              const warnings = sandboxMode === "full-access"
                ? (yield* externalCommandDirectories(fs, input.command, target.canonical)).map(
                    (directory) => `Command argument references external directory ${path.join(directory, "*")}.`,
                  )
                : []
              if (!scratch)
                yield* permission.assert({
                  action: name,
                  resources: [input.command],
                  save: [input.command],
                  metadata: {
                    workdir: target.canonical,
                    background: input.background === true,
                    timeout: input.timeout ?? (input.background ? null : DEFAULT_TIMEOUT_MS),
                    ...(environment ? { env: environment } : {}),
                  },
                  sessionID: context.sessionID,
                  agent: context.agent,
                  policy: context.policy,
                  mode: permissionMode,
                  source,
                })

              if (!(yield* fs.exists(target.canonical)))
                return yield* Effect.fail(new Error(`Working directory does not exist: ${target.canonical}`))
              if ((yield* fs.stat(target.canonical)).type !== "Directory")
                return yield* Effect.fail(new Error(`Working directory is not a directory: ${target.canonical}`))

              const wrappedEnv = environment
                ? yield* Effect.try({
                    try: () => Environment.wrapCommand(input.command, environment, { projectID: location.project.id }),
                    catch: (error) => error instanceof Error ? error : new Error(String(error)),
                  })
                : undefined
              const effectiveCommand = wrappedEnv ? wrappedEnv.command : input.command
              const childEnv: Record<string, string | undefined> = {
                ...(Sandbox.isIsolatedRound(projectRoot)
                  ? { PATH: "/usr/bin:/bin", HOME: "/tmp", LANG: process.env.LANG }
                  : process.env),
                ...wrappedEnv?.env,
                PHASEAGENT_RUN_ID: session?.parentID ?? context.sessionID,
                PHASEAGENT_DATALAKE_ROOT: process.env.PHASEAGENT_DATALAKE_ROOT ??
                  path.join(Environment.resolveHome(), "resources", "datalake"),
              }
              delete childEnv.PHASEAGENT_REVIEWER_API_KEY
              if (sandboxMode !== "read-only" && sandboxMode !== "full-access") {
                const traces = path.join(projectRoot, ".phaseagent", "traces")
                if (yield* fs.isDir(path.dirname(traces))) yield* fs.ensureDir(traces)
              }

              const sandboxed = Sandbox.wrapCommand({
                mode: sandboxMode,
                command: effectiveCommand,
                projectRoot,
                workdir: target.canonical,
                scratchDirs: scratch ? [target.canonical] : undefined,
                shell,
              })
              if (!sandboxed.ok) {
                return yield* Effect.fail(new Error(sandboxed.message))
              }

              const command = sandboxed.wrapped
                ? ChildProcess.make(sandboxed.executable, [...sandboxed.args], {
                    cwd: sandboxed.cwd,
                    env: childEnv,
                    stdin: "ignore",
                    detached: process.platform !== "win32",
                    forceKillAfter: Duration.seconds(3),
                  })
                : ChildProcess.make(effectiveCommand, [], {
                    cwd: target.canonical,
                    shell,
                    env: childEnv,
                    stdin: "ignore",
                    detached: process.platform !== "win32",
                    forceKillAfter: Duration.seconds(3),
                  })
              const timeout = input.timeout ?? (input.background ? undefined : DEFAULT_TIMEOUT_MS)
              const run = appProcess
                .run(command, {
                  combineOutput: true,
                  ...(timeout === undefined ? {} : { timeout: Duration.millis(timeout) }),
                  maxOutputBytes: MAX_CAPTURE_BYTES,
                })
                .pipe(
                  Effect.catchTag("AppProcessError", (error) =>
                    isTimeout(error) ? Effect.succeed(undefined) : Effect.fail(error),
                  ),
                )
                .pipe(
                  Effect.map((result): ShellJob.Result => {
                    if (!result)
                      return { output: `Command exceeded timeout of ${timeout} ms.`, truncated: false, timeout: true }
                    const text = result.output?.toString("utf8") || "(no output)"
                    return {
                      exit: result.exitCode,
                      output: result.outputTruncated
                        ? `${text}\n\n[output capture truncated at the in-memory safety limit]`
                        : text,
                      truncated: result.outputTruncated === true,
                    }
                  }),
                )
              if (input.background) {
                const job = yield* jobs.start({
                  owner: jobOwner(context, location),
                  messageID: context.assistantMessageID,
                  callID: context.toolCallID,
                  workdir: target.canonical,
                  identity: JSON.stringify([input.command, target.canonical, shell, timeout ?? null]),
                  run,
                })
                return { output: "", truncated: false, job, ...(warnings.length ? { warnings } : {}) }
              }
              const result = yield* run
              if (result.timeout) {
                return {
                  output: `Command exceeded timeout of ${timeout} ms. Retry with a larger timeout if the command is expected to take longer.`,
                  truncated: false,
                  timeout: true,
                  ...(warnings.length ? { warnings } : {}),
                }
              }

              return {
                ...result,
                ...(warnings.length ? { warnings } : {}),
              }
            }).pipe(
              Effect.mapError(
                (error) =>
                  new ToolFailure({
                    message:
                      error instanceof PermissionV2.CorrectedError
                        ? `Command was not executed: permission rejected. ${error.feedback} Do not repeat the rejected operation under another path; choose an allowed alternative.`
                        : error instanceof PermissionV2.BlockedError
                          ? "Command was not executed: blocked by permission rules. Choose an allowed alternative."
                          : error instanceof LocationMutation.PathError
                            ? `Invalid working directory: ${error.path} (${error.reason})`
                            : error instanceof Error && error.message
                              ? error.message
                              : "Unable to execute command",
                    error,
                  }),
              ),
            ),
        }),
      })
      .pipe(Effect.orDie)
  }),
)

export const node = makeLocationNode({
  name: "tool/bash",
  layer,
  deps: [
    ToolRegistry.node,
    LocationMutation.node,
    FSUtil.node,
    AppProcess.node,
    Config.node,
    PermissionV2.node,
    Location.node,
    ShellJob.node,
    SessionStore.node,
  ],
})
