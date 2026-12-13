import { Effect, Schema } from "effect"
import { Session } from "@/session/session"
import { Faculty } from "@/faculty"
import { FacultyEnv } from "@/faculty/env"
import { Tool } from "./tool"

export const Parameters = Schema.Struct({
  action: Schema.Literals(["status", "remove"]),
  faculty: Schema.optional(Schema.String),
  env: Schema.optional(Schema.String),
})

export const FacultyEnvTool = Tool.define(
  "faculty_env",
  Effect.gen(function* () {
    const sessions = yield* Session.Service
    const faculties = yield* Faculty.Service
    const facultyEnv = yield* FacultyEnv.Service

    const resolveFaculty = Effect.fnUntraced(function* (params: { faculty?: string }, ctx: Tool.Context) {
      if (params.faculty !== undefined) {
        return yield* faculties.get(params.faculty)
      }
      const info = yield* sessions.get(ctx.sessionID)
      return info.faculty ? yield* faculties.get(info.faculty) : undefined
    })

    return {
      description:
        "Report the environments available to a faculty (name, prefix path, installed inventory) or remove an environment. The active faculty is used when no faculty argument is given. Installation is driven by the faculty-env skill, not this tool.",
      parameters: Parameters,
      execute: (
        params: { action: "status" | "remove"; faculty?: string; env?: string },
        ctx: Tool.Context,
      ): Effect.Effect<Tool.ExecuteResult> =>
        Effect.gen(function* () {
          const target = yield* resolveFaculty(params, ctx)
          if (!target) {
            const hint = params.faculty
              ? `Faculty "${params.faculty}" not found.`
              : "No active faculty and no faculty argument given; pass faculty=<name>."
            return { title: "Faculty not found", output: hint, metadata: {} }
          }
          const envs = target.environments ?? []
          if (envs.length === 0) {
            return {
              title: "No environments",
              output: `Faculty "${target.name}" declares no environments.`,
              metadata: {},
            }
          }
          const names = params.env !== undefined ? (envs.includes(params.env) ? [params.env] : []) : envs
          if (names.length === 0) {
            return {
              title: "Unknown environment",
              output: `Faculty "${target.name}" has no environment "${params.env}". Available: ${envs.join(", ")}`,
              metadata: {},
            }
          }

          if (params.action === "status") {
            const statuses = yield* facultyEnv.status(target)
            const lines = statuses.map((item) =>
              `${item.env}\t${item.path}\t${item.manifest ? "installed" : "missing"}`,
            )
            return {
              title: `Faculty environments: ${target.name}`,
              output: ["env\tpath\tstate", ...lines].join("\n"),
              metadata: { count: statuses.length },
            }
          }

          yield* ctx.ask({
            permission: "env_remove",
            patterns: names.map((name) => name),
            always: [],
            metadata: { environments: names },
          })
          for (const name of names) {
            yield* facultyEnv.remove(name)
          }
          return {
            title: "Environments removed",
            output: `Removed ${names.join(", ")}.`,
            metadata: { removed: names },
          }
        }).pipe(Effect.orDie),
    }
  }),
)
