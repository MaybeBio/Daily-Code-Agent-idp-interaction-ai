export * as FacultyEnvTool from "./faculty-env"

import { Effect, Layer, Schema } from "effect"
import { Environment } from "../environment"
import { Faculty } from "../faculty"
import { makeLocationNode } from "../effect/app-node"
import { PermissionV2 } from "../permission"
import { SessionPolicy } from "../session/policy"
import { SessionStore } from "../session/store"
import { Tool } from "./tool"
import { ToolRegistry } from "./registry"
import { Tools } from "./tools"

export const name = "faculty_env"
export const Input = Schema.Struct({
  action: Schema.Literals(["status", "remove"]),
  faculty: Schema.optional(Faculty.Name),
  env: Schema.optional(Environment.Name),
})
export const Output = Schema.Struct({
  faculty: Faculty.Name,
  output: Schema.String,
  removed: Schema.Array(Schema.String),
})

const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const tools = yield* Tools.Service
    const faculties = yield* Faculty.Service
    const policies = yield* SessionPolicy.Service
    const sessions = yield* SessionStore.Service
    const environments = yield* Environment.Service
    const permission = yield* PermissionV2.Service
    yield* tools
      .register({
        [name]: Tool.make({
          description:
            "Report shared environments declared by a Faculty or remove them. Omit faculty to use the active Faculty. Installation and activation are driven by shared Skills, not this tool.",
          input: Input,
          output: Output,
          toModelOutput: ({ output }) => [{ type: "text", text: output.output }],
          execute: (input, context) =>
            Effect.gen(function* () {
              const session = yield* sessions.get(context.sessionID)
              if (!session) return yield* new Tool.Failure({ message: "Session not found" })
              const policy = context.policy ?? (yield* policies.resolve(session))
              const faculty = input.faculty ? yield* faculties.select(input.faculty) : policy.faculty
              if (!faculty) return yield* new Tool.Failure({ message: "No active Faculty; pass faculty=<name>." })
              const declared = faculty.environments ?? []
              if (input.env !== undefined && !declared.includes(input.env))
                return yield* new Tool.Failure({
                  message: `Faculty "${faculty.name}" has no environment "${input.env}". Available: ${declared.join(", ")}`,
                })
              const selected = input.env === undefined ? declared : [input.env]
              if (input.action === "status") {
                const statuses = yield* environments.status(selected)
                return {
                  faculty: faculty.name,
                  output: [
                    "env\ttier\tpath\tstate",
                    ...statuses.map(
                      (item) =>
                        `${item.name}\t${item.tier}\t${item.path}\t${item.manifest ? "installed" : item.exists ? "exists_unverified" : "missing"}`,
                    ),
                  ].join("\n"),
                  removed: [],
                }
              }
              if (selected.length > 0)
                yield* permission.assert({
                  action: "env_remove",
                  resources: selected,
                  save: [],
                  sessionID: context.sessionID,
                  agent: context.agent,
                  policy,
                  source: { type: "tool", messageID: context.assistantMessageID, callID: context.toolCallID },
                })
              yield* Effect.forEach(selected, (name) => environments.remove(name), { discard: true })
              return {
                faculty: faculty.name,
                output: `Removed ${selected.join(", ") || "no environments"}.`,
                removed: selected,
              }
            }).pipe(
              Effect.mapError((error) =>
                error instanceof Tool.Failure
                  ? error
                  : new Tool.Failure({ message: `Faculty environment operation failed: ${error.message}`, error }),
              ),
            ),
        }),
      })
      .pipe(Effect.orDie)
  }),
)

export const node = makeLocationNode({
  name: "tool/faculty-env",
  layer,
  deps: [ToolRegistry.node, Faculty.node, SessionPolicy.node, SessionStore.node, Environment.node, PermissionV2.node],
})
