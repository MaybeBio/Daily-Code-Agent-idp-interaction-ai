export * as FacultyListTool from "./faculty-list"

import { Effect, Layer, Schema } from "effect"
import { Faculty } from "../faculty"
import { makeLocationNode } from "../effect/app-node"
import { PermissionV2 } from "../permission"
import { SessionPolicy } from "../session/policy"
import { SessionStore } from "../session/store"
import { SkillV2 } from "../skill"
import { Tool } from "./tool"
import { ToolRegistry } from "./registry"
import { Tools } from "./tools"

export const name = "faculty_list"
export const Input = Schema.Struct({ faculty: Schema.optional(Faculty.Name) })
export const Output = Schema.Struct({
  active: Schema.NullOr(Faculty.Name),
  count: Schema.Number,
  names: Schema.Array(Faculty.Name),
  faculties: Schema.Array(
    Schema.Struct({
      name: Faculty.Name,
      description: Schema.optional(Schema.String),
      skillCount: Schema.Number,
      skills: Schema.optional(Schema.Array(Schema.String)),
      declaredMCP: Schema.optional(Schema.Array(Schema.String)),
      environments: Schema.Array(Schema.String),
    }),
  ),
})

const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const tools = yield* Tools.Service
    const faculties = yield* Faculty.Service
    const sessions = yield* SessionStore.Service
    const policies = yield* SessionPolicy.Service
    const skills = yield* SkillV2.Service
    const permission = yield* PermissionV2.Service
    yield* tools.register({
      [name]: Tool.make({
        description:
          "Discover currently loaded, selectable Faculties and safe capability summaries before delegating with task. Pass faculty for its loaded Skill names. Uses the live registry; no shell, configuration files, credentials, or server settings are needed. Environment and MCP names are declarations, not proof of resource readiness.",
        input: Input,
        output: Output,
        execute: (input, context) =>
          Effect.gen(function* () {
            const session = yield* sessions.get(context.sessionID)
            if (!session) return yield* new Tool.Failure({ message: "Session not found" })
            const policy = context.policy ?? (yield* policies.resolve(session))
            yield* permission.assert({
              action: name,
              resources: [input.faculty ?? "*"],
              sessionID: session.id,
              agent: context.agent,
              policy,
              source: { type: "tool", messageID: context.assistantMessageID, callID: context.toolCallID },
            })
            const visible = (yield* faculties.all()).filter(
              (faculty) =>
                !faculty.hidden &&
                (PermissionV2.evaluate("task", faculty.name, policy.permissions).effect !== "deny" ||
                  PermissionV2.evaluate("faculty_switch", faculty.name, policy.permissions).effect !== "deny") &&
                (input.faculty === undefined || faculty.name === input.faculty),
            )
            if (input.faculty !== undefined && visible.length === 0)
              return yield* new Tool.Failure({ message: "Requested Faculty is not selectable" })
            const loaded = yield* skills.list()
            return {
              active: policy.faculty?.name ?? null,
              count: visible.length,
              names: visible.map((faculty) => faculty.name),
              faculties: visible.map((faculty) => {
                const available = loaded.filter((skill) => Faculty.permits(faculty, { type: "skill", name: skill.name }))
                return {
                  name: faculty.name,
                  description: faculty.description,
                  skillCount: available.length,
                  ...(input.faculty === undefined ? {} : { skills: available.map((skill) => skill.name).toSorted() }),
                  declaredMCP: Faculty.metadata(faculty).mcp,
                  environments: faculty.environments ?? [],
                }
              }),
            }
          }).pipe(
            Effect.mapError((error) =>
              error instanceof Tool.Failure ? error : new Tool.Failure({ message: "Unable to inspect Faculties", error }),
            ),
          ),
      }),
    }).pipe(Effect.orDie)
  }),
)

export const node = makeLocationNode({
  name: "tool/faculty-list",
  layer,
  deps: [ToolRegistry.node, SessionStore.node, Faculty.node, SessionPolicy.node, SkillV2.node, PermissionV2.node],
})
