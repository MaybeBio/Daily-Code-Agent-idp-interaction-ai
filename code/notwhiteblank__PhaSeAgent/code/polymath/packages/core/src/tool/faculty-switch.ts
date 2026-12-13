export * as FacultySwitchTool from "./faculty-switch"

import { Effect, Layer, Schema } from "effect"
import { Database } from "../database/database"
import { makeLocationNode } from "../effect/app-node"
import { EventV2 } from "../event"
import { Faculty } from "../faculty"
import { PermissionV2 } from "../permission"
import { SessionInput } from "../session/input"
import { SessionMessage } from "../session/message"
import { SessionPolicy } from "../session/policy"
import { SessionStore } from "../session/store"
import { Tool } from "./tool"
import { ToolRegistry } from "./registry"
import { Tools } from "./tools"

export const name = "faculty_switch"
export const Input = Schema.Struct({ faculty: Faculty.Name, reason: Schema.optional(Schema.String) })
export const Output = Schema.Struct({ faculty: Faculty.Name, pending: Schema.Boolean, output: Schema.String })

const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const tools = yield* Tools.Service
    const faculties = yield* Faculty.Service
    const policies = yield* SessionPolicy.Service
    const sessions = yield* SessionStore.Service
    const events = yield* EventV2.Service
    const permission = yield* PermissionV2.Service
    const db = (yield* Database.Service).db
    yield* tools
      .register({
        [name]: Tool.make({
          description:
            "Request a Faculty switch at the next safe provider-turn boundary. The target's carry/summarize/isolate policy controls handoff. Current tools finish under the captured Faculty before the switch takes effect.",
          input: Input,
          output: Output,
          toModelOutput: ({ output }) => [{ type: "text", text: output.output }],
          execute: (input, context) =>
            Effect.gen(function* () {
              yield* faculties.select(input.faculty)
              const session = yield* sessions.get(context.sessionID)
              if (!session) return yield* new Tool.Failure({ message: "Session not found" })
              const policy = context.policy ?? (yield* policies.resolve(session))
              const hash = new Bun.CryptoHasher("sha256")
                .update(JSON.stringify([context.assistantMessageID, context.toolCallID]))
                .digest("hex")
              const request = {
                id: SessionMessage.ID.make(`msg_faculty_${hash}`),
                sessionID: session.id,
                prompt: {
                  faculty: input.faculty,
                  text: `Continue the task as faculty "${input.faculty}".${input.reason ? ` Reason: ${input.reason}` : ""}`,
                },
                delivery: "steer" as const,
              }
              if (yield* SessionInput.find(db, request.id)) {
                const admitted = yield* SessionInput.admitExact(db, events, request)
                return {
                  faculty: input.faculty,
                  pending: admitted.promotedSeq === undefined,
                  output: `Faculty "${input.faculty}" switch was already admitted.`,
                }
              }
              const pending = yield* SessionInput.boundary(
                db,
                session.id,
                "steer",
                yield* EventV2.latestSequence(db, session.id),
              )
              const requested = pending.findLast((entry) => entry.prompt.faculty !== undefined)
              if ((requested ? requested.prompt.faculty : policy.faculty?.name) === input.faculty)
                return {
                  faculty: input.faculty,
                  pending: requested !== undefined,
                  output: `Faculty "${input.faculty}" is already ${requested ? "requested" : "active"}.`,
                }
              yield* permission.assert({
                action: name,
                resources: [input.faculty],
                save: [input.faculty],
                sessionID: session.id,
                agent: context.agent,
                policy,
                source: { type: "tool", messageID: context.assistantMessageID, callID: context.toolCallID },
              })
              // The active drain already continues after this tool. Admission must not
              // depend on the process-global Session facade or mutate Location services.
              yield* SessionInput.admitExact(db, events, request)
              return {
                faculty: input.faculty,
                pending: true,
                output: `Requested faculty "${input.faculty}". The switch and handoff will run at the next safe boundary.`,
              }
            }).pipe(
              Effect.mapError(
                (error) => new Tool.Failure({ message: `Faculty switch failed: ${error.message}`, error }),
              ),
            ),
        }),
      })
      .pipe(Effect.orDie)
  }),
)

export const node = makeLocationNode({
  name: "tool/faculty-switch",
  layer,
  deps: [
    ToolRegistry.node,
    Faculty.node,
    SessionPolicy.node,
    SessionStore.node,
    PermissionV2.node,
    Database.node,
    EventV2.node,
  ],
})
