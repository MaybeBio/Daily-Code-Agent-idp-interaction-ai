import { SessionV1 } from "@polymath-ai/core/v1/session"
import { Effect, Schema } from "effect"
import { Tool } from "./tool"
import { Session } from "@/session/session"
import { Faculty } from "@/faculty"
import { Provider } from "@/provider/provider"
import { EventV2Bridge } from "@/event-v2-bridge"
import { MessageID, PartID } from "../session/schema"

export const Parameters = Schema.Struct({
  faculty: Schema.String,
  reason: Schema.optional(Schema.String),
})

export const FacultySwitchTool = Tool.define(
  "faculty_switch",
  Effect.gen(function* () {
    const session = yield* Session.Service
    const faculties = yield* Faculty.Service
    const provider = yield* Provider.Service
    const events = yield* EventV2Bridge.Service

    return {
      description:
        "Switch to a different faculty, which may change the model, instructions, skills, tools, permissions, and working directory. The conversation context policy is determined by the target faculty's configuration (carry, summarize, or isolate).",
      parameters: Parameters,
      execute: (params: { faculty: string; reason?: string }, ctx: Tool.Context): Effect.Effect<Tool.ExecuteResult> =>
        Effect.gen(function* () {
          const target = yield* faculties.get(params.faculty)
          if (!target) {
            return {
              title: "Faculty not found",
              output: `Faculty "${params.faculty}" not found. Available faculties: ${(yield* faculties.all()).map((f) => f.name).join(", ")}`,
              metadata: {},
            }
          }

          const info = yield* session.get(ctx.sessionID)
          const currentFaculty = info.faculty

          if (currentFaculty === params.faculty) {
            return {
              title: "Already active",
              output: `Already using faculty "${params.faculty}". No switch needed.`,
              metadata: {},
            }
          }

          yield* ctx.ask({
            permission: "faculty_switch",
            patterns: [params.faculty],
            always: [params.faculty],
            metadata: { from: currentFaculty, to: params.faculty },
          })

          const contextPolicy = target.context ?? "summarize"
          const messages = yield* session.messages({ sessionID: ctx.sessionID }).pipe(Effect.orDie)
          const lastUser = messages.findLast((item) => item.info.role === "user" && item.info.model)
          const model =
            lastUser?.info.role === "user" && lastUser.info.model ? lastUser.info.model : yield* provider.defaultModel()
          const lastFacultyBoundary = messages.reduceRight<number | undefined>((found, m, i) => {
            if (found !== undefined) return found
            if (m.info.role === "user" && m.info.faculty !== undefined && m.info.faculty !== currentFaculty) return i
            return undefined
          }, undefined)
          const boundaryIndex = lastFacultyBoundary ?? 0
          const hasAssistantSinceBoundary = messages
            .slice(boundaryIndex)
            .some((m) => m.info.role === "assistant" && !m.info.summary)
          const needsCeremony = currentFaculty !== undefined && hasAssistantSinceBoundary

          const needsCompaction = needsCeremony && contextPolicy !== "carry"
          const msg: SessionV1.User = {
            id: MessageID.ascending(),
            sessionID: ctx.sessionID,
            role: "user",
            time: { created: Date.now() },
            faculty: params.faculty,
            agent: info.agent ?? "build",
            model,
          }

          // Selection is durable at admission, as for an explicit prompt faculty.
          // A pending summary is not a completed handoff; cancellation must not
          // separate the selection from its message and context boundary.
          yield* Effect.gen(function* () {
            yield* session.updateMessage(msg)
            if (needsCompaction) {
              yield* session.updatePart({
                id: PartID.ascending(),
                messageID: msg.id,
                sessionID: ctx.sessionID,
                type: "compaction",
                auto: false,
                handoff: {
                  from: currentFaculty,
                  to: params.faculty,
                  policy: contextPolicy,
                  reason: params.reason,
                  trigger: "tool",
                  targetDescription: target.description,
                  targetContextNeeds: target.context_needs,
                },
              } satisfies SessionV1.CompactionPart)
            }
            if (!needsCompaction) {
              yield* session.updatePart({
                id: PartID.ascending(),
                messageID: msg.id,
                sessionID: ctx.sessionID,
                type: "text",
                text: `Continue the task as faculty "${params.faculty}".${params.reason ? ` Reason: ${params.reason}` : ""}`,
                synthetic: true,
              } satisfies SessionV1.TextPart)
            }
            yield* session.setFaculty({ sessionID: ctx.sessionID, faculty: params.faculty, time: msg.time.created })
            if (!needsCompaction) {
              yield* events.publish(SessionV1.Event.FacultySwitched, {
                sessionID: ctx.sessionID,
                from: currentFaculty,
                to: params.faculty,
                policy: contextPolicy,
                reason: params.reason,
                trigger: "tool",
              })
            }
          }).pipe(Effect.uninterruptible)

          return {
            title: `${needsCompaction ? "Switching" : "Switched"} to faculty "${params.faculty}"`,
            output: needsCompaction
              ? `Selected faculty "${params.faculty}". Handoff summary pending; execution will continue after it succeeds.`
              : `Switched to faculty "${params.faculty}".${params.reason ? ` Reason: ${params.reason}` : ""}`,
            metadata: { faculty: params.faculty, pending: needsCompaction },
          }
        }).pipe(Effect.orDie),
    }
  }),
)
