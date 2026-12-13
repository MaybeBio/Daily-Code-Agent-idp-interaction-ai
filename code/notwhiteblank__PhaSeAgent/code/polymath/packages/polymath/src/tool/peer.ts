import { Effect, Schema, Scope } from "effect"
import { Tool } from "./tool"
import { Session } from "@/session/session"
import { MessageID, PartID } from "../session/schema"

const CLAMPED_TIMEOUT_MIN = 1
const CLAMPED_TIMEOUT_MAX = 300

export const Parameters = Schema.Struct({
  to: Schema.String,
  message: Schema.String,
  wait: Schema.optional(Schema.Literals(["reply", "none"])),
  timeout: Schema.optional(Schema.Number),
})

export const PeerTool = Tool.define(
  "peer",
  Effect.gen(function* () {
    const sessions = yield* Session.Service
    const scope = yield* Scope.Scope

    return {
      description:
        "Send a message to another session and optionally wait for its reply. The target session will respond with its current agent and faculty.",
      parameters: Parameters,
      execute: ((params: any, ctx: any) =>
        Effect.gen(function* () {
          const { SessionPrompt } = yield* Effect.promise(() => import("@/session/prompt"))
          const promptService = yield* SessionPrompt.Service
          const wait = params.wait ?? "reply"
          const timeoutSec = Math.max(
            CLAMPED_TIMEOUT_MIN,
            Math.min(CLAMPED_TIMEOUT_MAX, params.timeout ?? CLAMPED_TIMEOUT_MAX),
          )
          const timeoutMs = timeoutSec * 1000

          const target = yield* resolveTarget(params.to, sessions)
          if (!target) {
            return { title: "Peer not found", output: `Session "${params.to}" not found.`, metadata: {} }
          }
          if (target.id === ctx.sessionID) {
            return { title: "Self-target", output: `Cannot send a peer message to yourself.`, metadata: {} }
          }

          const current = yield* sessions.get(ctx.sessionID)
          const model = {
            providerID: (target.model?.providerID ?? current.model?.providerID ?? "test") as any,
            modelID: (target.model?.id ?? current.model?.id ?? "test-model") as any,
          }

          const senderName = current.name ?? current.id
          const envelope = [
            `<peer-message from="${senderName}" session="${ctx.sessionID}" faculty="${current.faculty ?? ""}">`,
            params.message,
            `</peer-message>`,
            "",
            `Reply to the sender by addressing the peer session directly. The sender's session ID is ${ctx.sessionID}.`,
            `When you have a result, the message will be delivered back automatically.`,
          ].join("\n")

          const doPrompt = () =>
            promptService.prompt({
              sessionID: target.id,
              agent: target.agent ?? current.agent ?? "general",
              faculty: target.faculty ?? undefined,
              model,
              parts: [{ type: "text" as const, text: envelope }],
            })

          if (wait === "reply") {
            const result = yield* doPrompt().pipe(
              Effect.timeoutOrElse({
                duration: `${timeoutMs} millis`,
                orElse: () => Effect.succeed(undefined),
              }),
            )
            if (!result) {
              return {
                title: `Peer timeout`,
                output: `Timed out waiting for reply from "${target.title ?? target.id}" after ${timeoutSec}s. They may still be working on it.`,
                metadata: {},
              }
            }
            const reply = (result as any).parts.findLast((p: any) => p.type === "text")?.text ?? ""
            return { title: `Peer reply from ${target.title ?? target.id}`, output: reply, metadata: {} }
          }

          yield* doPrompt().pipe(
            Effect.flatMap((result: any) => {
              const reply = result.parts.findLast((p: any) => p.type === "text")?.text ?? ""
              return injectPeerReply(ctx.sessionID, ctx.agent, target.id, reply, sessions)
            }),
            Effect.ignore,
            Effect.forkIn(scope, { startImmediately: true }),
          )

          return {
            title: `Peer message sent to ${target.title ?? target.id}`,
            output: `Message sent to session "${target.title ?? target.id}" (${target.id}). You will be notified when they reply.`,
            metadata: {},
          }
        })) as any,
    }
  }),
)

function resolveTarget(to: string, sessions: Session.Interface) {
  return Effect.gen(function* () {
    const byName = yield* sessions.byName(to)
    if (byName) return byName
    if (to.startsWith("ses_")) {
      const byID = yield* sessions.get(to as any).pipe(Effect.catch(() => Effect.succeed(undefined as any)))
      if (byID) return byID
    }
    return undefined
  })
}

function injectPeerReply(
  sessionID: string,
  agent: string,
  fromSessionID: string,
  reply: string,
  sessions: Session.Interface,
) {
  return Effect.gen(function* () {
    const current = yield* sessions.get(sessionID as any)
    const msgID = MessageID.ascending()
    yield* sessions.updateMessage({
      id: msgID,
      sessionID: sessionID as any,
      role: "user",
      time: { created: Date.now() },
      agent: current.agent ?? agent,
      faculty: current.faculty ?? undefined,
      model: {
        providerID: (current.model?.providerID ?? "test") as any,
        modelID: (current.model?.id ?? "test-model") as any,
      },
    })
    yield* sessions.updatePart({
      id: PartID.ascending(),
      messageID: msgID,
      sessionID: sessionID as any,
      type: "text",
      synthetic: true,
      text: `<peer-reply from="${fromSessionID}">${reply}</peer-reply>`,
    })
  })
}
