import { EventV2 } from "@polymath-ai/core/event"
import { Effect } from "effect"
import { SessionV1 } from "@polymath-ai/core/v1/session"
import { Global } from "@polymath-ai/core/global"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { MessageV2 } from "./message-v2"
import { SessionID, MessageID } from "./schema"
import path from "path"

export type HandoffMeta = {
  from?: string
  to: string
  policy: "summarize" | "isolate"
  reason?: string
  trigger?: "message" | "tool"
  targetDescription?: string
  targetContextNeeds?: string
}

export const handoffNotePath = (input: {
  sessionID: SessionID
  from?: string
  to: string
  ctx: { project: { vcs?: string | null }; worktree: string }
}) => {
  const base = input.ctx.project.vcs
    ? path.join(input.ctx.worktree, ".polymath", "handoffs", input.sessionID)
    : path.join(Global.Path.data, "handoffs", input.sessionID)
  const iso = new Date().toISOString().replace(/[:.]/g, "-")
  const fromLabel = input.from ?? "init"
  return path.join(base, `${iso}-${fromLabel}-to-${input.to}.md`)
}

export const writeHandoffNote = (input: {
  sessionID: SessionID
  handoff: HandoffMeta
  messageID: MessageID
  notePath: string
  fsys: FSUtil.Interface
}) =>
  MessageV2.parts(input.messageID).pipe(
    Effect.orDie,
    Effect.flatMap((assistantParts) => {
      const summary = assistantParts
        .filter((p): p is SessionV1.TextPart => p.type === "text")
        .map((p) => p.text)
        .join("\n\n")
      const frontmatter = [
        "---",
        `session: "${input.sessionID}"`,
        `from: "${input.handoff.from ?? ""}"`,
        `to: "${input.handoff.to}"`,
        `policy: "${input.handoff.policy}"`,
        `date: "${new Date().toISOString()}"`,
        input.handoff.reason ? `reason: "${input.handoff.reason}"` : "",
        "---",
        "",
        summary,
      ].filter(Boolean).join("\n")
      return input.fsys.writeWithDirs(input.notePath, frontmatter).pipe(Effect.orDie)
    }),
  )

export const publishHandoffEvent = (input: {
  sessionID: SessionID
  handoff: HandoffMeta
  notePath: string
  events: EventV2.Interface
}) =>
  input.events.publish(SessionV1.Event.FacultySwitched, {
    sessionID: input.sessionID,
    from: input.handoff.from,
    to: input.handoff.to,
    policy: input.handoff.policy,
    artifact: input.notePath,
    reason: input.handoff.reason,
    trigger: input.handoff.trigger ?? "tool",
  })

export const handleHandoffCompaction = (input: {
  sessionID: SessionID
  handoff: HandoffMeta
  messageID: MessageID
  notePath: string
  fsys: FSUtil.Interface
  events: EventV2.Interface
}) =>
  writeHandoffNote(input).pipe(Effect.flatMap(() => publishHandoffEvent(input)))