import type { CommandV2Info, Event, V2Event } from "@polymath-ai/sdk/v2"
import { NativeSession } from "./native-session"

/** Temporary input adapter; templates become durable native prompts, never a legacy model loop. */
export function commandPrompt(command: Pick<CommandV2Info, "template">, args: string) {
  if (/!`[^`]*`/.test(command.template))
    throw new Error("Commands with inline shell expansion require native command support")
  const words = args.match(/"[^"]*"|'[^']*'|\S+/g)?.map((word) => word.replace(/^(["'])(.*)\1$/, "$2")) ?? []
  const positions = Array.from(command.template.matchAll(/\$(\d+)/g), (match) => Number(match[1]))
  const expanded = command.template.replace(/\$ARGUMENTS|\$(\d+)/g, (match, index: string | undefined) => {
    if (index === undefined) return args
    const position = Number(index)
    return position === Math.max(...positions) ? words.slice(position - 1).join(" ") : (words[position - 1] ?? "")
  })
  return positions.length === 0 && !command.template.includes("$ARGUMENTS") && args.trim()
    ? `${expanded}\n\n${args}`
    : expanded
}

/** Manual shell input uses the native model/tool chain until a dedicated shell operation is available. */
export function shellPrompt(command: string) {
  return `Execute the following shell command using the bash tool. Preserve the command exactly and report its output. Follow the current permissions and Faculty constraints.\n\n${command}`
}

/** Preserve the public plugin envelope while the plugin API migrates to canonical events. */
export function compatibilityEvent(event: V2Event): Event | undefined {
  const id = event.id
  switch (event.type) {
    case "permission.v2.asked":
      return { id, type: "permission.asked", properties: NativeSession.permission(event.data) }
    case "permission.v2.replied":
      return { id, type: "permission.replied", properties: event.data }
    case "question.v2.asked":
      return { id, type: "question.asked", properties: event.data }
    case "question.v2.replied":
      return { id, type: "question.replied", properties: event.data }
    case "question.v2.rejected":
      return { id, type: "question.rejected", properties: event.data }
    case "session.next.step.started":
      return {
        id,
        type: "session.status",
        properties: { sessionID: event.data.sessionID, status: { type: "busy" } },
      }
    case "session.next.step.failed":
      return {
        id,
        type: "session.error",
        properties: {
          sessionID: event.data.sessionID,
          error: { name: "UnknownError", data: { message: event.data.error.message } },
        },
      }
    case "session.deleted":
    case "todo.updated":
    case "vcs.branch.updated":
      return { id, type: event.type, properties: event.data } as Event
  }
}
