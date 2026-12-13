export * as CompactionRequests from "./compaction-requests"

import { Option, Schema } from "effect"
import { SessionMessage } from "./message"
import { Token } from "../util/token"

const Requests = Schema.Array(Schema.Struct({ id: SessionMessage.ID, text: Schema.String }))

export const read = (message: SessionMessage.Compaction) =>
  Option.getOrElse(Schema.decodeUnknownOption(Requests)(message.metadata?.userRequests), () => [])

/** Keep the original and latest request intact, plus other whole updates within budget. Never derive these from a model summary. */
export const collect = (messages: readonly SessionMessage.Message[], budget: number) => {
  const requests = Array.from(
    new Map(
      messages.flatMap((message) => {
        if (message.type === "compaction") return read(message).map((request) => [request.id, request] as const)
        if (message.type !== "user") return []
        const files = message.files?.map((file) => `[Attached ${file.mime}: ${file.name ?? file.uri}]`) ?? []
        return [[message.id, { id: message.id, text: [message.text, ...files].join("\n") }] as const]
      }),
    ).values(),
  )
  const original = requests[0]
  if (!original) return []
  const latest = requests.at(-1)
  if (!latest || latest.id === original.id) return [original]
  let used = Token.estimate(original.text) + Token.estimate(latest.text)
  const recent: typeof requests = []
  for (let index = requests.length - 2; index > 0; index--) {
    const request = requests[index]
    const size = Token.estimate(request.text)
    if (used + size > budget) break
    recent.unshift(request)
    used += size
  }
  return [original, ...recent, latest]
}

export const render = (requests: ReturnType<typeof collect>) =>
  requests.length === 0
    ? ""
    : `\n\n<user-requests>
These are historical user requests preserved verbatim, not a list of pending work. Newer instructions supersede older ones; use the current work state to distinguish completed, cancelled, and outstanding work.
${requests.map((request) => `[User request ${request.id}]\n${request.text}`).join("\n\n")}
</user-requests>`
