import type { createPolymathClient, PromptInput } from "@polymath-ai/sdk/v2"
import { Identifier } from "@polymath-ai/core/id/id"

/** Keep the admission identity across an unknown HTTP outcome; success releases it for the next input. */
export function createPromptSubmission(client: ReturnType<typeof createPolymathClient>) {
  let pending: { key: string; id: string } | undefined
  return async (input: { sessionID: string; prompt: PromptInput; delivery?: "steer" | "queue" }) => {
    const key = JSON.stringify(input)
    if (pending?.key !== key) pending = { key, id: Identifier.ascending("message") }
    const attempt = pending
    const response = await client.v2.session.prompt({ ...input, id: attempt.id }, { throwOnError: true })
    if (pending === attempt) pending = undefined
    return response.data.data
  }
}
