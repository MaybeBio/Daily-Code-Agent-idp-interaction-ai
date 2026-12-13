import { expect, test } from "bun:test"
import { createPolymathClient } from "@polymath-ai/sdk/v2"
import type { V2SessionPromptData } from "@polymath-ai/sdk/v2"
import { promptInput } from "../../src/prompt/input"
import { createPromptSubmission } from "../../src/prompt/submission"

test("native admission retries reuse the same message identity after an unknown HTTP outcome", async () => {
  const requests: V2SessionPromptData["body"][] = []
  const paths: string[] = []
  const client = createPolymathClient({
    baseUrl: "http://native.test",
    fetch: (async (input: RequestInfo | URL, init?: RequestInit) => {
      const request = new Request(input, init)
      paths.push(new URL(request.url).pathname)
      const body = (await request.json()) as V2SessionPromptData["body"]
      requests.push(body)
      // The first response is lost after admission. Retrying must reconcile that input.
      if (requests.length === 1) throw new Error("response lost")
      return Response.json({
        data: {
          id: body.id,
          sessionID: "ses_native",
          admittedSeq: 4,
          prompt: body.prompt,
          delivery: body.delivery ?? "steer",
          timeCreated: 0,
        },
      })
    }) as typeof fetch,
  })
  const submit = createPromptSubmission(client)
  const input = { sessionID: "ses_native", prompt: promptInput({ text: "hello", parts: [], faculty: undefined }) }
  await expect(submit(input)).rejects.toThrow("response lost")
  const admitted = await submit(input)
  expect(admitted.prompt.text).toBe("hello")
  expect(requests[1]).toEqual(requests[0])
  expect(requests[1]?.prompt).not.toHaveProperty("faculty")
  expect(requests[1]?.prompt).not.toHaveProperty("model")
  // A second intentional identical prompt receives a fresh durable identity.
  await submit(input)
  expect(requests[2]?.id).not.toBe(requests[0]?.id)
  expect(paths).toEqual(Array(3).fill("/api/session/ses_native/prompt"))
})

test("native prompt wire preserves explicit clear, queue, model variant and attachment sources", async () => {
  const requests: V2SessionPromptData["body"][] = []
  const client = createPolymathClient({
    baseUrl: "http://native.test",
    fetch: (async (input: RequestInfo | URL, init?: RequestInit) => {
      const request = new Request(input, init)
      expect(new URL(request.url).pathname).toBe("/api/session/ses_native/prompt")
      const body = (await request.json()) as V2SessionPromptData["body"]
      requests.push(body)
      return Response.json({
        data: {
          id: body.id,
          sessionID: "ses_native",
          admittedSeq: 7,
          prompt: body.prompt,
          delivery: body.delivery,
          timeCreated: 0,
        },
      })
    }) as typeof fetch,
  })
  await createPromptSubmission(client)({
    sessionID: "ses_native",
    delivery: "queue",
    prompt: promptInput({
      text: "review @code.ts @reviewer",
      faculty: null,
      model: { providerID: "fixture", id: "manual", variant: "thinking" },
      parts: [
        {
          type: "file",
          url: "file:///tmp/code.ts",
          mime: "text/plain",
          filename: "code.ts",
          source: { type: "file", path: "/tmp/code.ts", text: { start: 7, end: 15, value: "@code.ts" } },
        },
        { type: "agent", name: "reviewer", source: { start: 16, end: 25, value: "@reviewer" } },
      ],
    }),
  })
  expect(requests[0]).toMatchObject({
    delivery: "queue",
    prompt: {
      text: "review @code.ts @reviewer",
      faculty: null,
      model: { providerID: "fixture", id: "manual", variant: "thinking" },
      files: [{ uri: "file:///tmp/code.ts", name: "code.ts", source: { start: 7, end: 15, text: "@code.ts" } }],
      agents: [{ name: "reviewer", source: { start: 16, end: 25, text: "@reviewer" } }],
    },
  })
})
