import { expect, test } from "bun:test"
import { createPolymathClient, type SessionV2Info, type SessionMessageAssistantTool } from "@polymath-ai/sdk/v2"
import { NativeSession } from "../../src/util/native-session"

const session: SessionV2Info = {
  id: "ses_native",
  projectID: "proj_native",
  agent: "build",
  faculty: null,
  location: { directory: "/tmp/project" },
  title: "Native",
  cost: 0,
  tokens: { input: 0, output: 0, reasoning: 0, cache: { read: 0, write: 0 } },
  time: { created: 1, updated: 2 },
}

test("checkpoint forks preserve native selections and admit history without executing a model", async () => {
  const calls: Array<{ path: string; body?: unknown }> = []
  const client = createPolymathClient({
    baseUrl: "http://fixture",
    fetch: (async (request: Request) => {
      const url = new URL(request.url)
      const body = request.method === "POST" ? await request.json() : undefined
      calls.push({ path: url.pathname, body })
      const payload =
        url.pathname === "/api/session/ses_native/message"
          ? {
              data: [
                { id: "msg_selected", type: "user", text: "Not copied", time: { created: 3 } },
                {
                  id: "msg_answer",
                  type: "assistant",
                  content: [{ id: "text", type: "text", text: "Evidence" }],
                  time: { created: 2 },
                  model: { providerID: "fixture", id: "model" },
                },
                { id: "msg_first", type: "user", text: "Original", faculty: "review", time: { created: 1 } },
              ],
              cursor: {},
            }
          : {
              data:
                url.pathname === "/api/session/ses_native"
                  ? { ...session, faculty: "later" }
                  : { ...session, id: "ses_fork" },
            }
      return new Response(JSON.stringify(payload), { headers: { "content-type": "application/json" } })
    }) as typeof fetch,
  })
  const result = await NativeSession.fork(client, { sessionID: session.id, messageID: "msg_selected" })
  expect(result.data.id).toBe("ses_fork")
  expect(calls.map((call) => call.path)).toEqual([
    "/api/session/ses_native",
    "/api/session/ses_native/message",
    "/api/session",
    "/api/session/ses_fork/prompt",
    "/api/session/ses_fork/title",
  ])
  expect(calls[2].body).toMatchObject({ faculty: "review", location: session.location })
  expect(calls[3].body).toMatchObject({ resume: false })
  const checkpoint = JSON.stringify(calls[3].body)
  expect(checkpoint).toContain("Original")
  expect(checkpoint).toContain("Evidence")
  expect(checkpoint).not.toContain("Not copied")
})

test("native tools preserve render metadata, provider output and distinct attachment identities", () => {
  const tool: SessionMessageAssistantTool = {
    id: "one",
    type: "tool",
    name: "read",
    time: { created: 1, ran: 2, completed: 3, pruned: 4 },
    state: {
      status: "completed",
      input: { filePath: "/tmp/evidence" },
      structured: {
        title: "Evidence",
        metadata: { preview: "first line", truncated: true },
      },
      content: [
        { type: "text", text: "First" },
        { type: "text", text: "Second" },
        { type: "file", uri: "file:///tmp/result.png", mime: "image/png" },
      ],
      outputPaths: ["/tmp/result.png"],
    },
  }
  const first = NativeSession.tool(tool, session.id, "msg_assistant")
  const second = NativeSession.tool({ ...tool, id: "two" }, session.id, "msg_assistant")
  expect(first.type).toBe("tool")
  if (
    first.type !== "tool" ||
    second.type !== "tool" ||
    first.state.status !== "completed" ||
    second.state.status !== "completed"
  )
    throw new Error("Expected completed tools")
  expect(first.state).toMatchObject({
    output: "First\nSecond",
    title: "Evidence",
    metadata: { preview: "first line", truncated: true, outputPaths: ["/tmp/result.png"] },
    time: { start: 2, end: 3, compacted: 4 },
  })
  expect(first.state.attachments?.[0]).toMatchObject({ messageID: "msg_assistant", url: "file:///tmp/result.png" })
  expect(first.state.attachments?.[0]?.id).not.toBe(second.state.attachments?.[0]?.id)
})

test("rendered user model follows the actual provider turn and canonical timeline order", () => {
  const result = NativeSession.messages(session, [
    { id: "msg_z", type: "user", text: "Inspect", time: { created: 1 } },
    {
      id: "msg_a",
      type: "assistant",
      agent: "review",
      model: { providerID: "fixture", id: "actual" },
      content: [
        { id: "same", type: "text", text: "Answer" },
        { id: "same", type: "reasoning", text: "Reason" },
      ],
      time: { created: 2, completed: 3 },
    },
  ])
  expect(result.message.map((message) => message.id)).toEqual(["msg_z", "msg_a"])
  expect(result.message[0]).toMatchObject({
    role: "user",
    agent: "review",
    model: { providerID: "fixture", modelID: "actual" },
  })
  expect(result.message[1]).toMatchObject({ role: "assistant", parentID: "msg_z" })
  expect(result.part.msg_a?.[0]?.id).not.toBe(result.part.msg_a?.[1]?.id)
  expect(NativeSession.info(session)).toMatchObject({ faculty: undefined, facultySelected: true })
})

test("native list follows cursors without re-supplying first-page order and counts roots separately", async () => {
  const queries: URL[] = []
  const client = createPolymathClient({
    baseUrl: "http://fixture",
    fetch: (async (request: Request) => {
      const url = new URL(request.url)
      queries.push(url)
      return Response.json(
        url.searchParams.has("cursor")
          ? { data: [session], cursor: {} }
          : {
              data: Array.from({ length: 100 }, (_, index) => ({
                ...session,
                id: `ses_child_${index}`,
                parentID: "ses_root",
              })),
              cursor: { next: "native-cursor" },
            },
      )
    }) as typeof fetch,
  })
  const result = await NativeSession.list(client, { directory: session.location.directory }, { roots: true, limit: 1 })
  expect(result.map((row) => row.id)).toEqual([session.id])
  expect(queries).toHaveLength(2)
  expect(queries[0]?.searchParams.get("order")).toBe("desc")
  expect(queries[1]?.searchParams.has("order")).toBe(false)
  expect(queries[1]?.searchParams.get("cursor")).toBe("native-cursor")
})
