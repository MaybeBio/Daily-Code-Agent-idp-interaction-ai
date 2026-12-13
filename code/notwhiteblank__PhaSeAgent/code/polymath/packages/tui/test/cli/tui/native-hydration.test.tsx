/** @jsxImportSource @opentui/solid */
import { expect, test } from "bun:test"
import type { SessionMessage, SessionV2Info } from "@polymath-ai/sdk/v2"
import { mountNativeData, waitNative } from "../../fixture/native-data"
import { directory, json } from "../../fixture/tui-sdk"

const session: SessionV2Info = {
  id: "ses_native",
  agent: "build",
  faculty: "old",
  projectID: "proj_test",
  location: { directory },
  title: "Native",
  time: { created: 0, updated: 0 },
  cost: 0,
  tokens: { input: 0, output: 0, reasoning: 0, cache: { read: 0, write: 0 } },
}

function deferred() {
  let resolve!: (response: Response) => void
  return {
    promise: new Promise<Response>((done) => {
      resolve = done
    }),
    resolve: (response: Response) => resolve(response),
  }
}

test("location refresh ignores late responses after its data provider is disposed", async () => {
  const response = deferred()
  const setup = await mountNativeData((url) =>
    url.pathname === "/api/agent" ? response.promise.then((result) => result.clone()) : undefined,
  )
  try {
    const pending = setup.data.location.agent.refresh({ directory })
    setup.unmountData()
    response.resolve(json({ location: { directory }, data: [] }))
    await pending
    expect(setup.data.location.agent.list({ directory })).toBeUndefined()
  } finally {
    setup.app.renderer.destroy()
  }
})

test("native event subscription retries a failed connection and delivers subsequent events", async () => {
  const connection = { attempts: 0 }
  const setup = await mountNativeData((url) => {
    if (url.pathname !== "/api/event") return
    connection.attempts++
    if (connection.attempts === 1) return new Response("temporarily unavailable", { status: 503 })
  })
  try {
    await waitNative(() => connection.attempts === 2)
    setup.events.emitNative({
      id: "evt_after_connection_failure",
      type: "session.next.prompted",
      data: {
        sessionID: session.id,
        messageID: "msg_recovered",
        delivery: "steer",
        prompt: { text: "Recovered subscription" },
        timestamp: 1,
      },
    })
    await waitNative(() => setup.data.session.message.list(session.id)?.[0]?.id === "msg_recovered")
    const message = setup.data.session.message.list(session.id)?.[0]
    expect(message?.type === "user" && message.text).toBe("Recovered subscription")
  } finally {
    setup.app.renderer.destroy()
  }
})

test("slow native snapshots cannot roll back Faculty selection or resurrect replied requests", async () => {
  const snapshots = { session: deferred(), permission: deferred(), question: deferred() }
  const started = new Set<string>()
  const setup = await mountNativeData((url) => {
    if (url.pathname === "/api/session/ses_native") {
      started.add("session")
      return snapshots.session.promise
    }
    if (url.pathname.endsWith("/permission")) {
      started.add("permission")
      return snapshots.permission.promise
    }
    if (url.pathname.endsWith("/question")) {
      started.add("question")
      return snapshots.question.promise
    }
  })
  try {
    setup.data.session.put(session)
    const requests = Promise.all([
      setup.data.session.refresh(session.id),
      setup.data.session.permission.refresh(session.id),
      setup.data.session.question.refresh(session.id),
    ])
    await waitNative(() => started.size === 3)
    setup.events.emitNative({
      id: "evt_faculty",
      type: "session.next.faculty.selected",
      data: { sessionID: session.id, faculty: null, timestamp: 1 },
    })
    setup.events.emitNative({
      id: "evt_title",
      type: "session.next.title.changed",
      data: { sessionID: session.id, title: "Updated title", timestamp: 1 },
    })
    setup.events.emitNative({
      id: "evt_permission_old",
      type: "permission.v2.replied",
      data: { sessionID: session.id, requestID: "per_old", reply: "once" },
    })
    setup.events.emitNative({
      id: "evt_permission_new",
      type: "permission.v2.asked",
      data: { id: "per_new", sessionID: session.id, action: "bash", resources: ["ls"] },
    })
    setup.events.emitNative({
      id: "evt_question_old",
      type: "question.v2.rejected",
      data: { sessionID: session.id, requestID: "que_old" },
    })
    setup.events.emitNative({
      id: "evt_question_new",
      type: "question.v2.asked",
      data: { id: "que_new", sessionID: session.id, questions: [] },
    })
    await waitNative(
      () =>
        setup.data.session.get(session.id)?.faculty === null &&
        setup.data.session.get(session.id)?.title === "Updated title" &&
        setup.data.session.question.list(session.id)?.[0]?.id === "que_new",
    )
    snapshots.session.resolve(json({ data: session }))
    snapshots.permission.resolve(
      json({ data: [{ id: "per_old", sessionID: session.id, action: "bash", resources: ["pwd"] }] }),
    )
    snapshots.question.resolve(json({ data: [{ id: "que_old", sessionID: session.id, questions: [] }] }))
    await requests
    expect(setup.data.session.get(session.id)?.faculty).toBeNull()
    expect(setup.data.session.get(session.id)?.title).toBe("Updated title")
    expect(setup.data.session.permission.list(session.id)?.map((row) => row.id)).toEqual(["per_new"])
    expect(setup.data.session.question.list(session.id)?.map((row) => row.id)).toEqual(["que_new"])
  } finally {
    setup.app.renderer.destroy()
  }
})

test("native history pages merge live content and keep text and tool identities separate", async () => {
  const snapshot = deferred()
  const queries: URL[] = []
  const assistant: SessionMessage = {
    id: "msg_assistant",
    type: "assistant",
    agent: "build",
    model: { providerID: "fixture", id: "model" },
    time: { created: 10 },
    content: [
      { type: "text", id: "shared", text: "" },
      { type: "tool", id: "shared", name: "bash", time: { created: 10 }, state: { status: "pending", input: "" } },
    ],
  }
  const setup = await mountNativeData((url) => {
    if (!url.pathname.endsWith("/message")) return
    queries.push(url)
    if (!url.searchParams.has("cursor")) return snapshot.promise
    return json({ data: [{ id: "msg_oldest", type: "user", text: "oldest", time: { created: 0 } }], cursor: {} })
  })
  try {
    const refresh = setup.data.session.message.refresh(session.id)
    await waitNative(() => queries.length === 1)
    // Ended can arrive before the HTTP page supplies its assistant row.
    setup.events.emitNative({
      id: "evt_text_end",
      type: "session.next.text.ended",
      data: {
        sessionID: session.id,
        assistantMessageID: assistant.id,
        textID: "shared",
        timestamp: 11,
        text: "full answer",
      },
    })
    setup.events.emitNative({
      id: "evt_input_end",
      type: "session.next.tool.input.ended",
      data: {
        sessionID: session.id,
        assistantMessageID: assistant.id,
        callID: "shared",
        timestamp: 11,
        text: '{"command":"pwd"}',
      },
    })
    setup.events.emitNative({
      id: "evt_live_user",
      type: "session.next.prompted",
      data: {
        sessionID: session.id,
        messageID: "msg_live",
        timestamp: 12,
        delivery: "steer",
        prompt: { text: "live" },
      },
    })
    await waitNative(() => setup.data.session.message.list(session.id)?.[0]?.id === "msg_live")
    snapshot.resolve(
      json({
        data: [
          assistant,
          ...Array.from({ length: 199 }, (_, index) => ({
            id: `msg_past_${index}`,
            type: "user",
            text: `past ${index}`,
            time: { created: 9 - index },
          })),
        ],
        cursor: { next: "older" },
      }),
    )
    await refresh
    expect(queries.length).toBe(2)
    expect(queries[0]?.searchParams.get("order")).toBe("desc")
    expect(queries[0]?.searchParams.get("limit")).toBe("200")
    expect(queries[1]?.searchParams.get("cursor")).toBe("older")
    expect(queries[1]?.searchParams.has("order")).toBe(false)
    const rows = setup.data.session.message.list(session.id) ?? []
    expect(rows.length).toBe(202)
    expect(rows[0]?.id).toBe("msg_live")
    expect(rows.at(-1)?.id).toBe("msg_oldest")
    const value = rows.find((row) => row.id === assistant.id)
    if (value?.type !== "assistant") throw new Error("missing assistant")
    expect(value.content[0]).toMatchObject({ type: "text", text: "full answer" })
    expect(value.content[1]).toMatchObject({ type: "tool", state: { status: "pending", input: '{"command":"pwd"}' } })
    // A delayed fragment or a duplicate durable boundary must not append to a closed value.
    setup.events.emitNative({
      id: "evt_late_delta",
      type: "session.next.text.delta",
      data: {
        sessionID: session.id,
        assistantMessageID: assistant.id,
        textID: "shared",
        timestamp: 13,
        delta: " answer",
      },
    })
    setup.events.emitNative({
      id: "evt_text_end",
      type: "session.next.text.ended",
      data: {
        sessionID: session.id,
        assistantMessageID: assistant.id,
        textID: "shared",
        timestamp: 11,
        text: "full answer",
      },
    })
    await Bun.sleep(25)
    expect(value.content[0]).toMatchObject({ text: "full answer" })
  } finally {
    setup.app.renderer.destroy()
  }
})

test("live stream fragments survive an older empty projected history snapshot", async () => {
  const snapshot = deferred()
  let started = false
  const setup = await mountNativeData((url) => {
    if (!url.pathname.endsWith("/message")) return
    started = true
    return snapshot.promise
  })
  try {
    setup.events.emitNative({
      id: "evt_step",
      type: "session.next.step.started",
      data: {
        sessionID: session.id,
        assistantMessageID: "msg_a",
        timestamp: 1,
        agent: "build",
        model: { providerID: "fixture", id: "model" },
      },
    })
    setup.events.emitNative({
      id: "evt_text",
      type: "session.next.text.started",
      data: {
        sessionID: session.id,
        assistantMessageID: "msg_a",
        timestamp: 1,
        textID: "text_a",
      },
    })
    await waitNative(() => setup.data.session.message.list(session.id)?.[0]?.type === "assistant")
    const refresh = setup.data.session.message.refresh(session.id)
    await waitNative(() => started)
    setup.events.emitNative({
      id: "evt_delta",
      type: "session.next.text.delta",
      data: {
        sessionID: session.id,
        assistantMessageID: "msg_a",
        timestamp: 2,
        textID: "text_a",
        delta: "streamed",
      },
    })
    await waitNative(() => {
      const row = setup.data.session.message.list(session.id)?.[0]
      return row?.type === "assistant" && row.content[0]?.type === "text" && row.content[0].text === "streamed"
    })
    snapshot.resolve(
      json({
        data: [
          {
            id: "msg_a",
            type: "assistant",
            agent: "build",
            model: { providerID: "fixture", id: "model" },
            time: { created: 1 },
            content: [{ id: "text_a", type: "text", text: "" }],
          },
        ],
        cursor: {},
      }),
    )
    await refresh
    const row = setup.data.session.message.list(session.id)?.[0]
    if (row?.type !== "assistant") throw new Error("missing assistant")
    expect(row.content[0]).toMatchObject({ type: "text", text: "streamed" })
  } finally {
    setup.app.renderer.destroy()
  }
})

test("a committed revert invalidates an in-flight history snapshot and fetches the retained boundary", async () => {
  const snapshot = deferred()
  let reads = 0
  const setup = await mountNativeData((url) => {
    if (url.pathname === "/api/session/ses_native") return json({ data: session })
    if (!url.pathname.endsWith("/message")) return
    reads++
    return reads === 1
      ? snapshot.promise
      : json({ data: [{ id: "msg_keep", type: "user", text: "retained", time: { created: 0 } }], cursor: {} })
  })
  try {
    const refresh = setup.data.session.message.refresh(session.id)
    await waitNative(() => reads === 1)
    setup.events.emitNative({
      id: "evt_revert",
      type: "session.next.revert.committed",
      data: {
        sessionID: session.id,
        timestamp: 1,
        messageID: "msg_removed",
      },
    })
    // The native info refresh is triggered after the durable revert event is handled.
    await waitNative(() => setup.data.session.get(session.id) !== undefined)
    snapshot.resolve(
      json({ data: [{ id: "msg_removed", type: "user", text: "deleted", time: { created: 1 } }], cursor: {} }),
    )
    await refresh
    expect(reads).toBe(2)
    expect(setup.data.session.message.list(session.id)?.map((row) => row.id)).toEqual(["msg_keep"])
  } finally {
    setup.app.renderer.destroy()
  }
})
