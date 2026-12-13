/** @jsxImportSource @opentui/solid */
import { expect, test } from "bun:test"
import { testRender } from "@opentui/solid"
import type { FacultyMetadata, SessionV2Info, SessionMessage } from "@polymath-ai/sdk/v2"
import { SDKProvider } from "../../src/context/sdk"
import { DataProvider, useData } from "../../src/context/data"
import { LocalProvider, useLocal } from "../../src/context/local"
import { useSync } from "../../src/context/sync"
import { NativeSyncProvider } from "../../src/context/native-sync"
import { ProjectProvider } from "../../src/context/project"
import { ArgsProvider } from "../../src/context/args"
import { KVProvider } from "../../src/context/kv"
import { RouteProvider, useRoute } from "../../src/context/route"
import { PermissionProvider } from "../../src/context/permission"
import { ExitProvider } from "../../src/context/exit"
import { ThemeProvider } from "../../src/context/theme"
import { ToastProvider } from "../../src/ui/toast"
import { TuiConfigProvider } from "../../src/config"
import { NativeSession } from "../../src/util/native-session"
import { TestTuiContexts } from "../fixture/tui-environment"
import { createTuiResolvedConfig } from "../fixture/tui-runtime"
import { createEventSource, createFetch, directory, json } from "../fixture/tui-sdk"
import { tmpdir } from "../fixture/fixture"

async function wait(fn: () => boolean) {
  const start = Date.now()
  while (!fn()) {
    if (Date.now() - start > 2000) throw new Error("timed out waiting for native local state")
    await Bun.sleep(10)
  }
}

test("local selections use native Faculty and Catalog and distinguish saved model from explicit intent", async () => {
  await using tmp = await tmpdir()
  const location = { directory, project: { id: "proj_test", directory } }
  const faculties: FacultyMetadata[] = [
    {
      name: "analysis",
      model: { providerID: "fixture", id: "faculty", variant: "thinking" },
      base: "overlay",
      context: "carry",
      environments: [],
      workdir: { policy: "inherit" },
    },
  ]
  const events = createEventSource()
  const timeline: SessionMessage[] = []
  const seen = new Set<string>()
  const history = { requests: 0 }
  const calls = createFetch((url) => {
    seen.add(url.pathname)
    if (!url.pathname.startsWith("/api/")) throw new Error(`Legacy request from native TUI: ${url.pathname}`)
    if (url.pathname.startsWith("/api/session/") && url.pathname.endsWith("/message")) {
      history.requests++
      return json({ data: timeline.toReversed(), cursor: {} })
    }
    if (url.pathname.endsWith("/permission") || url.pathname.endsWith("/question")) return json({ data: [] })
    if (/^\/api\/session\/ses_/.test(url.pathname))
      return json({ data: data.session.get(url.pathname.split("/").at(-1)!) })
    if (url.pathname === "/api/faculty") return json({ location, data: faculties })
    if (url.pathname === "/api/agent")
      return json({
        location,
        data: [
          { id: "build", mode: "primary", hidden: false, request: { headers: {}, body: {} }, permissions: [] },
          {
            id: "bound",
            mode: "primary",
            hidden: false,
            request: { headers: {}, body: {} },
            permissions: [],
            model: { providerID: "fixture", id: "agent" },
          },
        ],
      })
    if (url.pathname === "/api/model")
      return json({
        location,
        data: ["fallback", "saved", "faculty", "agent", "manual"].map((id) => ({
          id,
          providerID: "fixture",
          name: id,
          enabled: true,
          capabilities: { tools: true, input: ["text"], output: ["text"] },
          api: { type: "aisdk", id, package: "@ai-sdk/openai", url: "http://fixture" },
          request: { headers: {}, body: {} },
          status: "active",
          limit: { context: 10000, input: 8000, output: 2000 },
          cost: [{ input: 0, output: 0, cache: { read: 0, write: 0 } }],
          time: { released: 0 },
          variants: [{ id: "thinking", headers: {}, body: {} }],
        })),
      })
    if (url.pathname === "/api/provider")
      return json({ location, data: [{ id: "fixture", name: "Native fixture", request: { headers: {}, body: {} } }] })
  }, events)
  let local!: ReturnType<typeof useLocal>
  let data!: ReturnType<typeof useData>
  let route!: ReturnType<typeof useRoute>
  let sync!: ReturnType<typeof useSync>
  function Probe() {
    local = useLocal()
    data = useData()
    route = useRoute()
    sync = useSync()
    return <box />
  }
  const app = await testRender(() => (
    <TestTuiContexts paths={{ state: tmp.path }}>
      <ArgsProvider>
        <RouteProvider>
          <KVProvider>
            <TuiConfigProvider config={createTuiResolvedConfig()}>
              <SDKProvider url="http://test" directory={directory} fetch={calls.fetch}>
                <PermissionProvider>
                  <ProjectProvider>
                    <ExitProvider exit={() => {}}>
                      <DataProvider>
                        <NativeSyncProvider>
                          <ThemeProvider mode="dark" source={{ discover: async () => ({}) }}>
                            <ToastProvider>
                              <LocalProvider>
                                <Probe />
                              </LocalProvider>
                            </ToastProvider>
                          </ThemeProvider>
                        </NativeSyncProvider>
                      </DataProvider>
                    </ExitProvider>
                  </ProjectProvider>
                </PermissionProvider>
              </SDKProvider>
            </TuiConfigProvider>
          </KVProvider>
        </RouteProvider>
      </ArgsProvider>
    </TestTuiContexts>
  ))
  const session: SessionV2Info = {
    id: "ses_native_a",
    projectID: "proj_test",
    agent: "build",
    faculty: "analysis",
    model: { providerID: "fixture", id: "saved" },
    location: { directory },
    title: "Native",
    cost: 0,
    tokens: { input: 0, output: 0, reasoning: 0, cache: { read: 0, write: 0 } },
    time: { created: 0, updated: 0 },
  }
  try {
    await wait(() => local?.agent.list().length === 2 && local.faculty.list().length === 1 && local.model.ready)
    await wait(() => sync.ready)
    expect([...seen].every((url) => url.startsWith("/api/"))).toBe(true)
    expect(local.faculty.selection()).toBeUndefined()
    expect(local.model.explicit()).toBeUndefined()
    data.session.put(session)
    route.navigate({ type: "session", sessionID: session.id })
    await wait(() => local.faculty.selection() === "analysis")
    expect(local.model.current()?.modelID).toBe("faculty")
    expect(local.model.variant.current()).toBe("thinking")
    expect(local.model.explicit()).toBeUndefined()
    local.agent.set("bound")
    expect(local.model.current()?.modelID).toBe("agent")
    local.model.set({ providerID: "fixture", modelID: "manual" })
    timeline.push(
      { id: "msg_user", type: "user", text: "Inspect evidence", time: { created: 1 } },
      {
        id: "msg_assistant",
        type: "assistant",
        agent: "build",
        model: { providerID: "fixture", id: "saved" },
        content: [{ id: "text", type: "text", text: "Projected answer" }],
        time: { created: 2 },
      },
    )
    await sync.session.sync(session.id)
    expect(sync.data.message[session.id]?.map((message) => message.id)).toEqual(["msg_user", "msg_assistant"])
    expect(sync.data.part.msg_assistant?.[0]).toMatchObject({ type: "text", text: "Projected answer" })
    const requests = history.requests
    timeline.push({ id: "msg_reconnected", type: "user", text: "Admitted while disconnected", time: { created: 3 } })
    events.emitNative({ id: "evt_reconnected", type: "server.connected", data: {} })
    await wait(() => history.requests > requests && sync.data.message[session.id]?.at(-1)?.id === "msg_reconnected")
    expect(sync.data.part.msg_reconnected?.[0]).toMatchObject({ type: "text", text: "Admitted while disconnected" })
    events.emitNative({
      id: "evt_permission_display",
      type: "permission.v2.asked",
      data: {
        id: "per_native",
        sessionID: session.id,
        action: "bash",
        resources: ["pwd"],
        source: { type: "tool", messageID: "msg_assistant", callID: "call" },
      },
    })
    await wait(() => sync.data.permission[session.id]?.length === 1)
    expect(sync.data.permission[session.id]?.[0]?.permission).toBe("bash")
    expect([...sync.data.permission[session.id]![0]!.patterns]).toEqual(["pwd"])
    expect(sync.data.permission[session.id]?.[0]?.tool?.callID).toBe("call")
    events.emitNative({
      id: "evt_permission_display_replied",
      type: "permission.v2.replied",
      data: {
        sessionID: session.id,
        requestID: "per_native",
        reply: "once",
      },
    })
    await wait(() => sync.data.permission[session.id]?.length === 0)
    expect(local.model.current()?.modelID).toBe("manual")
    expect(local.model.explicit()?.modelID).toBe("manual")
    local.agent.set("build")
    local.faculty.set(null)
    expect(local.faculty.selection()).toBeNull()
    expect(local.model.current()?.modelID).toBe("saved")
    expect(local.model.explicit()).toBeUndefined()
    data.session.put({ ...session, id: "ses_native_b", faculty: null })
    route.navigate({ type: "session", sessionID: "ses_native_b" })
    await wait(() => local.faculty.selection() === null)
    expect(local.model.current()?.modelID).toBe("saved")
    expect(local.model.explicit()).toBeUndefined()
    events.emitNative({
      id: "evt_selected",
      type: "session.next.faculty.selected",
      data: { sessionID: "ses_native_b", faculty: "analysis", timestamp: 1 },
    })
    await wait(() => local.faculty.selection() === "analysis")
    expect(local.model.current()?.modelID).toBe("faculty")
    events.emitNative({
      id: "evt_second_prompt",
      type: "session.next.prompted",
      data: {
        sessionID: "ses_native_b",
        messageID: "msg_second",
        delivery: "steer",
        prompt: { text: "A separate transcript" },
        timestamp: 4,
      },
    })
    await wait(() => !!sync.data.part.msg_second)
    events.emitNative({
      id: "evt_deleted",
      type: "session.deleted",
      data: { sessionID: session.id, info: NativeSession.info(session) },
    })
    await wait(() => sync.data.message[session.id] === undefined)
    expect(sync.data.part.msg_assistant).toBeUndefined()
    expect(sync.data.part.msg_second?.[0]).toMatchObject({ type: "text", text: "A separate transcript" })
  } finally {
    app.renderer.destroy()
  }
})
