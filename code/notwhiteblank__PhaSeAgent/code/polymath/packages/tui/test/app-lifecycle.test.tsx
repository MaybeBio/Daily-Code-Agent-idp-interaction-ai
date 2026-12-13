import { expect, mock, test } from "bun:test"
import type { TuiPluginApi } from "@polymath-ai/plugin/tui"
import { createTestRenderer } from "@opentui/core/testing"
import { Effect } from "effect"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { Global } from "@polymath-ai/core/global"
import { createTuiResolvedConfig } from "./fixture/tui-runtime"
import { createEventSource, createFetch, directory, json } from "./fixture/tui-sdk"

test("SIGHUP clears title and disposes scoped resources once", async () => {
  const setup = await createTestRenderer({ width: 80, height: 24, useThread: false })
  const core = await import("@opentui/core")
  mock.module("@opentui/core", () => ({ ...core, createCliRenderer: async () => setup.renderer }))
  const titles: string[] = []
  const setTitle = setup.renderer.setTerminalTitle.bind(setup.renderer)
  setup.renderer.setTerminalTitle = (title) => {
    titles.push(title)
    setTitle(title)
  }
  const listeners = new Set(process.listeners("SIGHUP"))
  const events = createEventSource()
  const calls = createFetch()
  let started!: () => void
  const ready = new Promise<void>((resolve) => {
    started = resolve
  })
  let disposes = 0

  try {
    const { run } = await import("../src/app")
    const task = Effect.runPromise(
      run({
        url: "http://test",
        directory,
        config: createTuiResolvedConfig({ plugin_enabled: {} }),
        fetch: calls.fetch,
        events: events.source,
        args: {},
        pluginHost: {
          async start() {
            started()
          },
          async dispose() {
            disposes++
          },
        },
      }).pipe(Effect.provide(AppNodeBuilder.build(Global.node))),
    )
    await ready
    process.emit("SIGHUP")
    await task

    expect(setup.renderer.isDestroyed).toBe(true)
    expect(titles.at(-1)).toBe("")
    expect(disposes).toBe(1)
    expect(process.listeners("SIGHUP").every((listener) => listeners.has(listener))).toBe(true)
  } finally {
    if (!setup.renderer.isDestroyed) setup.renderer.destroy()
    mock.restore()
  }
})

test("app.exit prints the session epilogue after scoped cleanup", async () => {
  const setup = await createTestRenderer({ width: 80, height: 24, useThread: false })
  const core = await import("@opentui/core")
  mock.module("@opentui/core", () => ({ ...core, createCliRenderer: async () => setup.renderer }))
  const events = createEventSource()
  const session = {
    id: "dummy",
    title: "Demo session",
    projectID: "proj_test",
    agent: "build",
    location: { directory },
    cost: 0,
    tokens: { input: 0, output: 0, reasoning: 0, cache: { read: 0, write: 0 } },
    time: { created: 0, updated: 0 },
  }
  const resumed: string[] = []
  const renamed: unknown[] = []
  const calls = createFetch(async (url, request) => {
    if (url.pathname === "/api/session/dummy/title") {
      renamed.push(await request?.json())
      session.title = "Renamed demo"
      return json({ data: session })
    }
    if (url.pathname === "/api/session/dummy/resume") {
      resumed.push(url.pathname)
      return new Response(null, { status: 204 })
    }
    if (url.pathname === "/api/session") return json({ data: [session], cursor: {} })
    if (url.pathname === "/api/session/dummy") return json({ data: session })
    if (url.pathname === "/api/session/dummy/message") return json({ data: [], cursor: {} })
    if (url.pathname === "/api/session/dummy/permission" || url.pathname === "/api/session/dummy/question")
      return json({ data: [] })
  })
  const originalWrite = process.stdout.write.bind(process.stdout)
  let stdout = ""
  let api: TuiPluginApi | undefined
  let started!: () => void
  const ready = new Promise<void>((resolve) => {
    started = resolve
  })

  process.stdout.write = ((chunk: string | Uint8Array) => {
    stdout += String(chunk)
    return true
  }) as typeof process.stdout.write

  try {
    const { run } = await import("../src/app")
    const task = Effect.runPromise(
      run({
        url: "http://test",
        directory,
        config: createTuiResolvedConfig({ plugin_enabled: {} }),
        fetch: calls.fetch,
        events: events.source,
        args: { continue: true },
        pluginHost: {
          async start(input) {
            api = input.api
            started()
          },
          async dispose() {},
        },
      }).pipe(Effect.provide(AppNodeBuilder.build(Global.node))),
    )

    await ready
    await setup.renderOnce()
    await setup.renderOnce()
    api?.keymap.dispatchCommand("session.resume")
    const start = Date.now()
    while (resumed.length === 0 && Date.now() - start < 2000) await Bun.sleep(10)
    expect(resumed).toEqual(["/api/session/dummy/resume"])
    api?.keymap.dispatchCommand("session.rename")
    await setup.renderOnce()
    await setup.renderOnce()
    const editor = setup.renderer.currentFocusedEditor
    if (!(editor instanceof core.TextareaRenderable)) throw new Error("expected the Session rename dialog")
    editor.setText("Renamed demo")
    setup.mockInput.pressEnter()
    const renameStarted = Date.now()
    while ((renamed.length === 0 || setup.renderer.currentFocusedEditor === editor) && Date.now() - renameStarted < 2000)
      await Bun.sleep(10)
    expect(renamed).toEqual([{ title: "Renamed demo" }])
    api?.keymap.dispatchCommand("app.exit")
    await task

    expect(stdout).toContain("Renamed demo")
    expect(stdout).toContain("phaseagent -s dummy")
  } finally {
    process.stdout.write = originalWrite
    if (!setup.renderer.isDestroyed) setup.renderer.destroy()
    mock.restore()
  }
})

test("session list confirms deletion through the native API and returns the active session home", async () => {
  const setup = await createTestRenderer({ width: 80, height: 24, useThread: false })
  const core = await import("@opentui/core")
  mock.module("@opentui/core", () => ({ ...core, createCliRenderer: async () => setup.renderer }))
  const events = createEventSource()
  const session = {
    id: "dummy",
    title: "Delete this session",
    projectID: "proj_test",
    agent: "build",
    location: { directory },
    cost: 0,
    tokens: { input: 0, output: 0, reasoning: 0, cache: { read: 0, write: 0 } },
    time: { created: 0, updated: 0 },
  }
  const deleted: string[] = []
  const calls = createFetch((url, request) => {
    if (url.pathname === "/api/session/dummy" && request?.method === "DELETE") {
      deleted.push(url.pathname)
      events.emit({
        directory,
        payload: {
          id: "delete-event",
          type: "session.deleted",
          properties: { sessionID: session.id, info: { ...session, directory, slug: "test", version: "test" } },
        },
      })
      return new Response(null, { status: 204 })
    }
    if (url.pathname === "/api/session") return json({ data: deleted.length ? [] : [session], cursor: {} })
    if (url.pathname === "/api/session/dummy") return json({ data: session })
    if (url.pathname === "/api/session/dummy/message") return json({ data: [], cursor: {} })
    if (url.pathname === "/api/session/dummy/permission" || url.pathname === "/api/session/dummy/question")
      return json({ data: [] })
  }, events)
  let api: TuiPluginApi | undefined
  let started!: () => void
  const ready = new Promise<void>((resolve) => {
    started = resolve
  })
  try {
    const { run } = await import("../src/app")
    const task = Effect.runPromise(
      run({
        url: "http://test",
        directory,
        config: createTuiResolvedConfig({ plugin_enabled: {} }),
        fetch: calls.fetch,
        events: events.source,
        args: { continue: true },
        pluginHost: {
          async start(input) {
            api = input.api
            started()
          },
          async dispose() {},
        },
      }).pipe(Effect.provide(AppNodeBuilder.build(Global.node))),
    )
    await ready
    await setup.renderOnce()
    await setup.renderOnce()
    api?.keymap.dispatchCommand("session.list")
    await setup.renderOnce()
    await setup.renderOnce()
    api?.keymap.dispatchCommand("session.delete")
    await setup.renderOnce()
    expect(deleted).toEqual([])
    api?.keymap.dispatchCommand("session.delete")
    const start = Date.now()
    while (deleted.length === 0 && Date.now() - start < 2000) await Bun.sleep(10)
    expect(deleted).toEqual(["/api/session/dummy"])
    const navigationStarted = Date.now()
    while (api?.route.current.name !== "home" && Date.now() - navigationStarted < 2000) await Bun.sleep(10)
    expect(api?.route.current.name).toBe("home")
    await setup.renderOnce()
    api?.keymap.dispatchCommand("app.exit")
    await task
  } finally {
    if (!setup.renderer.isDestroyed) setup.renderer.destroy()
    mock.restore()
  }
})
