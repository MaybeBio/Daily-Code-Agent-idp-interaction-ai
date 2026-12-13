/** @jsxImportSource @opentui/solid */
import { createDefaultOpenTuiKeymap } from "@opentui/keymap/opentui"
import { testRender, useRenderer } from "@opentui/solid"
import type { PermissionRequest } from "@polymath-ai/sdk/v2"
import { expect, test } from "bun:test"
import { createSignal, onCleanup, Show } from "solid-js"
import { TuiConfigProvider } from "../src/config"
import { DataProvider } from "../src/context/data"
import { KVProvider } from "../src/context/kv"
import { LocationProvider } from "../src/context/location"
import { SDKProvider } from "../src/context/sdk"
import { SyncContext, type useSync } from "../src/context/sync"
import { ThemeProvider } from "../src/context/theme"
import { PolymathKeymapProvider, registerPolymathKeymap } from "../src/keymap"
import { PermissionPrompt } from "../src/routes/session/permission"
import { tmpdir } from "./fixture/fixture"
import { TestTuiContexts } from "./fixture/tui-environment"
import { createTuiResolvedConfig } from "./fixture/tui-runtime"
import { createFetch, eventSource } from "./fixture/tui-sdk"

test("permission keys reject directly, cancel saved approval, and confirm only the current request", async () => {
  await using tmp = await tmpdir()
  await Bun.write(`${tmp.path}/kv.json`, "{}")
  const requests: PermissionRequest[] = ["main", "child", "confirm", "once"].map((name) => ({
    id: `per_${name}`,
    sessionID: name === "child" ? "ses_child" : "ses_main",
    permission: "bash",
    metadata: { approvalReason: "Review this operation." },
    patterns: ["printf fixture"],
    always: ["printf fixture"],
  }))
  const [current, setCurrent] = createSignal<PermissionRequest | undefined>(requests[0])
  const replies: { request: string; reply: string }[] = []
  const fetch = createFetch(async (url, request) => {
    if (!url.pathname.includes("/permission/") || request?.method !== "POST") return
    const body = (await request.json()) as { reply: string }
    replies.push({ request: url.pathname.split("/").at(-2)!, reply: body.reply })
    setCurrent(requests[replies.length])
    return new Response(null, { status: 204 })
  }).fetch
  function Harness() {
    const renderer = useRenderer()
    const config = createTuiResolvedConfig()
    const keymap = createDefaultOpenTuiKeymap(renderer)
    onCleanup(registerPolymathKeymap(keymap, renderer, config))
    const sync = { data: { part: {} } } as ReturnType<typeof useSync>
    return (
      <TestTuiContexts paths={{ state: tmp.path }}>
        <PolymathKeymapProvider keymap={keymap}>
          <TuiConfigProvider config={config}>
            <KVProvider>
              <ThemeProvider mode="dark" source={{ discover: async () => ({}) }}>
                <SDKProvider url="http://test" fetch={fetch} events={eventSource()}>
                  <DataProvider>
                    <SyncContext.Provider value={sync}>
                      <LocationProvider>
                        <Show when={current()} keyed>
                          {(request) => <PermissionPrompt request={request} />}
                        </Show>
                      </LocationProvider>
                    </SyncContext.Provider>
                  </DataProvider>
                </SDKProvider>
              </ThemeProvider>
            </KVProvider>
          </TuiConfigProvider>
        </PolymathKeymapProvider>
      </TestTuiContexts>
    )
  }
  const app = await testRender(() => <Harness />, { width: 100, height: 26 })
  const frame = async () => {
    await app.renderOnce()
    return app.captureCharFrame()
  }
  const waitFrame = async (text: string) => {
    for (let attempt = 0; attempt < 100; attempt++) {
      const output = await frame()
      if (output.includes(text)) return output
      await Bun.sleep(10)
    }
    expect(await frame()).toContain(text)
    return frame()
  }
  const waitReplies = async (count: number) => {
    for (let attempt = 0; attempt < 100 && replies.length < count; attempt++) await Bun.sleep(10)
    expect(replies).toHaveLength(count)
  }
  try {
    await waitFrame("Permission required")
    app.mockInput.pressEscape()
    await waitReplies(1)
    expect(await frame()).not.toContain("Reject permission")
    app.mockInput.pressKey("h")
    app.mockInput.pressEnter()
    await waitReplies(2)

    app.mockInput.pressKey("l")
    app.mockInput.pressEnter()
    expect(await frame()).toContain("Always allow")
    const cancel = (await frame()).split("\n").findIndex((line) => line.includes("Cancel"))
    expect(cancel).toBeGreaterThanOrEqual(0)
    const cancelX = (await frame()).split("\n")[cancel].indexOf("Cancel")
    await app.mockMouse.moveTo(cancelX, cancel)
    expect(await frame()).toContain("Always allow")
    app.mockInput.pressEscape()
    await waitFrame("Permission required")
    expect(replies).toHaveLength(2)

    const options = (await frame()).split("\n")
    const always = options.findIndex((line) => line.includes("Allow always"))
    expect(always).toBeGreaterThanOrEqual(0)
    await app.mockMouse.click(options[always].indexOf("Allow always"), always)
    const confirmation = (await waitFrame("Always allow")).split("\n")
    const secondCancel = confirmation.findIndex((line) => line.includes("Cancel"))
    await app.mockMouse.moveTo(confirmation[secondCancel].indexOf("Cancel"), secondCancel)
    app.mockInput.pressEnter()
    await waitReplies(3)
    app.mockInput.pressEnter()
    await waitReplies(4)
    expect(replies).toEqual([
      { request: "per_main", reply: "reject" },
      { request: "per_child", reply: "reject" },
      { request: "per_confirm", reply: "always" },
      { request: "per_once", reply: "once" },
    ])
  } finally {
    app.renderer.destroy()
  }
})
