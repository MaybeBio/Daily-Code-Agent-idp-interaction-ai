/** @jsxImportSource @opentui/solid */
import { testRender } from "@opentui/solid"
import { createRoot, onCleanup } from "solid-js"
import { SDKProvider } from "../../src/context/sdk"
import { DataProvider, useData } from "../../src/context/data"
import { createEventSource, createFetch, directory, type FetchHandler } from "./tui-sdk"

export async function waitNative(fn: () => boolean) {
  const start = Date.now()
  while (!fn()) {
    if (Date.now() - start > 2000) throw new Error("timed out waiting for native TUI data")
    await Bun.sleep(10)
  }
}

export async function mountNativeData(override?: FetchHandler) {
  const events = createEventSource()
  const calls = createFetch(override, events)
  const scope = { dispose: () => {} }
  let data!: ReturnType<typeof useData>
  function Probe() {
    data = useData()
    return <box />
  }
  function Scope() {
    const content = createRoot((dispose) => {
      scope.dispose = dispose
      return <DataProvider><Probe /></DataProvider>
    })
    onCleanup(() => scope.dispose())
    return content
  }
  const app = await testRender(() => (
    <SDKProvider url="http://test" directory={directory} fetch={calls.fetch}>
      <Scope />
    </SDKProvider>
  ))
  return { app, data, events, unmountData: () => scope.dispose() }
}
