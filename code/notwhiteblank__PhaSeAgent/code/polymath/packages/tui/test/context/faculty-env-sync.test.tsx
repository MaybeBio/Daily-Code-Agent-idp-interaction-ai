/** @jsxImportSource @opentui/solid */
import { describe, expect, test } from "bun:test"
import { onMount } from "solid-js"
import { testRender } from "@opentui/solid"
import { tmpdir } from "../fixture/fixture"
import { ArgsProvider } from "../../src/context/args"
import { KVProvider } from "../../src/context/kv"
import { ProjectProvider } from "../../src/context/project"
import { SDKProvider } from "../../src/context/sdk"
import { SyncProvider, useSync } from "../../src/context/sync"
import { PermissionProvider } from "../../src/context/permission"
import { ExitProvider } from "../../src/context/exit"
import { createEventSource, createFetch, json, directory, type FetchHandler } from "../fixture/tui-sdk"
import { TestTuiContexts } from "../fixture/tui-environment"
import { wait } from "../cli/cmd/tui/sync-fixture"

async function mount(override: FetchHandler | undefined, state: string) {
  const calls = createFetch(override)
  const events = createEventSource()
  let sync!: ReturnType<typeof useSync>
  let ready!: () => void
  const mounted = new Promise<void>((resolve) => {
    ready = resolve
  })

  function Probe() {
    sync = useSync()
    onMount(ready)
    return <box />
  }

  const app = await testRender(() => (
    <TestTuiContexts paths={{ state }}>
      <ArgsProvider auto={false}>
        <KVProvider>
          <SDKProvider url="http://test" directory={directory} events={events.source} fetch={calls.fetch}>
            <PermissionProvider>
              <ProjectProvider>
                <ExitProvider exit={() => {}}>
                  <SyncProvider>
                    <Probe />
                  </SyncProvider>
                </ExitProvider>
              </ProjectProvider>
            </PermissionProvider>
          </SDKProvider>
        </KVProvider>
      </ArgsProvider>
    </TestTuiContexts>
  ))

  await mounted
  await wait(() => sync.status === "complete")
  return { app, sync }
}

describe("tui faculty env sync", () => {
  test("bootstrap fetches env status for faculties that declare environments", async () => {
    await using tmp = await tmpdir()
    await Bun.write(`${tmp.path}/kv.json`, "{}")
    const { app, sync } = await mount(
      (url) => {
        if (url.pathname === "/faculty") {
          return json([{ name: "cell", environments: ["py", "r"] }])
        }
        if (url.pathname === "/faculty/cell/env") {
          return json([
            { env: "py", path: "/envs/py", manifest: "# env: py" },
            { env: "r", path: "/envs/r" },
          ])
        }
        return undefined
      },
      tmp.path,
    )
    try {
      await wait(() => sync.data.faculty_env["cell"]?.length === 2)
      expect(sync.data.faculty_env["cell"]).toEqual([
        { env: "py", path: "/envs/py", manifest: "# env: py" },
        { env: "r", path: "/envs/r" },
      ])
    } finally {
      app.renderer.destroy()
    }
  })

  test("faculties without environments leave the faculty_env store empty", async () => {
    await using tmp = await tmpdir()
    await Bun.write(`${tmp.path}/kv.json`, "{}")
    const { app, sync } = await mount(
      (url) => {
        if (url.pathname === "/faculty") {
          return json([{ name: "plain" }])
        }
        return undefined
      },
      tmp.path,
    )
    try {
      await wait(() => sync.status === "complete")
      expect(sync.data.faculty_env["plain"]).toBeUndefined()
    } finally {
      app.renderer.destroy()
    }
  })
})
