import { onMount } from "solid-js"
import { createStore } from "solid-js/store"
import { useArgs } from "./args"
import { createSimpleContext } from "./helper"
import { useSDK } from "./sdk"

export type PermissionMode = "read-only" | "default" | "auto" | "auto-full" | "full-access"

export const PERMISSION_MODE_LABEL: Record<PermissionMode, string> = {
  "read-only": "○ Read-Only",
  default: "◇ Default",
  auto: "◈ Auto",
  "auto-full": "✦ Full Auto",
  "full-access": "△ Full Access",
}

function isPermissionMode(value: unknown): value is PermissionMode {
  return (
    value === "read-only" ||
    value === "default" ||
    value === "auto" ||
    value === "auto-full" ||
    value === "full-access"
  )
}

export const { use: usePermission, provider: PermissionProvider } = createSimpleContext({
  name: "Permission",
  init: () => {
    const args = useArgs()
    const sdk = useSDK()
    const explicitMode = args.fullAuto ? "auto-full" : args.auto ? "auto" : args.sandbox
    const [store, setStore] = createStore<{ mode: PermissionMode }>({
      mode: explicitMode ?? "default",
    })

    onMount(() => {
      if (explicitMode) {
        syncToServer(explicitMode, args.sessionID)
        return
      }
      const query = new URLSearchParams()
      if (sdk.directory) query.set("directory", sdk.directory)
      if (args.sessionID) query.set("sessionID", args.sessionID)
      void sdk
        .fetch(`${sdk.url}/api/sandbox-mode?${query}`, { headers: sdk.headers })
        .then((res) => (res.ok ? (res.json() as Promise<{ mode?: unknown }>) : undefined))
        .then((data) => {
          if (data && isPermissionMode(data.mode)) {
            setStore("mode", data.mode)
          }
        })
        .catch(() => {})
    })

    function syncToServer(mode: PermissionMode, sessionID?: string) {
      const headers = new Headers(sdk.headers)
      headers.set("content-type", "application/json")
      void sdk
        .fetch(`${sdk.url}/api/sandbox-mode`, {
          method: "POST",
          headers,
          body: JSON.stringify({
            mode,
            ...(sessionID ? { sessionID } : {}),
            ...(!sessionID && sdk.directory ? { directory: sdk.directory } : {}),
          }),
        })
        .then((response) => {
          if (!response.ok) throw new Error(`Permission mode change failed (HTTP ${response.status})`)
        })
        .catch((error) => {
          console.error(error)
          setStore("mode", "default")
        })
    }

    return {
      get mode() {
        return store.mode
      },
      set(mode: PermissionMode, sessionID?: string) {
        setStore("mode", mode)
        syncToServer(mode, sessionID)
      },
      toggle() {
        const next: PermissionMode = store.mode === "auto" ? "default" : "auto"
        setStore("mode", next)
        syncToServer(next)
      },
    }
  },
})
