import { createPolymathClient } from "@polymath-ai/sdk/v2"
import type { GlobalEvent, V2Event } from "@polymath-ai/sdk/v2"
import { Flag } from "@polymath-ai/core/flag/flag"
import { createSimpleContext } from "./helper"
import { batch, onCleanup, onMount } from "solid-js"
import { compatibilityEvent } from "../util/native-compat"

const eventBatchSize = 128
const eventBatchInterval = 16

export type EventSource = {
  subscribe: (handler: (event: GlobalEvent) => void) => Promise<() => void>
}

export const { use: useSDK, provider: SDKProvider } = createSimpleContext({
  name: "SDK",
  init: (props: {
    url: string
    directory?: string
    fetch?: typeof fetch
    headers?: RequestInit["headers"]
    events?: EventSource
  }) => {
    const abort = new AbortController()
    let sse: AbortController | undefined

    function createSDK() {
      return createPolymathClient({
        baseUrl: props.url,
        signal: abort.signal,
        directory: props.directory,
        fetch: props.fetch,
        headers: props.headers,
      })
    }

    let sdk = createSDK()

    const handlers = new Set<(event: GlobalEvent) => void>()
    const nativeHandlers = new Set<(event: V2Event) => void>()
    const nativeEmitter = {
      on(handler: (event: V2Event) => void) {
        nativeHandlers.add(handler)
        return () => nativeHandlers.delete(handler)
      },
    }
    const emitter = {
      emit(_type: "event", event: GlobalEvent) {
        for (const handler of handlers) handler(event)
      },
      on(_type: "event", handler: (event: GlobalEvent) => void) {
        handlers.add(handler)
        return () => {
          handlers.delete(handler)
        }
      },
    }

    const queue: Array<{ native?: V2Event; legacy?: GlobalEvent }> = []
    let timer: Timer | undefined
    const retryDelay = 1000
    const maxRetryDelay = 30000

    const flush = () => {
      timer = undefined
      const events = queue.splice(0, eventBatchSize)
      batch(() => {
        for (const event of events) if (event.legacy) emitter.emit("event", event.legacy)
        for (const event of events) if (event.native) for (const handler of nativeHandlers) handler(event.native)
      })
      if (queue.length > 0) schedule()
    }

    function schedule() {
      // Yield between batches so terminal input and animations can run during a burst.
      timer ??= setTimeout(flush, eventBatchInterval)
    }

    // Plugin/embedding event sources retain their compatibility envelope. The
    // native data layer receives the canonical payload at this transport boundary.
    const handleEvent = (event: GlobalEvent) => {
      const native =
        "properties" in event.payload
          ? ({
              ...event.payload,
              data: event.payload.properties,
              location: { directory: event.directory, workspaceID: event.workspace },
            } as V2Event)
          : undefined
      queue.push({ legacy: event, native })
      schedule()
    }
    const handleNativeEvent = (event: V2Event) => {
      const compatibility = compatibilityEvent(event)
      const legacy = compatibility
        ? {
            directory: event.location?.directory ?? props.directory ?? "global",
            workspace: event.location?.workspaceID,
            payload: compatibility,
          }
        : undefined
      queue.push({ native: event, legacy })
      schedule()
    }

    function startSSE() {
      sse?.abort()
      const ctrl = new AbortController()
      sse = ctrl
      ;(async () => {
        let attempt = 0
        while (true) {
          if (abort.signal.aborted || ctrl.signal.aborted) break

          await (async () => {
            const events = await sdk.v2.event.subscribe({
              signal: ctrl.signal,
              sseMaxRetryAttempts: 0,
            })
            for await (const event of events.stream) {
              if (ctrl.signal.aborted) break
              if (event.type === "server.connected") attempt = 0
              handleNativeEvent(event)
              if (queue.length >= eventBatchSize) {
                await new Promise<void>((resolve) => setTimeout(resolve, eventBatchInterval))
              }
            }
          })().catch((error: unknown) => {
            if (!abort.signal.aborted && !ctrl.signal.aborted)
              console.error("Native event subscription disconnected", error)
          })

          attempt += 1
          if (abort.signal.aborted || ctrl.signal.aborted) break

          // Exponential backoff
          const backoff = Math.min(retryDelay * 2 ** (attempt - 1), maxRetryDelay)
          await new Promise((resolve) => setTimeout(resolve, backoff))
        }
      })().catch(() => {})
    }

    onMount(async () => {
      if (props.events) {
        const unsub = await props.events.subscribe(handleEvent)
        onCleanup(unsub)

        if (Flag.POLYMATH_EXPERIMENTAL_WORKSPACES) {
          // Start syncing workspaces, it's important to do this after
          // we've started listening to events
          await sdk.sync.start().catch(() => {})
        }
      } else {
        startSSE()
      }
    })

    onCleanup(() => {
      abort.abort()
      sse?.abort()
      if (timer) clearTimeout(timer)
      queue.length = 0
      handlers.clear()
      nativeHandlers.clear()
    })

    return {
      get client() {
        return sdk
      },
      directory: props.directory,
      event: emitter,
      nativeEvent: nativeEmitter,
      fetch: props.fetch ?? fetch,
      headers: props.headers,
      url: props.url,
    }
  },
})
