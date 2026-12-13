import type { Event, V2Event } from "@polymath-ai/sdk/v2"
import { useSDK } from "./sdk"

type EventMetadata = {
  directory: string
  workspace: string | undefined
}

export function useEvent() {
  const sdk = useSDK()

  function subscribe(handler: (event: Event, metadata: EventMetadata) => void) {
    return sdk.event.on("event", (event) => {
      if (event.payload.type === "sync") {
        return
      }

      handler(event.payload, { directory: event.directory, workspace: event.workspace })
    })
  }

  function on<T extends Event["type"]>(
    type: T,
    handler: (event: Extract<Event, { type: T }>, metadata: EventMetadata) => void,
  ) {
    return subscribe((event: Event, metadata: EventMetadata) => {
      if (event.type !== type) return
      handler(event as Extract<Event, { type: T }>, metadata)
    })
  }

  return {
    subscribe,
    on,
  }
}

/** The server's native /api/event payload, without the compatibility properties envelope. */
export function useNativeEvent() {
  const sdk = useSDK()
  return {
    subscribe: sdk.nativeEvent.on,
    on<T extends V2Event["type"]>(type: T, handler: (event: Extract<V2Event, { type: T }>) => void) {
      return sdk.nativeEvent.on((event) => {
        if (event.type === type) handler(event as Extract<V2Event, { type: T }>)
      })
    },
  }
}
