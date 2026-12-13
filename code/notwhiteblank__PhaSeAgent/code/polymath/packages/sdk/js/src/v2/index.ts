export * from "./client.js"
export * from "./server.js"

import { createPolymathClient } from "./client.js"
import { createPolymathServer } from "./server.js"
import type { ServerOptions } from "./server.js"

export * as data from "./data.js"

export async function createPolymath(options?: ServerOptions) {
  const server = await createPolymathServer({
    ...options,
  })

  const client = createPolymathClient({
    baseUrl: server.url,
  })

  return {
    client,
    server,
  }
}
