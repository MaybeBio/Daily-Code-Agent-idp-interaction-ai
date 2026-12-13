import { EOL } from "os"
import { createPolymathClient } from "@polymath-ai/sdk/v2/client"
import { Effect } from "effect"
import { Commands } from "../../commands"
import { Runtime } from "../../../framework/runtime"
import { createEmbeddedTransport } from "../../../services/embedded"

export default Runtime.handler(
  Commands.commands.debug.commands.agents,
  Effect.fn("cli.debug.agents")(function* () {
    yield* Effect.scoped(
      Effect.gen(function* () {
        const transport = yield* createEmbeddedTransport()
        const client = createPolymathClient({
          baseUrl: transport.url,
          fetch: transport.fetch,
          headers: transport.headers,
        })
        const response = yield* Effect.promise(() => client.v2.agent.list({ location: { directory: process.cwd() } }))
        process.stdout.write(
          JSON.stringify(
            response.data?.data.toSorted((a, b) => a.id.localeCompare(b.id)),
            null,
            2,
          ) + EOL,
        )
      }),
    )
  }),
)
