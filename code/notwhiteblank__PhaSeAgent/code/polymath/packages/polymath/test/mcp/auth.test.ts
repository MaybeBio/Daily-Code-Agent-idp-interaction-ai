import { expect, test } from "bun:test"
import { setTimeout as sleep } from "node:timers/promises"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { Effect, Layer } from "effect"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { McpAuth } from "../../src/mcp/auth"

function authFile() {
  let raw = ""
  let activeWrites = 0
  let sawOverlap = false

  const fsLayer = Layer.effect(
    FSUtil.Service,
    Effect.gen(function* () {
      const fs = yield* FSUtil.Service

      return FSUtil.Service.of({
        ...fs,
        readJson: (file) =>
          file.endsWith("mcp-auth.json")
            ? Effect.try({
                try: () => {
                  if (!raw) throw new Error("mcp-auth.json missing")
                  return JSON.parse(raw)
                },
                catch: (cause) => new FSUtil.FileSystemError({ method: "readJson", cause }),
              })
            : fs.readJson(file),
        writeJson: (file, value, mode) =>
          file.endsWith("mcp-auth.json")
            ? Effect.promise(async () => {
                activeWrites++
                sawOverlap = sawOverlap || activeWrites > 1
                raw = ""
                await sleep(10)
                const next = JSON.stringify(value, null, 2)
                raw = sawOverlap ? `${next}\n}` : next
                activeWrites--
              })
            : fs.writeJson(file, value, mode),
      })
    }),
  ).pipe(Layer.provide(AppNodeBuilder.build(FSUtil.node)))

  return { fsLayer, raw: () => raw }
}

function authService(fsLayer: Layer.Layer<FSUtil.Service>) {
  return McpAuth.Service.use((auth) => Effect.succeed(auth)).pipe(
    Effect.provide(AppNodeBuilder.build(McpAuth.node, [[FSUtil.node, fsLayer]])),
  )
}

test("serializes concurrent auth file updates across service instances", async () => {
  const file = authFile()

  await Effect.runPromise(
    Effect.gen(function* () {
      const first = yield* authService(file.fsLayer)
      const second = yield* authService(file.fsLayer)

      yield* Effect.all(
        [
          first.updateTokens("posthog", { accessToken: "access-token" }, "https://mcp.posthog.com/mcp"),
          second.updateClientInfo("posthog", { clientId: "client-id" }, "https://mcp.posthog.com/mcp"),
        ],
        { concurrency: "unbounded" },
      )

      const entry = yield* first.get("posthog")
      expect(entry?.tokens?.accessToken).toBe("access-token")
      expect(entry?.clientInfo?.clientId).toBe("client-id")
      expect(entry?.serverUrl).toBe("https://mcp.posthog.com/mcp")
      expect(() => JSON.parse(file.raw())).not.toThrow()
    }),
  )
})

test("legacy logout revokes native endpoint copies while retaining other server names", async () => {
  const file = authFile()
  await Effect.runPromise(
    Effect.gen(function* () {
      const auth = yield* authService(file.fsLayer)
      const native = `server:${"a".repeat(64)}`
      const unrelated = `server:other:${"b".repeat(64)}`
      yield* auth.set("server", { tokens: { accessToken: "old" } })
      yield* auth.set(native, { tokens: { accessToken: "native" } })
      yield* auth.set(unrelated, { tokens: { accessToken: "other" } })
      yield* auth.remove("server")
      expect(yield* auth.get("server")).toBeUndefined()
      expect(yield* auth.get(native)).toBeUndefined()
      expect((yield* auth.get(unrelated))?.tokens?.accessToken).toBe("other")
      yield* auth.set(native, { tokens: { accessToken: "stale" } })
      yield* auth.updateTokens("server", { accessToken: "renewed" })
      expect(yield* auth.get(native)).toBeUndefined()
      expect((yield* auth.get("server"))?.tokens?.accessToken).toBe("renewed")
    }),
  )
})
