import { Credential } from "@polymath-ai/core/credential"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Observability } from "@polymath-ai/core/observability"
import { PermissionSaved } from "@polymath-ai/core/permission/saved"
import { createEmbeddedRoutes } from "@polymath-ai/server/routes"
import { Context, Effect, Layer, Scope } from "effect"
import { HttpRouter, HttpServer } from "effect/unstable/http"
import fs from "node:fs"
import path from "node:path"

export interface EmbeddedTransport {
  readonly url: string
  readonly headers?: RequestInit["headers"]
  readonly fetch: typeof globalThis.fetch
}

const legacyDefaults: Record<string, unknown> = {
  "/config/providers": { providers: [], default: {} },
  "/provider": { all: [], default: {}, connected: [] },
  "/agent": [],
  "/config": {},
}

export function appendRuntimeLog(kind: string, detail: unknown) {
  const target = process.env.POLYMATH_LOG_FILE?.trim()
  if (!target) return
  const text = detail instanceof Error ? (detail.stack ?? `${detail.name}: ${detail.message}`) : String(detail)
  fs.mkdirSync(path.dirname(target), { recursive: true })
  fs.appendFileSync(
    target,
    `timestamp=${new Date().toISOString()} level=Error kind=${kind} detail=${JSON.stringify(text)}\n`,
    "utf8",
  )
}

export function createEmbeddedTransport(): Effect.Effect<EmbeddedTransport, unknown, Scope.Scope> {
  return Effect.gen(function* () {
    const onUncaught = (error: Error) => appendRuntimeLog("uncaughtException", error)
    const onUnhandled = (reason: unknown) => appendRuntimeLog("unhandledRejection", reason)
    yield* Effect.acquireRelease(
      Effect.sync(() => {
        process.on("uncaughtException", onUncaught)
        process.on("unhandledRejection", onUnhandled)
      }),
      () =>
        Effect.sync(() => {
          process.off("uncaughtException", onUncaught)
          process.off("unhandledRejection", onUnhandled)
        }),
    )

    const scope = yield* Scope.Scope
    const memoMap = yield* Layer.makeMemoMap
    const context = yield* Layer.buildWithMemoMap(
      AppNodeBuilder.build(LayerNode.group([Credential.node, PermissionSaved.node])),
      memoMap,
      scope,
    )
    const credentials = Context.get(context, Credential.Service)
    const permissions = Context.get(context, PermissionSaved.Service)
    const web = yield* Effect.acquireRelease(
      Effect.sync(() =>
        HttpRouter.toWebHandler(
          createEmbeddedRoutes().pipe(
            HttpRouter.provideRequest(
              Layer.mergeAll(
                Layer.succeed(Credential.Service, credentials),
                Layer.succeed(PermissionSaved.Service, permissions),
              ),
            ),
            Layer.provide(HttpServer.layerServices),
            Layer.provide(Observability.layer),
          ),
          { disableLogger: true, memoMap },
        ),
      ),
      (handle) => Effect.promise(handle.dispose),
    )

    const embeddedFetch = Object.assign(
      async (input: RequestInfo | URL, init?: RequestInit) => {
        const request = input instanceof Request && init === undefined ? input : new Request(input, init)
        const response = await web.handler(request).catch((error: unknown) => {
          appendRuntimeLog("embeddedHandlerReject", `${request.method} ${request.url}: ${String(error)}`)
          throw error
        })
        if (response.status >= 500) {
          const clone = response.clone()
          void clone
            .text()
            .then((body) => appendRuntimeLog("http500", `${request.method} ${request.url} -> ${response.status} ${body}`))
            .catch(() => undefined)
        }
        if (response.status !== 404) return response
        const fallback = legacyDefaults[new URL(request.url).pathname]
        if (fallback === undefined) return response
        return Response.json(fallback)
      },
      { preconnect: globalThis.fetch.preconnect },
    ) satisfies typeof globalThis.fetch

    return {
      url: "http://polymath.local",
      fetch: embeddedFetch,
    }
  })
}

export * as Embedded from "./embedded"
