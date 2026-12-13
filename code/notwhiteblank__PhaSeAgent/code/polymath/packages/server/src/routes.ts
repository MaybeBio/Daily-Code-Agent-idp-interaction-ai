import { ConfigPhaseagent } from "@polymath-ai/core/config/phaseagent"
import { Database } from "@polymath-ai/core/database/database"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { httpClient } from "@polymath-ai/core/effect/app-node-platform"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { EventV2 } from "@polymath-ai/core/event"
import { Credential } from "@polymath-ai/core/credential"
import { PermissionSaved } from "@polymath-ai/core/permission/saved"
import { PtyTicket } from "@polymath-ai/core/pty/ticket"
import { Sandbox } from "@polymath-ai/core/sandbox"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionExecution } from "@polymath-ai/core/session/execution"
import { LocationServiceMap } from "@polymath-ai/core/location-service-map"
import { SessionExecutionLocal } from "@polymath-ai/core/session/execution/local"
import { TaskTool } from "@polymath-ai/core/tool/task"
import { ToolOutputStore } from "@polymath-ai/core/tool-output-store"
import { HttpRouter, HttpServer, HttpServerRequest, HttpServerResponse } from "effect/unstable/http"
import { HttpApiBuilder } from "effect/unstable/httpapi"
import { Effect, Layer, Option } from "effect"
import { Api } from "./api"
import { ServerAuth } from "./auth"
import { handlers } from "./handlers"
import { authorizationLayer, credentialFromRequest } from "./middleware/authorization"
import { schemaErrorLayer } from "./middleware/schema-error"
import { PtyEnvironment } from "./pty-environment"
import { layer as locationLayer } from "./location"
import { sessionLocationLayer } from "./middleware/session-location"

const applicationServices = LayerNode.group([
  Database.node,
  EventV2.node,
  httpClient,
  ToolOutputStore.cleanupNode,
  SessionV2.node,
  TaskTool.node,
  PermissionSaved.node,
  PtyTicket.node,
  Credential.node,
  PtyEnvironment.node,
  LocationServiceMap.node,
])

export function createRoutes(password?: string) {
  return makeRoutes(
    password
      ? ServerAuth.Config.configLayer({ username: "polymath", password: Option.some(password) })
      : ServerAuth.Config.layer,
  )
}

export function createEmbeddedRoutes() {
  return makeRoutes(ServerAuth.Config.configLayer({ username: "polymath", password: Option.none() }))
}

const SANDBOX_MODES = new Set<Sandbox.Mode>(["read-only", "default", "auto", "auto-full", "full-access"])

const sandboxModeRequest = Effect.gen(function* () {
  const request = yield* HttpServerRequest.HttpServerRequest
  const auth = yield* ServerAuth.Config
  if (ServerAuth.required(auth) && !ServerAuth.authorized(yield* credentialFromRequest(request), auth)) return
  return request
})

const projectScope = (directory: string) =>
  Effect.promise(async () => (await ConfigPhaseagent.findProjectRoot(directory)) ?? directory)

const sandboxModeRoutes = <E, R>(auth: Layer.Layer<ServerAuth.Config, E, R>) =>
  Layer.mergeAll(
    HttpRouter.add(
      "GET",
      "/api/sandbox-mode",
      Effect.gen(function* () {
        const request = yield* sandboxModeRequest.pipe(Effect.provide(auth))
        if (!request) return HttpServerResponse.jsonUnsafe({ error: "Authentication required" }, { status: 401 })
        const url = new URL(request.url, "http://localhost")
        const sessionID = url.searchParams.get("sessionID") ?? undefined
        const headerDir = request.headers["x-polymath-directory"]
        const directory = url.searchParams.get("directory") ?? (typeof headerDir === "string" ? headerDir : undefined)
        const mode = Sandbox.resolveRuntimeMode({
          sessionID,
          directory: directory ? yield* projectScope(directory) : undefined,
        })
        return HttpServerResponse.jsonUnsafe({ mode })
      }),
    ),
    HttpRouter.add(
      "POST",
      "/api/sandbox-mode",
      Effect.gen(function* () {
        const request = yield* sandboxModeRequest.pipe(Effect.provide(auth))
        if (!request) return HttpServerResponse.jsonUnsafe({ error: "Authentication required" }, { status: 401 })
        const body = (yield* request.json.pipe(Effect.catch(() => Effect.succeed(undefined)))) as
          | { mode?: unknown; sessionID?: unknown; directory?: unknown }
          | undefined
        const mode = typeof body?.mode === "string" ? (body.mode as Sandbox.Mode) : undefined
        if (!mode || !SANDBOX_MODES.has(mode)) {
          return HttpServerResponse.jsonUnsafe({ error: "Invalid sandbox mode" }, { status: 400 })
        }
        const hasSession = typeof body?.sessionID === "string" && body.sessionID.length > 0
        const hasDir = typeof body?.directory === "string" && body.directory.length > 0
        if (hasSession) {
          Sandbox.setRuntimeMode(body.sessionID as string, mode)
        }
        if (hasDir) {
          Sandbox.setRuntimeMode(yield* projectScope(body.directory as string), mode)
        }
        if (!hasSession && !hasDir) {
          Sandbox.setRuntimeMode("global", mode)
        }
        return HttpServerResponse.jsonUnsafe({ mode })
      }),
    ),
  )

function makeRoutes<AuthError, AuthServices>(auth: Layer.Layer<ServerAuth.Config, AuthError, AuthServices>) {
  const serviceLayer = AppNodeBuilder.build(applicationServices, [[SessionExecution.node, SessionExecutionLocal.node]])

  const apiLayer = HttpApiBuilder.layer(Api, { openapiPath: "/openapi.json" }).pipe(
    Layer.provide(handlers),
    Layer.provide(sessionLocationLayer),
    Layer.provide(locationLayer),
    Layer.provide(authorizationLayer),
    Layer.provide(schemaErrorLayer),
    Layer.provide(auth),
    Layer.provide(serviceLayer),
  )

  return Layer.mergeAll(apiLayer, sandboxModeRoutes(auth))
}

export const routes = createRoutes()

export const webHandler = () =>
  HttpRouter.toWebHandler(routes.pipe(Layer.provide(HttpServer.layerServices)), { disableLogger: true })
