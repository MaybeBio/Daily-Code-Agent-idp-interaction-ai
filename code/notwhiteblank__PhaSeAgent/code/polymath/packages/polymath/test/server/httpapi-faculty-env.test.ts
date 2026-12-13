import { describe, expect } from "bun:test"
import { NodeHttpServer, NodeServices } from "@effect/platform-node"
import { Flag } from "@polymath-ai/core/flag/flag"
import { InstancePaths } from "../../src/server/routes/instance/httpapi/groups/instance"
import { HttpApiApp } from "../../src/server/routes/instance/httpapi/server"
import { Effect, Layer } from "effect"
import { HttpClient, HttpClientRequest, HttpRouter, HttpServer } from "effect/unstable/http"
import * as Socket from "effect/unstable/socket/Socket"
import type { ConfigV1 } from "@polymath-ai/core/v1/config/config"
import { resetDatabase } from "../fixture/db"
import { tmpdirScoped } from "../fixture/fixture"
import { testEffect } from "../lib/effect"

const testStateLayer = Layer.effectDiscard(
  Effect.gen(function* () {
    const originalWorkspaces = Flag.POLYMATH_EXPERIMENTAL_WORKSPACES
    Flag.POLYMATH_EXPERIMENTAL_WORKSPACES = true
    yield* Effect.promise(() => resetDatabase())
    yield* Effect.addFinalizer(() =>
      Effect.promise(async () => {
        Flag.POLYMATH_EXPERIMENTAL_WORKSPACES = originalWorkspaces
        await resetDatabase()
      }),
    )
  }),
)

const servedRoutes: Layer.Layer<never, Error, HttpServer.HttpServer> = HttpRouter.serve(HttpApiApp.routes, {
  disableListenLog: true,
  disableLogger: true,
})

const httpApiServerLayer = servedRoutes.pipe(
  Layer.provide(Socket.layerWebSocketConstructorGlobal),
  Layer.provideMerge(NodeHttpServer.layerTest),
  Layer.provideMerge(NodeServices.layer),
)

const it = testEffect(Layer.mergeAll(testStateLayer, httpApiServerLayer))

const directoryHeader = (dir: string) => HttpClientRequest.setHeader("x-polymath-directory", dir)

const facultyConfig = (): Partial<ConfigV1.Info> => ({
  $schema: "https://opencode.ai/config.json",
  faculty: {
    "http-test": {
      base: "overlay",
      prompt: "test prompt",
      environments: ["phasepred"],
    },
    "http-noenv": {
      base: "overlay",
      prompt: "no env prompt",
    },
  },
})

function pathFor(path: string, params: Record<string, string>) {
  return Object.entries(params).reduce((result, [key, value]) => result.replace(`:${key}`, value), path)
}

describe("faculty env HttpApi", () => {
  it.live("GET missing faculty returns a typed 404", () =>
    Effect.gen(function* () {
      const dir = yield* tmpdirScoped({ git: true, config: facultyConfig })
      const response = yield* HttpClientRequest.get(pathFor(InstancePaths.facultyEnv, { name: "missing" })).pipe(
        directoryHeader(dir),
        HttpClient.execute,
      )
      expect(response.status).toBe(404)
      expect(yield* response.json).toMatchObject({
        _tag: "FacultyNotFoundError",
        name: "missing",
        message: "Faculty not found: missing",
      })
    }),
  )

  it.live("GET returns the referenced env status", () =>
    Effect.gen(function* () {
      const dir = yield* tmpdirScoped({ git: true, config: facultyConfig })
      const response = yield* HttpClientRequest.get(pathFor(InstancePaths.facultyEnv, { name: "http-test" })).pipe(
        directoryHeader(dir),
        HttpClient.execute,
      )
      expect(response.status).toBe(200)
      const body = yield* response.json
      expect(body).toEqual([
        expect.objectContaining({
          env: "phasepred",
          path: expect.any(String),
        }),
      ])
    }),
  )

  it.live("GET for a faculty without environments returns an empty list", () =>
    Effect.gen(function* () {
      const dir = yield* tmpdirScoped({ git: true, config: facultyConfig })
      const response = yield* HttpClientRequest.get(pathFor(InstancePaths.facultyEnv, { name: "http-noenv" })).pipe(
        directoryHeader(dir),
        HttpClient.execute,
      )
      expect(response.status).toBe(200)
      expect(yield* response.json).toEqual([])
    }),
  )
})
