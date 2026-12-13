import { describe, expect } from "bun:test"
import { Effect, Fiber, Layer, Random, Ref, Stream } from "effect"
import { TestClock } from "effect/testing"
import { HttpClient, HttpClientError, HttpClientRequest, HttpClientResponse } from "effect/unstable/http"
import { LLM, ToolDefinition } from "../src"
import { LLMClient, RequestExecutor } from "../src/route"
import { OpenAICompatibleChat } from "../src/protocols/openai-compatible-chat"
import { runtimeLayer } from "./lib/http"
import { it } from "./lib/effect"

const request = HttpClientRequest.post("https://provider.test/chat").pipe(HttpClientRequest.bodyText("{}"))
const midpoint = { nextDoubleUnsafe: () => 0.5, nextIntUnsafe: () => 0 }
const connection = (attempts: Ref.Ref<number>, failures = Infinity, encode = false, body = "ok") =>
  Layer.succeed(
    HttpClient.HttpClient,
    HttpClient.make((request) =>
      Effect.gen(function* () {
        const index = yield* Ref.getAndUpdate(attempts, (n) => n + 1)
        if (index < failures)
          return yield* new HttpClientError.HttpClientError({
            reason: encode
              ? new HttpClientError.EncodeError({ request, cause: "cannot encode" })
              : new HttpClientError.TransportError({ request, cause: "connection reset" }),
          })
        return HttpClientResponse.fromWeb(
          request,
          new Response(body, { headers: { "content-type": "text/event-stream" } }),
        )
      }),
    ),
  )

describe("pre-response transport recovery", () => {
  it.effect("retries an opted-in reusable request and returns the second response", () =>
    Effect.gen(function* () {
      const attempts = yield* Ref.make(0)
      yield* Effect.gen(function* () {
        const executor = yield* RequestExecutor.Service
        const fiber = yield* executor.execute(request, { retryTransport: true }).pipe(Effect.forkChild)
        yield* TestClock.adjust(500)
        expect((yield* Fiber.join(fiber)).status).toBe(200)
        expect(yield* Ref.get(attempts)).toBe(2)
      }).pipe(Effect.provide(RequestExecutor.layer.pipe(Layer.provide(connection(attempts, 1)))))
    }).pipe(Effect.provideService(Random.Random, midpoint)),
  )

  it.effect("stops after two retries and preserves the transport failure", () =>
    Effect.gen(function* () {
      const attempts = yield* Ref.make(0)
      yield* Effect.gen(function* () {
        const executor = yield* RequestExecutor.Service
        const fiber = yield* executor.execute(request, { retryTransport: true }).pipe(Effect.flip, Effect.forkChild)
        yield* TestClock.adjust(1_500)
        expect((yield* Fiber.join(fiber)).reason).toMatchObject({ _tag: "Transport", kind: "TransportError" })
        expect(yield* Ref.get(attempts)).toBe(3)
      }).pipe(Effect.provide(RequestExecutor.layer.pipe(Layer.provide(connection(attempts)))))
    }).pipe(Effect.provideService(Random.Random, midpoint)),
  )

  it.effect("requires opt-in and never retries encoding failures or streaming request bodies", () =>
    Effect.gen(function* () {
      for (const mode of ["default", "encode", "stream"]) {
        const attempts = yield* Ref.make(0)
        yield* Effect.gen(function* () {
          const executor = yield* RequestExecutor.Service
          yield* executor
            .execute(
              mode === "stream"
                ? request.pipe(HttpClientRequest.bodyStream(Stream.make(new Uint8Array([1]))))
                : request,
              { retryTransport: mode !== "default" },
            )
            .pipe(Effect.flip)
          expect(yield* Ref.get(attempts)).toBe(1)
        }).pipe(
          Effect.provide(RequestExecutor.layer.pipe(Layer.provide(connection(attempts, Infinity, mode === "encode")))),
        )
      }
    }),
  )

  it.effect("interruption cancels backoff without another request", () =>
    Effect.gen(function* () {
      const attempts = yield* Ref.make(0)
      yield* Effect.gen(function* () {
        const executor = yield* RequestExecutor.Service
        const fiber = yield* executor.execute(request, { retryTransport: true }).pipe(Effect.forkChild)
        yield* Effect.yieldNow
        yield* Fiber.interrupt(fiber)
        yield* TestClock.adjust(10_000)
        expect(yield* Ref.get(attempts)).toBe(1)
      }).pipe(Effect.provide(RequestExecutor.layer.pipe(Layer.provide(connection(attempts)))))
    }),
  )

  it.effect("the compatible chat route opts in for local tools only", () =>
    Effect.gen(function* () {
      const attempts = yield* Ref.make(0)
      const model = OpenAICompatibleChat.route
        .with({ endpoint: { baseURL: "https://provider.test" } })
        .model({ id: "test", provider: "deepseek" })
      const body =
        'data: {"id":"1","choices":[{"index":0,"delta":{"role":"assistant","content":"ok"},"finish_reason":null}]}\n\ndata: {"id":"1","choices":[{"index":0,"delta":{},"finish_reason":"stop"}]}\n\ndata: [DONE]\n\n'
      const fiber = yield* LLMClient.generate(
        LLM.request({
          model,
          prompt: "test",
          tools: [ToolDefinition.make({ name: "read_local", description: "read", inputSchema: { type: "object" } })],
        }),
      ).pipe(Effect.provide(runtimeLayer(connection(attempts, 1, false, body))), Effect.forkChild)
      yield* TestClock.adjust(500)
      yield* Fiber.join(fiber)
      expect(yield* Ref.get(attempts)).toBe(2)
    }).pipe(Effect.provideService(Random.Random, midpoint)),
  )

  it.effect("custom body overlays retain conservative no-replay behavior", () =>
    Effect.gen(function* () {
      const attempts = yield* Ref.make(0)
      const model = OpenAICompatibleChat.route
        .with({ endpoint: { baseURL: "https://provider.test" } })
        .model({ id: "test", provider: "deepseek" })
      yield* LLMClient.generate(
        LLM.request({ model, prompt: "test", http: { body: { custom_remote_action: true } } }),
      ).pipe(Effect.provide(runtimeLayer(connection(attempts))), Effect.flip)
      expect(yield* Ref.get(attempts)).toBe(1)
    }),
  )

  it.effect("does not replay after response headers when the body stream fails", () =>
    Effect.gen(function* () {
      const attempts = yield* Ref.make(0)
      yield* Effect.gen(function* () {
        const executor = yield* RequestExecutor.Service
        const response = yield* executor.execute(request, { retryTransport: true })
        yield* response.stream.pipe(Stream.runDrain, Effect.flip)
        expect(yield* Ref.get(attempts)).toBe(1)
      }).pipe(
        Effect.provide(
          RequestExecutor.layer.pipe(
            Layer.provide(
              Layer.succeed(
                HttpClient.HttpClient,
                HttpClient.make((request) =>
                  Ref.update(attempts, (n) => n + 1).pipe(
                    Effect.as(
                      HttpClientResponse.fromWeb(
                        request,
                        new Response(
                          new ReadableStream({
                            start(controller) {
                              controller.error(new Error("stream reset"))
                            },
                          }),
                        ),
                      ),
                    ),
                  ),
                ),
              ),
            ),
          ),
        ),
      )
    }),
  )
})
