export * as WebSearchTool from "./websearch"

import { ToolFailure } from "@polymath-ai/llm"
import { Context, Duration, Effect, Layer, Schema } from "effect"
import { HttpClient, HttpClientRequest } from "effect/unstable/http"
import { makeLocationNode } from "../effect/app-node"
import { LayerNodePlatform } from "../effect/app-node-platform"
import { truthy } from "../flag/flag"
import { InstallationVersion } from "../installation/version"
import { PositiveInt } from "../schema"
import { PermissionV2 } from "../permission"
import { Tool } from "./tool"
import { Tools } from "./tools"
import { collectBoundedResponseBody } from "./http-body"
import { checksum } from "../util/encode"
import { ToolRegistry } from "./registry"

export const name = "websearch"
export const NO_RESULTS = "No search results found. Please try a different query."
export const DEEPSEEK_SEARCH_URL = "https://api.deepseek.com/v1/tools/search"
export const EXA_URL = "https://mcp.exa.ai/mcp"
export const PARALLEL_URL = "https://search.parallel.ai/mcp"
export const MAX_NUM_RESULTS = 50
export const MAX_CONTEXT_CHARACTERS = 50_000
export const MAX_RESPONSE_BYTES = 256 * 1024
export const MAX_DEEPSEEK_RESPONSE_BYTES = 2 * 1024 * 1024

/**
 * Provider-independent local web search retained in V2 core for launch parity.
 * Uses DeepSeek Search API when DEEPSEEK_API_KEY is configured, with Exa/Parallel retained as fallbacks.
 */
export const description = `Search the web using the session's web search provider (DeepSeek Search when DEEPSEEK_API_KEY is configured; supports operators like site:, -site:, quoted phrases, and queries up to 128 characters). Use this for current information beyond knowledge cutoff.

Optional controls support result count (up to 50), live crawling / full page content ('preferred' or type='deep'), and maximum context characters.

The current year is ${new Date().getFullYear()}. Use this year when searching for recent information or current events.`

export const Input = Schema.Struct({
  query: Schema.String.annotate({ description: "Websearch query" }),
  numResults: Schema.optional(PositiveInt.check(Schema.isLessThanOrEqualTo(MAX_NUM_RESULTS))).annotate({
    description: `Number of search results to return (default: 8, maximum: ${MAX_NUM_RESULTS})`,
  }),
  livecrawl: Schema.optional(Schema.Literals(["fallback", "preferred"])).annotate({
    description:
      "Live crawl mode - 'fallback': use live crawling as backup if cached unavailable, 'preferred': prioritize live crawling (default: 'fallback')",
  }),
  type: Schema.optional(Schema.Literals(["auto", "fast", "deep"])).annotate({
    description: "Search type - 'auto': balanced search (default), 'fast': quick results, 'deep': comprehensive search",
  }),
  contextMaxCharacters: Schema.optional(PositiveInt.check(Schema.isLessThanOrEqualTo(MAX_CONTEXT_CHARACTERS))).annotate(
    {
      description: `Maximum characters for context string optimized for models (default: 10000, maximum: ${MAX_CONTEXT_CHARACTERS})`,
    },
  ),
})

export const Provider = Schema.Literals(["deepseek", "exa", "parallel"])
export type Provider = typeof Provider.Type

export interface Config {
  readonly provider?: Provider
  readonly enableExa: boolean
  readonly enableParallel: boolean
  readonly deepseekApiKey?: string
  readonly deepseekSearchUrl?: string
  readonly exaApiKey?: string
  readonly parallelApiKey?: string
}

export class ConfigService extends Context.Service<ConfigService, Config>()("@polymath/v2/WebSearchConfig") {}

/** Isolates the retained product environment contract from the generic tool implementation. */
export const defaultConfigLayer = Layer.sync(ConfigService, () =>
  ConfigService.of({
    provider:
      process.env.POLYMATH_WEBSEARCH_PROVIDER === "deepseek" ||
      process.env.POLYMATH_WEBSEARCH_PROVIDER === "exa" ||
      process.env.POLYMATH_WEBSEARCH_PROVIDER === "parallel"
        ? process.env.POLYMATH_WEBSEARCH_PROVIDER
        : undefined,
    enableExa: truthy("POLYMATH_EXPERIMENTAL") || truthy("POLYMATH_ENABLE_EXA") || truthy("POLYMATH_EXPERIMENTAL_EXA"),
    enableParallel: truthy("POLYMATH_ENABLE_PARALLEL") || truthy("POLYMATH_EXPERIMENTAL_PARALLEL"),
    deepseekApiKey: process.env.DEEPSEEK_API_KEY,
    deepseekSearchUrl: process.env.DEEPSEEK_SEARCH_URL ?? DEEPSEEK_SEARCH_URL,
    exaApiKey: process.env.EXA_API_KEY,
    parallelApiKey: process.env.PARALLEL_API_KEY,
  }),
)

export const configNode = makeLocationNode({ service: ConfigService, layer: defaultConfigLayer, deps: [] })

export function selectProvider(
  sessionID: string,
  flags: Pick<Config, "enableExa" | "enableParallel" | "deepseekApiKey"> = {
    enableExa: false,
    enableParallel: false,
  },
  override?: Provider,
): Provider {
  if (override) return override
  if (flags.enableParallel) return "parallel"
  if (flags.enableExa) return "exa"
  if (flags.deepseekApiKey) return "deepseek"
  return Number.parseInt(checksum(sessionID) ?? "0", 36) % 2 === 0 ? "exa" : "parallel"
}

const McpResult = Schema.Struct({
  result: Schema.Struct({
    content: Schema.Array(Schema.Struct({ type: Schema.String, text: Schema.String })),
  }),
})
const decodeMcpResult = Schema.decodeUnknownEffect(Schema.fromJsonString(McpResult))

const parsePayload = (payload: string) =>
  Effect.gen(function* () {
    const trimmed = payload.trim()
    if (!trimmed.startsWith("{")) return undefined
    return (yield* decodeMcpResult(trimmed)).result.content.find((item) => item.text)?.text
  })

export const parseResponse = Effect.fn("WebSearchTool.parseResponse")(function* (body: string) {
  const trimmed = body.trim()
  const direct = trimmed ? yield* parsePayload(trimmed) : undefined
  if (direct) return direct
  for (const line of body.split("\n")) {
    if (!line.startsWith("data: ")) continue
    const data = yield* parsePayload(line.substring(6))
    if (data) return data
  }
  return undefined
})

const ExaArgs = Schema.Struct({
  query: Schema.String,
  type: Schema.String,
  numResults: Schema.Number,
  livecrawl: Schema.String,
  contextMaxCharacters: Schema.optional(Schema.Number),
})
const ParallelArgs = Schema.Struct({
  objective: Schema.String,
  search_queries: Schema.Array(Schema.String),
  session_id: Schema.String,
})
const McpRequest = <F extends Schema.Struct.Fields>(args: Schema.Struct<F>) =>
  Schema.Struct({
    jsonrpc: Schema.Literal("2.0"),
    id: Schema.Literal(1),
    method: Schema.Literal("tools/call"),
    params: Schema.Struct({ name: Schema.String, arguments: args }),
  })

const exaUrl = (apiKey: string | undefined) => {
  if (!apiKey) return EXA_URL
  const url = new URL(EXA_URL)
  url.searchParams.set("exaApiKey", apiKey)
  return url.toString()
}

const callMcp = <F extends Schema.Struct.Fields>(
  http: HttpClient.HttpClient,
  url: string,
  tool: string,
  args: Schema.Struct<F>,
  value: Schema.Struct.Type<F>,
  headers: Record<string, string> = {},
) =>
  Effect.gen(function* () {
    const request = yield* HttpClientRequest.post(url).pipe(
      HttpClientRequest.accept("application/json, text/event-stream"),
      HttpClientRequest.setHeaders(headers),
      HttpClientRequest.schemaBodyJson(McpRequest(args))({
        jsonrpc: "2.0" as const,
        id: 1 as const,
        method: "tools/call" as const,
        params: { name: tool, arguments: value },
      }),
    )
    return yield* Effect.gen(function* () {
      const response = yield* HttpClient.filterStatusOk(http).execute(request)
      const body = yield* collectBoundedResponseBody(
        response,
        MAX_RESPONSE_BYTES,
        () => new Error(`${tool} response exceeded ${MAX_RESPONSE_BYTES} bytes`),
      )
      return yield* parseResponse(body.toString("utf8"))
    }).pipe(
      Effect.timeoutOrElse({
        duration: Duration.seconds(25),
        orElse: () => Effect.fail(new Error(`${tool} request timed out`)),
      }),
    )
  })

const DeepSeekSearchRequest = Schema.Struct({
  query: Schema.String,
  count: Schema.Number,
  need_content: Schema.Boolean,
})

interface DeepSeekSearchResultItem {
  readonly title?: unknown
  readonly url?: unknown
  readonly snippet?: unknown
  readonly summary?: unknown
  readonly content?: unknown
  readonly date?: unknown
  readonly rerank_score?: unknown
  readonly authority?: unknown
}

export function truncateDeepSeekQuery(query: string): string {
  return [...query.trim()].slice(0, 128).join("")
}

export function formatDeepSeekSearchResults(
  results: ReadonlyArray<DeepSeekSearchResultItem>,
  maxCharacters?: number,
): string | undefined {
  if (!results.length) return undefined
  const blocks: string[] = []
  for (let i = 0; i < results.length; i++) {
    const item = results[i]
    const title = typeof item.title === "string" && item.title.trim() ? item.title.trim() : "Untitled"
    const url = typeof item.url === "string" ? item.url.trim() : ""
    const date = typeof item.date === "string" && item.date.trim() ? ` (${item.date.trim()})` : ""
    const summary =
      typeof item.summary === "string" && item.summary.trim()
        ? item.summary.trim()
        : typeof item.snippet === "string"
          ? item.snippet.trim()
          : ""
    const content = typeof item.content === "string" && item.content.trim() ? item.content.trim() : ""
    const lines = [`### ${i + 1}. ${title}${date}`]
    if (url) lines.push(`URL: ${url}`)
    if (summary) lines.push(summary)
    if (content) lines.push(`\n${content}`)
    blocks.push(lines.join("\n"))
  }
  const joined = blocks.join("\n\n---\n\n")
  if (maxCharacters && joined.length > maxCharacters) {
    return `${joined.slice(0, maxCharacters)}\n\n[Truncated to ${maxCharacters} characters]`
  }
  return joined
}

const callDeepSeekSearch = (
  http: HttpClient.HttpClient,
  url: string,
  apiKey: string,
  input: typeof Input.Type,
) =>
  Effect.gen(function* () {
    const query = truncateDeepSeekQuery(input.query)
    if (!query) return undefined
    const count = Math.max(1, Math.min(50, input.numResults ?? 10))
    const needContent = input.livecrawl === "preferred" || input.type === "deep"
    const request = yield* HttpClientRequest.post(url).pipe(
      HttpClientRequest.accept("application/json"),
      HttpClientRequest.setHeaders({ Authorization: `Bearer ${apiKey}` }),
      HttpClientRequest.schemaBodyJson(DeepSeekSearchRequest)({
        query,
        count,
        need_content: needContent,
      }),
    )
    const body = yield* Effect.gen(function* () {
      const response = yield* HttpClient.filterStatusOk(http).execute(request)
      return yield* collectBoundedResponseBody(
        response,
        MAX_DEEPSEEK_RESPONSE_BYTES,
        () => new Error(`DeepSeek search response exceeded ${MAX_DEEPSEEK_RESPONSE_BYTES} bytes`),
      )
    }).pipe(
      Effect.timeoutOrElse({
        duration: Duration.seconds(25),
        orElse: () => Effect.fail(new Error("DeepSeek search request timed out")),
      }),
    )
    const parsed = JSON.parse(body.toString("utf8")) as { results?: ReadonlyArray<DeepSeekSearchResultItem> }
    return formatDeepSeekSearchResults(parsed.results ?? [], input.contextMaxCharacters)
  })

const Output = Schema.Struct({
  provider: Provider,
  text: Schema.String,
})

const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const tools = yield* Tools.Service
    const http = yield* HttpClient.HttpClient
    const config = yield* ConfigService
    const permission = yield* PermissionV2.Service

    yield* tools
      .register({
        [name]: Tool.make({
          description,
          input: Input,
          output: Output,
          toModelOutput: ({ output }) => [{ type: "text", text: output.text }],
          execute: (input, context) => {
            const provider = selectProvider(context.sessionID, config, config.provider)
            return Effect.gen(function* () {
              yield* permission.assert({
                action: name,
                resources: [input.query],
                save: ["*"],
                metadata: { ...input, provider },
                sessionID: context.sessionID,
                agent: context.agent,
                policy: context.policy,
                source: { type: "tool", messageID: context.assistantMessageID, callID: context.toolCallID },
              })

              const text =
                provider === "deepseek"
                  ? yield* (() => {
                      if (!config.deepseekApiKey) {
                        return Effect.fail(new Error("DEEPSEEK_API_KEY is required for DeepSeek web search"))
                      }
                      return callDeepSeekSearch(
                        http,
                        config.deepseekSearchUrl ?? DEEPSEEK_SEARCH_URL,
                        config.deepseekApiKey,
                        input,
                      )
                    })()
                  : provider === "exa"
                    ? yield* callMcp(http, exaUrl(config.exaApiKey), "web_search_exa", ExaArgs, {
                        query: input.query,
                        type: input.type || "auto",
                        numResults: input.numResults || 8,
                        livecrawl: input.livecrawl || "fallback",
                        contextMaxCharacters: input.contextMaxCharacters,
                      })
                    : yield* callMcp(
                        http,
                        PARALLEL_URL,
                        "web_search",
                        ParallelArgs,
                        {
                          objective: input.query,
                          search_queries: [input.query],
                          session_id: context.sessionID,
                          // V2 invocation context does not safely expose the model yet.
                        },
                        {
                          "User-Agent": `polymath/${InstallationVersion}`,
                          ...(config.parallelApiKey ? { Authorization: `Bearer ${config.parallelApiKey}` } : {}),
                        },
                      )
              return {
                provider,
                text: text ?? NO_RESULTS,
              }
            }).pipe(
              Effect.mapError((error) =>
                new ToolFailure({
                  message:
                    provider === "deepseek" && error instanceof Error
                      ? error.message
                      : `Unable to search the web for ${input.query}`,
                }),
              ),
            )
          },
        }),
      })
      .pipe(Effect.orDie)
  }),
)

export const node = makeLocationNode({
  name: "tool/websearch",
  layer,
  deps: [ToolRegistry.node, PermissionV2.node, LayerNodePlatform.httpClient, configNode],
})
