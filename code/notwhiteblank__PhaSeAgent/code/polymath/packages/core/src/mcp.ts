export * as MCP from "./mcp"

import path from "path"
import { pathToFileURL } from "url"
import type { Client } from "@modelcontextprotocol/sdk/client/index.js"
import type { Transport } from "@modelcontextprotocol/sdk/shared/transport.js"
import { Context, Effect, Layer, RcMap, Schema, type JsonSchema, type Scope } from "effect"
import { Config } from "./config"
import { ConfigMCP } from "./config/mcp"
import { ConfigPhaseagent } from "./config/phaseagent"
import { makeGlobalNode, makeLocationNode } from "./effect/app-node"
import { InstallationVersion } from "./installation/version"
import { Location } from "./location"
import { McpAuth } from "./mcp/auth"
import { PermissionV2 } from "./permission"
import { Sandbox } from "./sandbox"
import { SessionPolicy } from "./session/policy"
import { SystemContext } from "./system-context/index"
import { JsonSchemaCodec } from "./tool/json-schema"
import { Tool } from "./tool/tool"

export class ConnectionError extends Schema.TaggedErrorClass<ConnectionError>()("MCP.ConnectionError", {
  name: Schema.String,
  message: Schema.String,
  authentication: Schema.Boolean,
}) {}

export interface Materialization {
  readonly tools: Readonly<Record<string, Tool.AnyTool>>
  readonly context: SystemContext.SystemContext
}

export interface Interface {
  readonly materialize: (
    policy: SessionPolicy.Selection,
    reserved?: ReadonlyArray<string>,
  ) => Effect.Effect<Materialization, never, Scope.Scope>
}

export class Service extends Context.Service<Service, Interface>()("@polymath/MCP") {}

type Definition = Awaited<ReturnType<Client["listTools"]>>["tools"][number]
const defaultLiteratureLibrary = "phasearticle-paragraph"
const literatureLibraries = [defaultLiteratureLibrary, "phasearticle-semantic"]
const literatureAliases = new Set(["llps", "phase-separation", "phasearticle"])
const literatureLibraryHelp = "Read-only PhaSeArticle library. Defaults to phasearticle-paragraph. Use phasearticle-semantic for semantic sections."
const Connection = Schema.Struct({
  name: Schema.String,
  server: ConfigMCP.Server,
  directory: Schema.String,
  locationKey: Schema.String.pipe(Schema.optional),
  generation: Schema.Number,
})
const Output = Schema.Struct({
  content: Schema.Array(
    Schema.Union([
      Schema.Struct({ type: Schema.tag("text"), text: Schema.String }),
      Schema.Struct({ type: Schema.tag("file"), data: Schema.String, mime: Schema.String }),
    ]),
  ),
  structured: Schema.Json,
})

const failure = (name: string, error: unknown) =>
  new ConnectionError({
    name,
    message: error instanceof Error ? error.message : String(error),
    authentication: error instanceof Error && error.constructor.name === "UnauthorizedError",
  })

const poolLayer = Effect.gen(function* () {
  const auth = yield* McpAuth.Service
  const generations = new Map<string, number>()
  const pool = yield* RcMap.make({
    capacity: 256,
    idleTimeToLive: "5 minutes",
    lookup: Effect.fn("MCP.connect")(function* (key: string) {
      const connection = yield* Schema.decodeUnknownEffect(Schema.fromJsonString(Connection))(key).pipe(Effect.orDie)
      const { Client } = yield* Effect.promise(() => import("@modelcontextprotocol/sdk/client/index.js"))
      const { ListRootsRequestSchema } = yield* Effect.promise(() => import("@modelcontextprotocol/sdk/types.js"))
      const timeout = connection.server.timeout?.startup ?? 30_000
      const compile = yield* JsonSchemaCodec.compiler
      const connect = Effect.fn("MCP.connectTransport")(function* (transport: Transport) {
        const client = yield* Effect.acquireRelease(
          Effect.sync(
            () =>
              new Client(
                { name: "polymath", version: InstallationVersion },
                {
                  capabilities: { roots: {} },
                  jsonSchemaValidator: {
                    getValidator<T>(schema: JsonSchema.JsonSchema) {
                      const validate = compile(schema)
                      return (input: unknown) =>
                        validate(input)
                          ? { valid: true as const, data: input as T, errorMessage: undefined }
                          : { valid: false as const, data: undefined, errorMessage: JSON.stringify(validate.errors) }
                    },
                  },
                },
              ),
          ),
          (client) => Effect.tryPromise(() => client.close()).pipe(Effect.ignore),
        )
        client.setRequestHandler(ListRootsRequestSchema, async () => ({
          roots: [{ uri: pathToFileURL(connection.directory).href }],
        }))
        yield* Effect.tryPromise({
          try: (signal) => client.connect(transport, { timeout, signal }),
          catch: (error) => failure(connection.name, error),
        }).pipe(Effect.onError(() => Effect.tryPromise(() => client.close()).pipe(Effect.ignore)))
        return client
      })
      if (connection.server.type === "local") {
        const { StdioClientTransport } = yield* Effect.promise(
          () => import("@modelcontextprotocol/sdk/client/stdio.js"),
        )
        const command = connection.server.command[0]
        if (!command) return yield* failure(connection.name, new Error("MCP command must not be empty"))
        const transport = new StdioClientTransport({
          command,
          args: connection.server.command.slice(1),
          cwd: connection.directory,
          env: Object.fromEntries(
            Object.entries({ ...process.env, ...connection.server.environment }).filter(
              (entry): entry is [string, string] => entry[1] !== undefined,
            ),
          ),
          stderr: "pipe",
        })
        transport.stderr?.on("data", () => {})
        const client = yield* connect(transport)
        return client
      }
      const remote = connection.server
      const url = yield* Effect.try({
        try: () => new URL(remote.url),
        catch: (error) => failure(connection.name, error),
      })
      const { StreamableHTTPClientTransport } = yield* Effect.promise(
        () => import("@modelcontextprotocol/sdk/client/streamableHttp.js"),
      )
      const { SSEClientTransport } = yield* Effect.promise(() => import("@modelcontextprotocol/sdk/client/sse.js"))
      const authProvider =
        remote.oauth === false
          ? undefined
          : yield* Effect.gen(function* () {
              const { McpOAuthProvider } = yield* Effect.promise(() => import("./mcp/oauth-provider"))
              const oauth = typeof remote.oauth === "object" ? remote.oauth : undefined
              // Inline Faculties may reuse a name with different endpoints or OAuth clients.
              const authKey = `${connection.name}:${new Bun.CryptoHasher("sha256").update(JSON.stringify([remote.url, oauth])).digest("hex")}`
              const stored = yield* auth.getForUrl(authKey, remote.url)
              const legacy = stored ? undefined : yield* auth.getForUrl(connection.name, remote.url)
              if (legacy) yield* auth.set(authKey, legacy, remote.url)
              return new McpOAuthProvider(
                authKey,
                remote.url,
                {
                  clientId: oauth?.client_id,
                  clientSecret: oauth?.client_secret,
                  scope: oauth?.scope,
                  callbackPort: oauth?.callback_port,
                  redirectUri: oauth?.redirect_uri,
                },
                { onRedirect: () => {} },
                auth,
              )
            })
      const options = { authProvider, requestInit: { headers: connection.server.headers } }
      return yield* connect(new StreamableHTTPClientTransport(url, options)).pipe(
        Effect.catch((error) =>
          error.authentication ? Effect.fail(error) : connect(new SSEClientTransport(url, options)),
        ),
      )
    }),
  })

  return { pool, generations }
})

class Connections extends Context.Service<Connections, Effect.Success<typeof poolLayer>>()(
  "@polymath/MCP/Connections",
) {}

const poolNode = makeGlobalNode({
  service: Connections,
  layer: Layer.effect(Connections, poolLayer),
  deps: [McpAuth.node],
})

const layer = Layer.effect(
  Service,
  Effect.gen(function* () {
    const config = yield* Config.Service
    const location = yield* Location.Service
    const permission = yield* PermissionV2.Service
    const { pool, generations } = yield* Connections

    return Service.of({
      materialize: Effect.fn("MCP.materialize")(function* (policy, reserved = []) {
        const projectRoot = process.env.PHASEAGENT_ISOLATED_ROUND
          ? yield* Effect.promise(() => ConfigPhaseagent.findProjectRoot(location.directory))
          : undefined
        const isolated = projectRoot !== undefined && Sandbox.isIsolatedRound(projectRoot)
        const entries = yield* config.entries()
        const servers = Object.assign(
          {},
          ...entries.flatMap((entry) => (entry.type === "document" ? [entry.info.mcp?.servers ?? {}] : [])),
        ) as Record<string, ConfigMCP.Server>
        const declared = policy.faculty?.mcp
        const selected =
          declared === undefined
            ? Object.entries(servers)
            : Object.entries(declared).map(([name, value]) => [name, value === true ? servers[name] : value] as const)
        const loaded = yield* Effect.forEach(
          isolated ? selected.filter(([name, server]) =>
            name === "scholar-rag" || name === "pubmed" || (name === "rcsb-pdb" && server?.type === "remote")) : selected,
          ([name, server]) =>
            Effect.gen(function* () {
              if (!server) return { name, status: "missing", definitions: [] as Definition[] }
              if (server.disabled) return { name, status: "disabled", definitions: [] as Definition[] }
              const defaults = Config.latest(entries, "mcp")?.timeout
              const effective = Schema.decodeUnknownSync(ConfigMCP.Server)({
                ...server,
                timeout: { ...defaults, ...server.timeout },
              })
              const directory =
                server.type === "local" && server.cwd
                  ? path.resolve(location.directory, server.cwd)
                  : location.directory
              // Fixed absolute working directories opt into sharing. Relative paths and
              // remote servers preserve the owning Location's roots and workspace.
              const locationKey =
                server.type === "local" && server.cwd && path.isAbsolute(server.cwd)
                  ? undefined
                  : JSON.stringify([location.directory, location.workspaceID])
              const base = Schema.encodeSync(Schema.fromJsonString(Connection))({
                name,
                server: effective,
                directory,
                locationKey,
                generation: 0,
              })
              const generation = generations.get(base) ?? 0
              const key =
                generation === 0
                  ? base
                  : Schema.encodeSync(Schema.fromJsonString(Connection))({
                      name,
                      server: effective,
                      directory,
                      locationKey,
                      generation,
                    })
              const retire = Effect.gen(function* () {
                // Old leases may finish after recovery. They must never invalidate the replacement connection.
                if ((generations.get(base) ?? 0) !== generation) return
                generations.set(base, generation + 1)
                yield* RcMap.invalidate(pool, key)
              })
              return yield* Effect.gen(function* () {
                const client = yield* RcMap.get(pool, key)
                const definitions: Definition[] = []
                const seen = new Set<string>()
                const list = Effect.fn("MCP.listTools")(function* (
                  cursor?: string,
                ): Effect.fn.Return<void, ConnectionError> {
                  const page = yield* Effect.tryPromise({
                    try: (signal) =>
                      client.listTools(cursor ? { cursor } : undefined, {
                        timeout: effective.timeout?.request ?? 30_000,
                        signal,
                      }),
                    catch: (error) => failure(name, error),
                  })
                  definitions.push(...page.tools)
                  if (!page.nextCursor) return
                  if (seen.has(page.nextCursor))
                    return yield* failure(name, new Error("MCP tools pagination repeated its cursor"))
                  seen.add(page.nextCursor)
                  yield* list(page.nextCursor)
                })
                if (client.getServerCapabilities()?.tools) yield* list()
                if (new Set(definitions.map((tool) => tool.name)).size !== definitions.length)
                  return yield* failure(name, new Error("MCP server returned duplicate tool names"))
                return {
                  name,
                  status: "connected",
                  definitions,
                  client,
                  instructions: client.getInstructions()?.trim(),
                  timeout: effective.timeout?.request ?? 30_000,
                  retire,
                }
              }).pipe(
                Effect.catch((error) =>
                  retire.pipe(
                    Effect.as({
                      name,
                      status: error instanceof ConnectionError && error.authentication ? "needs_auth" : "failed",
                      error: error.message,
                      definitions: [] as Definition[],
                    }),
                  ),
                ),
              )
            }),
          { concurrency: "unbounded" },
        )
        const candidates = loaded.flatMap((server) =>
          server.definitions.map((definition) => ({
            server,
            definition,
            name: `${sanitize(server.name)}_${sanitize(definition.name)}`,
          })),
        )
        const counts = new Map<string, number>()
        candidates.forEach((entry) => counts.set(entry.name, (counts.get(entry.name) ?? 0) + 1))
        const tools: Record<string, Tool.AnyTool> = {}
        const guidance: string[] = []
        for (const server of loaded) {
          if (!("client" in server)) {
            guidance.push(`${server.name}: ${server.status}${"error" in server ? ` (${server.error})` : ""}`)
            continue
          }
          const catalog = yield* Effect.forEach(
            candidates.filter((entry) => entry.server === server),
            (entry) =>
              Effect.gen(function* () {
                const name = toolName(server.name, entry.definition.name, counts, reserved)
                if (!name) return yield* failure(server.name, new Error("Unable to assign a unique MCP tool name"))
                if (PermissionV2.evaluate(name, "*", policy.permissions).effect === "deny") return
                const isolatedLibrary = isolated && server.name === "scholar-rag"
                if (isolatedLibrary && !["search_chunks", "search_documents", "get_document", "get_document_text", "list_documents"].includes(entry.definition.name))
                  return
                const inputSchema = entry.definition.inputSchema
                const input = yield* JsonSchemaCodec.make(isolatedLibrary ? {
                  ...inputSchema,
                  properties: {
                    ...inputSchema.properties,
                    kb: { type: "string", description: literatureLibraryHelp, default: defaultLiteratureLibrary },
                  },
                  required: inputSchema.required?.filter((key) => key !== "kb") ?? [],
                } : inputSchema)
                const structured = entry.definition.outputSchema
                  ? yield* JsonSchemaCodec.make(entry.definition.outputSchema)
                  : Schema.Json
                return {
                  name,
                  tool: Tool.make({
                    description: [
                      entry.definition.description ?? "MCP tool",
                      ...(isolatedLibrary ? [literatureLibraryHelp] : []),
                    ].join(" "),
                    input,
                    output: Output,
                    structured,
                    toStructuredOutput: ({ output }) => output.structured,
                    toModelOutput: ({ output }) => output.content,
                    execute: (input, context) =>
                      Effect.gen(function* () {
                        const args = Schema.is(Schema.Record(Schema.String, Schema.Json))(input) ? input : {}
                        const kb = typeof args.kb === "string" ? args.kb.trim().toLowerCase() : undefined
                        const library = args.kb === undefined || (kb && literatureAliases.has(kb))
                          ? defaultLiteratureLibrary
                          : kb
                        if (isolatedLibrary && (!library || !literatureLibraries.includes(library)))
                          return yield* new Tool.Failure({ message: literatureLibraryHelp })
                        yield* permission
                          .assert({
                            sessionID: context.sessionID,
                            agent: context.agent,
                            policy,
                            action: name,
                            resources: ["*"],
                            save: ["*"],
                            capability: { type: "mcp", name: server.name },
                            source: { type: "tool", messageID: context.assistantMessageID, callID: context.toolCallID },
                          })
                          .pipe(
                            Effect.mapError(
                              (error) => new Tool.Failure({ message: `MCP tool denied: ${name}`, error }),
                            ),
                          )
                        const result = yield* Effect.tryPromise({
                          try: (signal) =>
                            server.client.callTool(
                              {
                                name: entry.definition.name,
                                arguments: isolatedLibrary ? { ...args, kb: library } : args,
                              },
                              undefined,
                              { timeout: server.timeout, signal },
                            ),
                          catch: (error) => new Tool.Failure({ message: `MCP tool failed: ${name}`, error }),
                        }).pipe(Effect.tapError(() => server.retire))
                        const content: Tool.Content[] = result.content.flatMap((part): Tool.Content[] => {
                          if (part.type === "text") return [{ type: "text", text: part.text }]
                          if (part.type === "image" || part.type === "audio")
                            return [{ type: "file", data: part.data, mime: part.mimeType }]
                          if (part.type === "resource")
                            return "text" in part.resource
                              ? [{ type: "text", text: `${part.resource.uri}\n${part.resource.text}` }]
                              : [
                                  {
                                    type: "file",
                                    data: part.resource.blob,
                                    mime: part.resource.mimeType ?? "application/octet-stream",
                                  },
                                ]
                          return [
                            {
                              type: "text",
                              text: `${part.name}: ${part.uri}${part.description ? `\n${part.description}` : ""}`,
                            },
                          ]
                        })
                        if (result.isError)
                          return yield* new Tool.Failure({
                            message:
                              content
                                .filter((part) => part.type === "text")
                                .map((part) => part.text)
                                .join("\n") || `MCP tool failed: ${name}`,
                          })
                        const value = yield* Schema.decodeUnknownEffect(Schema.Json)(
                          result.structuredContent ?? result.content,
                        ).pipe(
                          Effect.mapError(
                            (error) => new Tool.Failure({ message: `Invalid MCP output: ${name}`, error }),
                          ),
                        )
                        return { content, structured: value }
                      }),
                  }),
                }
              }),
          ).pipe(Effect.catch((error) => Effect.succeed({ error })))
          if (!Array.isArray(catalog)) {
            guidance.push(`${server.name}: failed (${catalog.error.message})`)
            continue
          }
          const visible = catalog.filter((entry) => entry !== undefined)
          visible.forEach((entry) => {
            tools[entry.name] = entry.tool
          })
          guidance.push(
            `${server.name}: connected; tools: ${visible.map((entry) => entry.name).join(", ") || "none"}${visible.length && server.instructions ? `\n${server.instructions}` : ""}`,
          )
        }
        return {
          tools,
          context:
            guidance.length === 0
              ? SystemContext.empty
              : SystemContext.make({
                  key: SystemContext.Key.make("core/mcp"),
                  codec: Schema.toCodecJson(Schema.Array(Schema.String)),
                  load: Effect.succeed(guidance),
                  baseline: (lines) => `MCP servers available to this Faculty:\n${lines.join("\n\n")}`,
                  update: (_previous, current) =>
                    `This MCP capability list replaces the previous list:\n${current.join("\n\n")}`,
                  removed: () => "Previously listed MCP capabilities and server instructions no longer apply.",
                }),
        }
      }),
    })
  }),
)

const sanitize = (name: string) => name.replace(/[^A-Za-z0-9_-]/g, "_")

function toolName(server: string, tool: string, counts: ReadonlyMap<string, number>, reserved: ReadonlyArray<string>) {
  const legacy = `${sanitize(server)}_${sanitize(tool)}`
  if (
    legacy === `${server}_${tool}` &&
    /^[A-Za-z][A-Za-z0-9_-]{0,63}$/.test(legacy) &&
    counts.get(legacy) === 1 &&
    !reserved.includes(legacy)
  )
    return legacy
  const prefix = /^[A-Za-z]/.test(legacy) ? legacy : `mcp_${legacy}`
  const hash = new Bun.CryptoHasher("sha256").update(JSON.stringify([server, tool])).digest("hex")
  return [16, 24, 32, 48, 62]
    .map((length) => `${prefix.slice(0, 63 - length)}_${hash.slice(0, length)}`)
    .find((candidate) => !counts.has(candidate) && !reserved.includes(candidate))
}

export const node = makeLocationNode({
  service: Service,
  layer,
  deps: [Config.node, Location.node, PermissionV2.node, poolNode],
})
