import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { PermissionV1 } from "@polymath-ai/core/v1/permission"
import { ConfigFacultyV1 } from "@polymath-ai/core/v1/config/faculty"
import { ConfigMCPV1 } from "@polymath-ai/core/v1/config/mcp"
import { ModelV2 } from "@polymath-ai/core/model"
import { ProviderV2 } from "@polymath-ai/core/provider"
import { NamedError } from "@polymath-ai/core/util/error"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { Cause, Context, Effect, Exit, Layer, Schema } from "effect"
import matter from "gray-matter"
import os from "os"
import path from "path"
import { sortBy } from "remeda"
import { Config } from "@/config/config"
import { EventV2Bridge } from "@/event-v2-bridge"
import { InstanceState } from "@/effect/instance-state"
import { McpCatalog } from "@/mcp/catalog"
import { MCP } from "@/mcp"
import { Permission } from "@/permission"
import { Provider } from "@/provider/provider"
import { ProviderTransform } from "@/provider/transform"
import { Skill } from "@/skill"
import { isRecord } from "@/util/record"
import { generateObject, streamObject } from "ai"
import { Auth } from "../auth"
import { Plugin } from "@/plugin"
import * as OtelTracer from "@effect/opentelemetry/Tracer"
import { Option } from "effect"
import { FacultyDiscovery } from "./discovery"

import PROMPT_GENERATE from "./generate.txt"

export const Name = Schema.String.check(Schema.isPattern(/^[a-z0-9][a-z0-9-]*$/))

export const Info = Schema.Struct({
  name: Name,
  description: Schema.optional(Schema.String),
  prompt: Schema.optional(Schema.String),
  base: Schema.optional(Schema.Literals(["overlay", "replace"])),
  model: Schema.optional(
    Schema.Struct({
      providerID: ProviderV2.ID,
      modelID: ModelV2.ID,
    }),
  ),
  instructions: Schema.optional(Schema.Array(Schema.String)),
  skills: Schema.optional(Schema.Array(Schema.String)),
  mcp: Schema.optional(
    Schema.Record(Schema.String, Schema.Union([Schema.Literal(true), ConfigMCPV1.Local, ConfigMCPV1.Remote])),
  ),
  permission: Schema.optional(PermissionV1.Ruleset),
  workdir: Schema.optional(
    Schema.Struct({
      policy: Schema.Literals(["inherit", "scratch", "path"]),
      path: Schema.optional(Schema.String),
    }),
  ),
  context: Schema.optional(Schema.Literals(["carry", "summarize", "isolate"])),
  context_needs: Schema.optional(Schema.String),
  environments: Schema.optional(Schema.Array(Schema.String)),
  exports: Schema.optional(Schema.Array(Schema.String)),
  hidden: Schema.optional(Schema.Boolean),
  options: Schema.Record(Schema.String, Schema.Unknown),
}).annotate({ identifier: "Faculty" })
export type Info = Schema.Schema.Type<typeof Info>

const KNOWN_KEYS = new Set([
  "name",
  "description",
  "prompt",
  "base",
  "model",
  "instructions",
  "skills",
  "mcp",
  "permission",
  "workdir",
  "context",
  "context_needs",
  "environments",
  "exports",
  "hidden",
  "disable",
  "source_base",
  "options",
])

export interface Interface {
  readonly all: () => Effect.Effect<Info[]>
  readonly get: (name: string) => Effect.Effect<Info | undefined>
  readonly default: () => Effect.Effect<Info | undefined>
  readonly write: (input: Info) => Effect.Effect<void>
  readonly remove: (name: string) => Effect.Effect<void>
  readonly rules: (faculty: Info, sessionID?: string) => Effect.Effect<PermissionV1.Ruleset>
  readonly workdir: (faculty: Info | undefined, sessionID: string) => Effect.Effect<string>
  readonly generate: (input: {
    description: string
    model?: { providerID: ProviderV2.ID; modelID: ModelV2.ID }
  }) => Effect.Effect<
    {
      readonly name: string
      readonly description: string
      readonly systemPrompt: string
      readonly base: string
      readonly skills?: readonly string[] | undefined
      readonly mcp?: { readonly [x: string]: unknown } | undefined
      readonly workdir_policy?: string | undefined
      readonly workdir_path?: string | undefined
      readonly context?: string | undefined
      readonly context_needs?: string | undefined
      readonly permissions?: { readonly [x: string]: unknown } | undefined
      readonly hidden?: boolean | undefined
    },
    Provider.DefaultModelError
  >
}

export class Service extends Context.Service<Service, Interface>()("@polymath/Faculty") {}

type State = {
  faculties: Record<string, Info>
}

const decodeInfo = Schema.decodeUnknownExit(Info)

function omitKeys(value: object, key: string): Record<string, unknown> {
  const result: Record<string, unknown> = {}
  for (const [existingKey, item] of Object.entries(value)) {
    if (existingKey === key) continue
    result[existingKey] = item
  }
  return result
}

type LoadResult = { readonly _tag: "ok"; readonly info: Info } | { readonly _tag: "error"; readonly message: string }

const loadFaculty = (name: string, value: ConfigFacultyV1.Info): LoadResult => {
  const config = omitKeys(value, "environment")
  const decoded = decodeInfo(fromConfig(name, config as unknown as ConfigFacultyV1.Info), {
    errors: "all",
    onExcessProperty: "ignore",
  })
  if (Exit.isSuccess(decoded)) return { _tag: "ok", info: decoded.value }
  return { _tag: "error", message: `Failed to load faculty "${name}": ${Cause.pretty(decoded.cause)}` }
}

function fromConfig(name: string, value: ConfigFacultyV1.Info) {
  const options: Record<string, unknown> = { ...value.options }
  const raw = value as unknown as Record<string, unknown>
  if (typeof raw.source_base === "string" && raw.source_base.length > 0) {
    options["__faculty_base"] = raw.source_base
  }
  for (const [key, item] of Object.entries(value)) {
    if (!KNOWN_KEYS.has(key)) options[key] = item
  }
  return {
    ...value,
    name,
    model: typeof value.model === "string" ? Provider.parseModel(value.model) : undefined,
    permission: value.permission ? Permission.fromConfig(value.permission) : undefined,
    options,
  }
}

const layer = Layer.effect(
  Service,
  Effect.gen(function* () {
    const config = yield* Config.Service
    const events = yield* EventV2Bridge.Service
    const fsys = yield* FSUtil.Service
    const mcp = yield* MCP.Service
    const skill = yield* Skill.Service
    const auth = yield* Auth.Service
    const provider = yield* Provider.Service
    const plugin = yield* Plugin.Service
    const discovery = yield* FacultyDiscovery.Service

    const runtime = new Map<string, Info>()
    const removed = new Set<string>()

    const remoteFaculties = yield* InstanceState.make<Record<string, Info>>(
      Effect.fn("Faculty.remote")(function* () {
        const cfg = yield* config.get()
        const result: Record<string, Info> = {}
        for (const url of cfg.faculty_urls ?? []) {
          const pulled = yield* discovery.pull(url).pipe(
            Effect.catch((err) => Effect.logWarning("failed to pull remote faculties", { url, error: err }).pipe(Effect.as([] as string[]))),
          )
          for (const dir of pulled) {
            const mdPath = path.join(dir, "faculty.md")
            if (!(yield* fsys.existsSafe(mdPath))) continue
            const raw = yield* fsys.readFileStringSafe(mdPath).pipe(Effect.catch(() => Effect.succeed(undefined)))
            if (!raw) continue
            const parsed = matter(raw)
            const name = parsed.data?.name as string | undefined
            if (!name) continue
            if (result[name]) continue
            const configVal: ConfigFacultyV1.Info = {
              ...(parsed.data as Record<string, unknown>),
              prompt: parsed.content.trim(),
              source_base: dir,
            } as unknown as ConfigFacultyV1.Info
            delete (configVal as any).name
            const loaded = loadFaculty(name, configVal)
            if (loaded._tag === "ok") {
              const info = loaded.info
              result[name] = {
                ...info,
                base: info.base ?? "overlay",
                context: info.context ?? "summarize",
                workdir: info.workdir ?? { policy: "inherit" },
              }
            }
          }
        }
        return result
      }),
    )

    const state = yield* InstanceState.make<State>(
      Effect.fn("Faculty.state")(function* () {
        const cfg = yield* config.get()
        const faculties: Record<string, Info> = {}

        // Local faculties (highest priority)
        for (const [key, value] of Object.entries(cfg.faculty ?? {})) {
          if (value.disable) continue
          const loaded = loadFaculty(key, value)
          if (loaded._tag === "error") {
            const { Session } = yield* Effect.promise(() => import("@/session/session"))
            yield* events.publish(Session.Event.Error, {
              error: new NamedError.Unknown({ message: loaded.message }).toObject(),
            })
            yield* Effect.logWarning("failed to load faculty", { name: key, error: loaded.message })
            continue
          }
          if (faculties[loaded.info.name]) {
            yield* Effect.logWarning("duplicate faculty name", { name: loaded.info.name })
          }
          faculties[loaded.info.name] = {
            ...loaded.info,
            base: loaded.info.base ?? "overlay",
            context: loaded.info.context ?? "summarize",
            workdir: loaded.info.workdir ?? { policy: "inherit" },
          }
        }

        return { faculties }
      }),
    )

    const all = Effect.fn("Faculty.all")(function* () {
      const s = yield* InstanceState.get(state)
      const remote = yield* InstanceState.get(remoteFaculties)
      const filtered = Object.fromEntries(Object.entries(s.faculties).filter(([k]) => !removed.has(k)))
      const merged = { ...remote, ...filtered, ...Object.fromEntries(runtime) }
      return sortBy(Object.values(merged), [(x) => x.name, "asc"])
    })

    const get = Effect.fn("Faculty.get")(function* (name: string) {
      if (removed.has(name)) return undefined
      const s = yield* InstanceState.get(state)
      const remote = yield* InstanceState.get(remoteFaculties)
      return runtime.get(name) ?? s.faculties[name] ?? remote[name]
    })

    const defaultFaculty = Effect.fn("Faculty.default")(function* () {
      const cfg = yield* config.get()
      if (!cfg.default_faculty) return undefined
      const s = yield* InstanceState.get(state)
      const remote = yield* InstanceState.get(remoteFaculties)
      const faculty = runtime.get(cfg.default_faculty) ?? s.faculties[cfg.default_faculty] ?? remote[cfg.default_faculty]
      if (!faculty) throw new Error(`default faculty "${cfg.default_faculty}" not found`)
      if (faculty.hidden === true) throw new Error(`default faculty "${cfg.default_faculty}" is hidden`)
      return faculty
    })

    const projectDir = Effect.fnUntraced(function* () {
      const ctx = yield* InstanceState.context
      const base = ctx.project.vcs ? ctx.worktree : ctx.directory
      return path.join(base, ".polymath", "faculty")
    })

    const write = Effect.fnUntraced(function* (input: Info) {
      const dir = yield* projectDir()
      const frontmatter: Record<string, unknown> = {}
      if (input.description !== undefined) frontmatter.description = input.description
      if (input.base !== undefined) frontmatter.base = input.base
      if (input.model) frontmatter.model = `${input.model.providerID}/${input.model.modelID}`
      if (input.instructions !== undefined) frontmatter.instructions = input.instructions
      if (input.skills !== undefined) frontmatter.skills = input.skills
      if (input.mcp !== undefined) frontmatter.mcp = input.mcp
      if (input.permission !== undefined) frontmatter.permission = permissionToConfig(input.permission)
      if (input.workdir !== undefined) frontmatter.workdir = input.workdir
      if (input.context !== undefined) frontmatter.context = input.context
      if (input.context_needs !== undefined) frontmatter.context_needs = input.context_needs
      if (input.environments !== undefined) frontmatter.environments = input.environments
      if (input.exports !== undefined) frontmatter.exports = input.exports
      if (input.hidden !== undefined) frontmatter.hidden = input.hidden
      const content = matter.stringify(input.prompt ?? "", frontmatter)
      yield* fsys.writeWithDirs(path.join(dir, `${input.name}.md`), content).pipe(Effect.orDie)
      runtime.set(input.name, { ...input, options: { ...input.options, __faculty_base: dir } })
      removed.delete(input.name)
    })

    const remove = Effect.fnUntraced(function* (name: string) {
      const dir = yield* projectDir()
      yield* fsys.remove(path.join(dir, `${name}.md`)).pipe(
        Effect.catch(() => Effect.void),
      )
      runtime.delete(name)
      removed.add(name)
    })

    const rules = Effect.fn("Faculty.rules")(function* (faculty: Info, sessionID?: string) {
      const result: PermissionV1.Rule[] = [...(faculty.permission ?? [])]
      if (sessionID && faculty.workdir?.policy === "scratch") {
        const ctx = yield* InstanceState.context
        const dir = path.join(ctx.worktree, ".polymath", "faculty-work", sessionID, faculty.name)
        result.push({ permission: "external_directory", pattern: path.join(dir, "*"), action: "allow" })
      }
      if (faculty.skills !== undefined) {
        if (faculty.skills.length === 0) {
          result.push({ permission: "skill", pattern: "*", action: "deny" })
        } else {
          const allowed = new Set(faculty.skills)
          for (const item of yield* skill.all()) {
            if (allowed.has(item.name)) continue
            result.push({ permission: "skill", pattern: item.name, action: "deny" })
          }
        }
      }
      if (faculty.mcp !== undefined) {
        const allowed = new Set(Object.keys(faculty.mcp))
        const servers = new Set<string>()
        const cfg = yield* config.get()
        for (const key of Object.keys(cfg.mcp ?? {})) servers.add(key)
        for (const key of Object.keys(yield* mcp.status())) servers.add(key)
        for (const server of servers) {
          if (allowed.has(server)) continue
          result.push({ permission: McpCatalog.sanitize(server) + "_*", pattern: "*", action: "deny" })
        }
      }
      return result
    })

    const workdir = Effect.fn("Faculty.workdir")(function* (faculty: Info | undefined, sessionID: string) {
      const ctx = yield* InstanceState.context
      const policy = faculty?.workdir?.policy ?? "inherit"
      if (policy === "inherit" || !faculty) return ctx.directory
      if (policy === "scratch") {
        const dir = path.join(ctx.worktree, ".polymath", "faculty-work", sessionID, faculty.name)
        yield* fsys.ensureDir(dir).pipe(Effect.orDie)
        return dir
      }
      const raw = faculty.workdir?.path ?? ""
      const expanded = raw.startsWith("~/") ? path.join(os.homedir(), raw.slice(2)) : raw
      return path.isAbsolute(expanded) ? expanded : path.resolve(ctx.worktree, expanded)
    })

    const generate = Effect.fnUntraced(function* (input: {
      description: string
      model?: { providerID: ProviderV2.ID; modelID: ModelV2.ID }
    }) {
      const cfg = yield* config.get()
      const model = input.model ?? (yield* provider.defaultModel())
      const resolved = yield* provider.getModel(model.providerID, model.modelID)
      const language = yield* provider.getLanguage(resolved)
      const tracer = cfg.experimental?.openTelemetry
        ? Option.getOrUndefined(yield* Effect.serviceOption(OtelTracer.OtelTracer))
        : undefined

      const system = [PROMPT_GENERATE]
      yield* plugin.trigger("experimental.chat.system.transform", { model: resolved }, { system })

      const authInfo = yield* auth.get(model.providerID).pipe(Effect.orDie)
      const isOpenaiOauth = model.providerID === "openai" && authInfo?.type === "oauth"

      const GeneratedFaculty = Schema.Struct({
        name: Schema.String,
        description: Schema.String,
        systemPrompt: Schema.String,
        base: Schema.String,
        skills: Schema.optional(Schema.Array(Schema.String)),
        mcp: Schema.optional(Schema.Record(Schema.String, Schema.Unknown)),
        workdir_policy: Schema.optional(Schema.String),
        workdir_path: Schema.optional(Schema.String),
        context: Schema.optional(Schema.String),
        context_needs: Schema.optional(Schema.String),
        permissions: Schema.optional(Schema.Record(Schema.String, Schema.Unknown)),
        hidden: Schema.optional(Schema.Boolean),
      })

      const params = {
        experimental_telemetry: {
          isEnabled: cfg.experimental?.openTelemetry,
          tracer,
          metadata: {
            userId: cfg.username ?? "unknown",
          },
        },
        temperature: 0.3,
        messages: [
          ...(isOpenaiOauth
            ? []
            : system.map(
                (item): { role: "system"; content: string } => ({
                  role: "system",
                  content: item,
                }),
              )),
          {
            role: "user",
            content: `Create a faculty configuration based on this request: "${input.description}".\n\nReturn ONLY the JSON object, no other text, do not wrap in backticks`,
          },
        ],
        model: language,
        schema: Object.assign(
          Schema.toStandardSchemaV1(GeneratedFaculty),
          Schema.toStandardJSONSchemaV1(GeneratedFaculty),
        ),
      } satisfies Parameters<typeof generateObject>[0]

      if (isOpenaiOauth) {
        return yield* Effect.promise(async () => {
          const result = streamObject({
            ...params,
            providerOptions: ProviderTransform.providerOptions(resolved, {
              instructions: system.join("\n"),
              store: false,
            }),
            onError: () => {},
          })
          for await (const part of result.fullStream) {
            if (part.type === "error") throw part.error
          }
          return result.object
        })
      }

      return yield* Effect.promise(() => generateObject(params).then((r) => r.object))
    })

    return Service.of({
      all,
      get,
      default: defaultFaculty,
      write,
      remove,
      rules,
      workdir,
      generate,
    })
  }),
)

function permissionToConfig(ruleset: PermissionV1.Ruleset) {
  const result: Record<string, string | Record<string, string>> = {}
  for (const rule of ruleset) {
    if (rule.pattern === "*") {
      result[rule.permission] = rule.action
      continue
    }
    const existing = result[rule.permission]
    const patterns: Record<string, string> = isRecord(existing) ? existing : {}
    patterns[rule.pattern] = rule.action
    result[rule.permission] = patterns
  }
  return result
}

export const node = LayerNode.make({
  service: Service,
  layer: layer,
  deps: [Config.node, EventV2Bridge.node, FSUtil.node, MCP.node, Skill.node, Auth.node, Provider.node, Plugin.node, FacultyDiscovery.node],
})

export * as Faculty from "."
