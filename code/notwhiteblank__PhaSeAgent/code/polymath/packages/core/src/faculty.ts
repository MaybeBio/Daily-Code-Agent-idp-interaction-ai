export * as Faculty from "./faculty"
export { Metadata } from "@polymath-ai/schema/faculty"

import path from "path"
import { Context, Effect, Layer, Option, Schema } from "effect"
import { Permission } from "@polymath-ai/schema/permission"
import { Faculty } from "@polymath-ai/schema/faculty"
import { Config } from "./config"
import { ConfigFaculty } from "./config/faculty"
import { ConfigMarkdown } from "./config/markdown"
import { makeLocationNode } from "./effect/app-node"
import { FacultyDiscovery } from "./faculty/discovery"
import { FSUtil } from "./fs-util"
import { Location } from "./location"
import { ModelV2 } from "./model"

export const Name = ConfigFaculty.Name

export const Info = Schema.Struct({
  ...ConfigFaculty.Info.fields,
  name: Name,
  permission: Permission.Ruleset,
  model: ModelV2.Ref.pipe(Schema.optional),
  source_base: Schema.String,
})
export type Info = typeof Info.Type

/** Public discovery exposes capability names, never server secrets or instruction content. */
export function metadata(info: Info): Faculty.Metadata {
  return {
    name: info.name,
    description: info.description,
    hidden: info.hidden,
    model: info.model,
    base: info.base ?? "overlay",
    context: info.context ?? "summarize",
    context_needs: info.context_needs,
    skills: info.skills,
    mcp: info.mcp === undefined ? undefined : Object.keys(info.mcp),
    environments: info.environments ?? [],
    workdir: info.workdir ?? { policy: "inherit" },
  }
}

/** Closed allowlists are independent of permission precedence and remembered grants. */
export function permits(
  faculty: Info | undefined,
  capability: { readonly type: "skill" | "mcp"; readonly name: string },
) {
  if (capability.type === "skill") return faculty?.skills === undefined || faculty.skills.includes(capability.name)
  return faculty?.mcp === undefined || Object.hasOwn(faculty.mcp, capability.name)
}

export class NotFoundError extends Schema.TaggedErrorClass<NotFoundError>()("Faculty.NotFoundError", {
  name: Schema.String,
}) {}

export class HiddenError extends Schema.TaggedErrorClass<HiddenError>()("Faculty.HiddenError", {
  name: Schema.String,
}) {}

export interface Interface {
  readonly all: () => Effect.Effect<ReadonlyArray<Info>>
  readonly get: (name: string) => Effect.Effect<Info | undefined>
  readonly select: (name?: string | null) => Effect.Effect<Info | undefined, NotFoundError | HiddenError>
  readonly invalidateCache: () => Effect.Effect<void>
}

export class Service extends Context.Service<Service, Interface>()("@polymath/Faculty") {}

const decode = Schema.decodeUnknownOption(ConfigFaculty.Info)

const layer = Layer.effect(
  Service,
  Effect.gen(function* () {
    const config = yield* Config.Service
    const fs = yield* FSUtil.Service
    const location = yield* Location.Service
    const discovery = yield* FacultyDiscovery.Service

    const loadMarkdown = Effect.fn("Faculty.loadMarkdown")(function* (filepath: string, name?: string) {
      const content = yield* fs.readFileStringSafe(filepath).pipe(Effect.catch(() => Effect.succeed(undefined)))
      if (content === undefined) return
      const markdown = ConfigMarkdown.parseOption(content)
      if (!markdown) return
      const selected = typeof markdown.data.name === "string" ? markdown.data.name : name
      if (selected === undefined || !Schema.is(Name)(selected)) return
      const info = Option.getOrUndefined(
        decode(
          ConfigFaculty.normalize({
            ...markdown.data,
            prompt: markdown.content.trim(),
            source_base: path.dirname(filepath),
          }),
        ),
      )
      if (!info) return
      return { name: selected, info }
    })

    const computeLoaded = Effect.fn("Faculty.loadAll")(function* () {
      const entries = yield* config.entries()
      const definitions = new Map<string, ConfigFaculty.Info>()
      const apply = (name: string, info: ConfigFaculty.Info) => {
        if (!Schema.is(Name)(name)) return
        definitions.set(
          name,
          Schema.decodeUnknownSync(ConfigFaculty.Info)(merge({ ...definitions.get(name) }, { ...info })),
        )
      }

      // Remote definitions supply defaults; local declarations override them.
      for (const url of entries.flatMap((entry) =>
        entry.type === "document" ? (entry.info.faculty_urls ?? []) : [],
      )) {
        for (const directory of yield* discovery.pull(url)) {
          const definition = yield* loadMarkdown(path.join(directory, "faculty.md"))
          if (definition && !definitions.has(definition.name)) apply(definition.name, definition.info)
        }
      }
      for (const entry of entries) {
        if (entry.type === "document") {
          for (const [name, info] of Object.entries(entry.info.faculty ?? {})) {
            apply(name, {
              ...info,
              source_base: info.source_base ?? (entry.path ? path.dirname(entry.path) : location.directory),
            })
          }
          continue
        }
        const files = yield* fs
          .glob("{faculty,faculties}/**/*.md", {
            cwd: entry.path,
            absolute: true,
            dot: true,
            symlink: true,
          })
          .pipe(Effect.catch(() => Effect.succeed([] as string[])))
        for (const filepath of files.toSorted()) {
          const name = path
            .relative(entry.path, filepath)
            .replaceAll("\\", "/")
            .replace(/^(faculty|faculties)\//, "")
            .replace(/\.md$/, "")
          const definition = yield* loadMarkdown(filepath, name)
          if (definition) apply(definition.name, definition.info)
        }
      }
      return Array.from(definitions, ([name, info]) => ({ name, info }))
        .filter((definition) => !definition.info.disable)
        .map((definition) => {
          const model = definition.info.model ? ModelV2.parse(definition.info.model) : undefined
          return Info.make({
            ...definition.info,
            name: definition.name,
            base: definition.info.base ?? "overlay",
            context: definition.info.context ?? "summarize",
            workdir: definition.info.workdir ?? { policy: "inherit" },
            source_base: definition.info.source_base ?? location.directory,
            permission: ConfigFaculty.permissions(definition.info.permission),
            model: model ? { providerID: model.providerID, id: model.modelID } : undefined,
          })
        })
        .toSorted((a, b) => a.name.localeCompare(b.name))
    })

    let cached: ReadonlyArray<Info> | undefined
    const loaded = Effect.fn("Faculty.loaded")(function* () {
      if (cached !== undefined) return cached
      cached = yield* computeLoaded()
      return cached
    })

    const get = Effect.fn("Faculty.get")(function* (name: string) {
      return (yield* loaded()).find((faculty) => faculty.name === name)
    })

    return Service.of({
      all: loaded,
      get,
      select: Effect.fn("Faculty.select")(function* (name) {
        if (name === null) return
        const selected = name ?? Config.latest(yield* config.entries(), "default_faculty")
        if (selected === undefined) return
        const faculty = yield* get(selected)
        if (!faculty) return yield* new NotFoundError({ name: selected })
        if (name === undefined && faculty.hidden) return yield* new HiddenError({ name: selected })
        return faculty
      }),
      invalidateCache: Effect.fn("Faculty.invalidateCache")(function* () {
        cached = undefined
        if (config.invalidateCache) yield* config.invalidateCache()
      }),
    })
  }),
)

const deltaKeys = new Set(["add_skills", "remove_skills", "add_environments", "remove_environments"])

function mergeDeltaList(base: unknown, next: unknown, add: unknown, remove: unknown): string[] | undefined {
  if (Array.isArray(next)) return next.filter((item): item is string => typeof item === "string")
  if (!Array.isArray(add) && !Array.isArray(remove)) {
    return Array.isArray(base) ? base.filter((item): item is string => typeof item === "string") : undefined
  }
  if (base === undefined && !Array.isArray(add)) return undefined
  const set = new Set<string>(Array.isArray(base) ? base.filter((item): item is string => typeof item === "string") : [])
  if (Array.isArray(add)) {
    for (const item of add) {
      if (typeof item === "string") set.add(item)
    }
  }
  if (Array.isArray(remove)) {
    for (const item of remove) {
      if (typeof item === "string") set.delete(item)
    }
  }
  return Array.from(set)
}

function merge(previous: Record<string, unknown>, current: Record<string, unknown>): Record<string, unknown> {
  const merged = Object.entries(current).reduce<Record<string, unknown>>(
    (result, [key, value]) => {
      if (value === undefined || deltaKeys.has(key)) return result
      const existing = result[key]
      result[key] =
        typeof value === "object" &&
        value !== null &&
        !Array.isArray(value) &&
        typeof existing === "object" &&
        existing !== null &&
        !Array.isArray(existing)
          ? merge(existing as Record<string, unknown>, value as Record<string, unknown>)
          : value
      return result
    },
    { ...previous },
  )
  const skills = mergeDeltaList(previous.skills, current.skills, current.add_skills, current.remove_skills)
  if (skills !== undefined) merged.skills = skills
  const environments = mergeDeltaList(
    previous.environments,
    current.environments,
    current.add_environments,
    current.remove_environments,
  )
  if (environments !== undefined) merged.environments = environments
  return merged
}

export const node = makeLocationNode({
  service: Service,
  layer,
  deps: [Config.node, FSUtil.node, Location.node, FacultyDiscovery.node],
})
