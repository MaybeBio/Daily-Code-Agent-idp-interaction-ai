import path from "path"
import { describe, expect } from "bun:test"
import { Effect, Layer, Schema } from "effect"
import { Config } from "@polymath-ai/core/config"
import { ConfigFaculty } from "@polymath-ai/core/config/faculty"
import { Faculty } from "@polymath-ai/core/faculty"
import { FacultyDiscovery } from "@polymath-ai/core/faculty/discovery"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { Global } from "@polymath-ai/core/global"
import { Location } from "@polymath-ai/core/location"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { ConfigMigrateV1 } from "@polymath-ai/core/v1/config/migrate"
import { location } from "./fixture/location"
import { tmpdir } from "./fixture/tmpdir"
import { testEffect } from "./lib/effect"

const it = testEffect(Layer.empty)
const temporary = Effect.acquireRelease(
  Effect.promise(() => tmpdir()),
  (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
)

function layer(directory: string) {
  return AppNodeBuilder.build(LayerNode.group([Faculty.node, FacultyDiscovery.node]), [
    [Global.node, Global.layerWith({ config: path.join(directory, "global"), cache: path.join(directory, "cache") })],
    [Location.node, Layer.succeed(Location.Service, location({ directory: AbsolutePath.make(directory) }))],
  ])
}

describe("Faculty configuration", () => {
  it.effect(
    "preserves Faculty declarations, permissions, inline MCP and environment configuration during V1 migration",
    () =>
      Effect.sync(() => {
        const info = Schema.decodeUnknownSync(Config.Info)(
          ConfigMigrateV1.migrate({
            default_faculty: "review",
            faculty_urls: ["https://example.org/faculties/"],
            miniforge: { path: "/opt/miniforge" },
            faculty: {
              review: {
                prompt: "Review carefully",
                model: "anthropic/claude",
                permission: { edit: "deny" },
                mcp: { papers: { type: "remote", url: "https://example.org/mcp", enabled: false, timeout: 42 } },
                environments: ["analysis"],
              },
            },
          }),
        )
        expect(info.default_faculty).toBe("review")
        expect(info.faculty_urls).toEqual(["https://example.org/faculties/"])
        expect(info.miniforge).toEqual({ path: "/opt/miniforge" })
        expect(info.faculty?.review).toMatchObject({
          prompt: "Review carefully",
          model: "anthropic/claude",
          permission: { edit: "deny" },
          mcp: { papers: { disabled: true, timeout: { request: 42 } } },
          environments: ["analysis"],
        })
        expect(ConfigFaculty.permissions(info.faculty?.review.permission)).toEqual([
          { action: "edit", resource: "*", effect: "deny" },
        ])
      }),
  )

  it.live("loads JSONC and nested Markdown with field merging, source bases, defaults and disabled definitions", () =>
    Effect.gen(function* () {
      const tmp = yield* temporary
      yield* Effect.gen(function* () {
        const fs = yield* FSUtil.Service
        yield* fs.writeWithDirs(
          path.join(tmp.path, "polymath.jsonc"),
          `{
          // Faculty-only configuration must also normalize legacy inline MCP.
          "default_faculty": "review",
          "faculty": {
            "review": {
              "description": "Inline review", "skills": ["audit"], "model": "anthropic/claude",
              "mcp": {"papers": {"type":"local", "command":["papers"], "enabled":false, "timeout":55}},
              "permission": {"edit":"deny"}, "workdir":{"policy":"scratch"}
            },
            "disabled": {"disable":true},
            "secret": {"hidden":true},
            "bad/name": {"prompt":"Invalid name"}
          }
        }`,
        )
        yield* fs.writeWithDirs(
          path.join(tmp.path, ".polymath", "faculty", "review.md"),
          "---\ndescription: Markdown review\npermission:\n  read: allow\n---\nCheck evidence",
        )
        yield* fs.writeWithDirs(
          path.join(tmp.path, ".polymath", "faculty", "research", "papers.md"),
          "---\nname: research-papers\nbase: replace\ncontext: isolate\n---\nResearch papers",
        )
        yield* fs.writeWithDirs(
          path.join(tmp.path, ".polymath", "faculty", "broken.md"),
          "---\nbase: invalid\n---\nInvalid definition",
        )
      }).pipe(Effect.provide(AppNodeBuilder.build(FSUtil.node)))

      yield* Effect.gen(function* () {
        const faculty = yield* Faculty.Service
        expect((yield* faculty.all()).map((entry) => entry.name)).toEqual(["research-papers", "review", "secret"])
        expect(yield* faculty.select()).toMatchObject({
          name: "review",
          prompt: "Check evidence",
          description: "Markdown review",
          base: "overlay",
          context: "summarize",
          skills: ["audit"],
          workdir: { policy: "scratch" },
          model: { providerID: "anthropic", id: "claude" },
          source_base: path.join(tmp.path, ".polymath", "faculty"),
          mcp: { papers: { disabled: true, timeout: { request: 55 } } },
          permission: [
            { action: "edit", resource: "*", effect: "deny" },
            { action: "read", resource: "*", effect: "allow" },
          ],
        })
        expect(yield* faculty.select(null)).toBeUndefined()
        expect(yield* faculty.select("secret")).toMatchObject({ name: "secret", hidden: true })
        expect(yield* faculty.select("missing").pipe(Effect.flip)).toMatchObject({ _tag: "Faculty.NotFoundError" })
      }).pipe(Effect.provide(layer(tmp.path)))
    }),
  )

  it.live("rejects missing and hidden defaults while retaining explicit clear", () =>
    Effect.gen(function* () {
      const tmp = yield* temporary
      for (const selected of ["missing", "secret"]) {
        yield* Effect.promise(() =>
          Bun.write(
            path.join(tmp.path, "polymath.json"),
            JSON.stringify({
              default_faculty: selected,
              faculty: { secret: { hidden: true } },
            }),
          ),
        )
        yield* Effect.gen(function* () {
          const faculty = yield* Faculty.Service
          expect(yield* faculty.select().pipe(Effect.flip)).toMatchObject({
            _tag: selected === "missing" ? "Faculty.NotFoundError" : "Faculty.HiddenError",
            name: selected,
          })
          expect(yield* faculty.select(null)).toBeUndefined()
        }).pipe(Effect.provide(layer(tmp.path)))
      }
    }),
  )

  it.live("loads remote definitions once, keeps local overrides and isolates cache entries by source", () =>
    Effect.gen(function* () {
      const tmp = yield* temporary
      const requests: string[] = []
      const server = yield* Effect.acquireRelease(
        Effect.sync(() =>
          Bun.serve({
            hostname: "127.0.0.1",
            port: 0,
            fetch(request) {
              const pathname = new URL(request.url).pathname
              requests.push(pathname)
              if (pathname.endsWith("index.json"))
                return Response.json({
                  faculties: [
                    { name: "review", version: "1", files: ["faculty.md"] },
                    { name: "missing", files: ["README.md"] },
                    { name: "../escape", files: ["faculty.md"] },
                    { name: "unsafe", files: ["faculty.md", "../outside"] },
                  ],
                })
              return new Response(`---\nname: review\ndescription: Remote ${pathname}\n---\nRemote prompt`)
            },
          }),
        ),
        (server) => Effect.sync(() => server.stop(true)),
      )
      yield* Effect.promise(() =>
        Bun.write(
          path.join(tmp.path, "polymath.json"),
          JSON.stringify({
            faculty_urls: [`${server.url}first/`],
            faculty: { review: { prompt: "Local prompt" } },
          }),
        ),
      )
      yield* Effect.gen(function* () {
        const faculty = yield* Faculty.Service
        const discovery = yield* FacultyDiscovery.Service
        expect(yield* faculty.get("review")).toMatchObject({
          prompt: "Local prompt",
          description: "Remote /first/review/faculty.md",
        })
        expect(yield* faculty.all()).toHaveLength(1)
        expect(requests.filter((url) => url.endsWith("faculty.md"))).toEqual(["/first/review/faculty.md"])
        const second = yield* discovery.pull(`${server.url}second/`)
        expect(second).toHaveLength(1)
        expect(yield* Effect.promise(() => Bun.file(path.join(second[0], "faculty.md")).text())).toContain(
          "Remote /second/review/faculty.md",
        )
        expect(requests.filter((url) => url.endsWith("faculty.md"))).toEqual([
          "/first/review/faculty.md",
          "/second/review/faculty.md",
        ])
      }).pipe(Effect.provide(layer(tmp.path)))
    }),
  )
})
