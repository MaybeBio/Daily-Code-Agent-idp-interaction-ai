import fs from "fs/promises"
import path from "path"
import { describe, expect } from "bun:test"
import { Effect, Layer } from "effect"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { FileSystem } from "@polymath-ai/core/filesystem"
import { Location } from "@polymath-ai/core/location"
import { PermissionV2 } from "@polymath-ai/core/permission"
import { Ripgrep } from "@polymath-ai/core/ripgrep"
import { AbsolutePath, RelativePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { GlobTool } from "@polymath-ai/core/tool/glob"
import { ToolRegistry } from "@polymath-ai/core/tool/registry"
import { ToolOutputStore } from "@polymath-ai/core/tool-output-store"
import { location } from "./fixture/location"
import { tmpdir } from "./fixture/tmpdir"
import { it } from "./lib/effect"
import { executeTool, toolIdentity } from "./lib/tool"

describe("GlobTool", () => {
  it.live("rejects out-of-Location roots before scanning and recovers with an in-Location path", () =>
    Effect.acquireRelease(
      Effect.promise(() => tmpdir()),
      (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
    ).pipe(
      Effect.flatMap((tmp) =>
        Effect.gen(function* () {
          const directory = path.join(tmp.path, "work")
          const mounted = path.join(tmp.path, "mounted")
          yield* Effect.promise(async () => {
            await fs.mkdir(path.join(directory, "data"), { recursive: true })
            await fs.mkdir(path.join(tmp.path, "outside"))
            await fs.writeFile(path.join(directory, "file.txt"), "content")
            await fs.symlink(directory, mounted, "dir")
            await fs.symlink(path.join(tmp.path, "outside"), path.join(directory, "escape"), "dir")
            await fs.symlink(path.join(directory, "data"), path.join(directory, "alias"), "dir")
          })
          const assertions: PermissionV2.AssertInput[] = []
          const scans: Ripgrep.GlobInput[] = []
          let allow = true
          const permission = Layer.succeed(
            PermissionV2.Service,
            PermissionV2.Service.of({
              assert: (input) =>
                Effect.sync(() => assertions.push(input)).pipe(
                  Effect.andThen(allow ? Effect.void : Effect.fail(new PermissionV2.BlockedError({ rules: [] }))),
                ),
              ask: () => Effect.die("unused"),
              reply: () => Effect.die("unused"),
              get: () => Effect.die("unused"),
              forSession: () => Effect.die("unused"),
              list: () => Effect.die("unused"),
            }),
          )
          const ripgrep = Layer.succeed(
            Ripgrep.Service,
            Ripgrep.Service.of({
              glob: (input) =>
                Effect.sync(() => {
                  scans.push(input)
                  return [FileSystem.Entry.make({ path: RelativePath.make("item.txt"), type: "file" })]
                }),
              find: () => Effect.die("unused"),
              grep: () => Effect.die("unused"),
            }),
          )
          const layer = AppNodeBuilder.build(
            LayerNode.group([ToolRegistry.node, ToolRegistry.toolsNode, GlobTool.node]),
            [
              [
                Location.node,
                Layer.succeed(
                  Location.Service,
                  Location.Service.of(location({ directory: AbsolutePath.make(mounted) })),
                ),
              ],
              [PermissionV2.node, permission],
              [Ripgrep.node, ripgrep],
              [ToolOutputStore.node, ToolOutputStore.nodeWithoutConfig],
            ],
          )
          return yield* Effect.gen(function* () {
            const registry = yield* ToolRegistry.Service
            const call = (root?: string) =>
              executeTool(registry, {
                sessionID: SessionV2.ID.make("ses_glob_test"),
                ...toolIdentity,
                call: {
                  type: "tool-call",
                  id: "call-glob",
                  name: "glob",
                  input: { pattern: "**/*.txt", path: root, limit: 20 },
                },
              })
            for (const root of ["/", "..", "../outside", directory, "escape", "escape/subdir/..", "file.txt"]) {
              expect(yield* call(root)).toEqual({
                type: "error",
                value:
                  "Glob search root must be a directory inside the active Location. Use a relative path within it.",
              })
            }
            expect(scans).toHaveLength(0)
            expect(assertions).toHaveLength(0)
            for (const root of [undefined, ".", "data", path.join(mounted, "data"), "alias"]) {
              const result = yield* call(root)
              expect(result).toEqual({
                type: "text",
                value: path.join(
                  mounted,
                  root === "alias" ? "alias/item.txt" : root?.endsWith("data") ? "data/item.txt" : "item.txt",
                ),
              })
            }
            expect(scans.map((scan) => scan.cwd)).toEqual([
              directory,
              directory,
              path.join(directory, "data"),
              path.join(directory, "data"),
              path.join(directory, "data"),
            ])
            expect(assertions).toHaveLength(5)
            allow = false
            expect(yield* call("data")).toEqual({ type: "error", value: "Unable to find files matching **/*.txt" })
            expect(scans).toHaveLength(5)
          }).pipe(Effect.provide(layer))
        }),
      ),
      Effect.scoped,
    ),
  )
})
