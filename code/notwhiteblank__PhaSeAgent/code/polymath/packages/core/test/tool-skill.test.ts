import fs from "fs/promises"
import path from "path"
import { describe, expect } from "bun:test"
import { Effect, Layer } from "effect"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { PermissionV2 } from "@polymath-ai/core/permission"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SkillV2 } from "@polymath-ai/core/skill"
import { SkillTool } from "@polymath-ai/core/tool/skill"
import { ToolRegistry } from "@polymath-ai/core/tool/registry"
import { ToolOutputStore } from "@polymath-ai/core/tool-output-store"
import { tmpdir } from "./fixture/tmpdir"
import { it } from "./lib/effect"
import { toolIdentity, executeTool, settleTool, toolDefinitions } from "./lib/tool"

const sessionID = SessionV2.ID.make("ses_skill_tool_test")

describe("SkillTool", () => {
  it.live("lists available skills, authorizes the selected name, and loads model-facing content", () =>
    Effect.acquireRelease(
      Effect.promise(() => tmpdir()),
      (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
    ).pipe(
      Effect.flatMap((tmp) =>
        Effect.gen(function* () {
          const directory = path.join(tmp.path, "effect")
          const location = path.join(directory, "SKILL.md")
          const reference = path.join(directory, "reference.md")
          yield* Effect.promise(() => fs.mkdir(directory, { recursive: true }))
          yield* Effect.promise(() =>
            Promise.all([fs.writeFile(location, "unused"), fs.writeFile(reference, "reference")]),
          )

          const info: SkillV2.Info = {
            name: "effect",
            description: "Use Effect",
            location: AbsolutePath.make(location),
            content: "# Effect\n\nGuidance",
          }
          let current = [info]
          const assertions: PermissionV2.AssertInput[] = []
          let deny = false
          const permission = Layer.succeed(
            PermissionV2.Service,
            PermissionV2.Service.of({
              assert: (input) =>
                Effect.sync(() => assertions.push(input)).pipe(
                  Effect.andThen(deny ? Effect.fail(new PermissionV2.BlockedError({ rules: [] })) : Effect.void),
                ),
              ask: () => Effect.die("unused"),
              reply: () => Effect.die("unused"),
              get: () => Effect.die("unused"),
              forSession: () => Effect.die("unused"),
              list: () => Effect.die("unused"),
            }),
          )
          const skills = Layer.succeed(
            SkillV2.Service,
            SkillV2.Service.of({
              transform: (_transform) => Effect.die("unused"),
              reload: () => Effect.die("unused"),
              sources: () => Effect.die("unused"),
              list: () => Effect.succeed(current),
            }),
          )
          const skillToolLayer = AppNodeBuilder.build(
            LayerNode.group([ToolRegistry.node, ToolRegistry.toolsNode, SkillTool.node]),
            [
              [PermissionV2.node, permission],
              [SkillV2.node, skills],
              [ToolOutputStore.node, ToolOutputStore.nodeWithoutConfig],
            ],
          )

          return yield* Effect.gen(function* () {
            const registry = yield* ToolRegistry.Service
            expect((yield* toolDefinitions(registry))[0]).toMatchObject({
              name: "skill",
              description: SkillTool.description,
            })
            expect(
              yield* executeTool(registry, {
                sessionID,
                ...toolIdentity,
                call: { type: "tool-call", id: "call-skill", name: "skill", input: { name: "effect" } },
              }),
            ).toEqual({
              type: "text",
              value: SkillTool.toModelOutput(info, [reference]),
            })
            expect(SkillTool.toModelOutput(info, [reference])).toContain(`Base directory for this skill: ${directory}`)
            expect(
              yield* settleTool(registry, {
                sessionID,
                ...toolIdentity,
                call: { type: "tool-call", id: "call-skill-overflow", name: "skill", input: { name: "effect" } },
              }),
            ).toMatchObject({
              result: { type: "text", value: SkillTool.toModelOutput(info, [reference]) },
              output: { structured: { name: "effect" } },
            })
            expect(assertions).toMatchObject([
              { sessionID, action: "skill", resources: ["effect"], save: ["effect"] },
              { sessionID, action: "skill", resources: ["effect"], save: ["effect"] },
            ])
            expect(
              yield* executeTool(registry, {
                sessionID,
                ...toolIdentity,
                call: { type: "tool-call", id: "call-missing-skill", name: "skill", input: { name: "missing" } },
              }),
            ).toEqual({ type: "error", value: "Unable to load skill missing" })
            deny = true
            expect(
              yield* executeTool(registry, {
                sessionID,
                ...toolIdentity,
                call: { type: "tool-call", id: "call-denied-skill", name: "skill", input: { name: "effect" } },
              }),
            ).toEqual({ type: "error", value: "Unable to load skill effect" })
            deny = false
            const outside = path.join(tmp.path, "outside.md")
            yield* Effect.promise(() =>
              Promise.all([
                fs.writeFile(outside, "not a package resource"),
                fs.symlink(outside, path.join(directory, "escape.md")),
                fs.writeFile(path.join(directory, "script.py"), "not documentation"),
                fs.symlink(path.join(directory, "script.py"), path.join(directory, "script-alias.md")),
                fs.mkdir(path.join(directory, "folder.md")),
              ]),
            )
            const mounted = path.join(tmp.path, "mounted")
            yield* Effect.promise(() => fs.symlink(directory, mounted, "dir"))
            current = [{ ...info, location: AbsolutePath.make(path.join(mounted, "SKILL.md")) }]
            const beforeResource = assertions.length
            expect(
              yield* executeTool(registry, {
                sessionID,
                ...toolIdentity,
                call: {
                  type: "tool-call",
                  id: "call-skill-reference",
                  name: "skill",
                  input: { name: "effect", resource: "reference.md" },
                },
              }),
            ).toEqual({ type: "text", value: "# Skill resource: effect/reference.md\n\nreference" })
            expect(assertions.slice(beforeResource)).toMatchObject([
              { sessionID, action: "skill", resources: ["effect"], save: ["effect"] },
            ])
            for (const resource of [
              "../outside.md",
              outside,
              "escape.md",
              "script.py",
              "script-alias.md",
              "folder.md",
              "missing.md",
            ]) {
              expect(
                yield* executeTool(registry, {
                  sessionID,
                  ...toolIdentity,
                  call: {
                    type: "tool-call",
                    id: "call-invalid-resource-" + resource,
                    name: "skill",
                    input: { name: "effect", resource },
                  },
                }),
              ).toEqual({ type: "error", value: "Unable to load skill effect" })
            }
            deny = true
            expect(
              yield* executeTool(registry, {
                sessionID,
                ...toolIdentity,
                call: {
                  type: "tool-call",
                  id: "call-denied-resource",
                  name: "skill",
                  input: { name: "effect", resource: "reference.md" },
                },
              }),
            ).toEqual({ type: "error", value: "Unable to load skill effect" })
            deny = false
            const flat = SkillV2.Info.make({
              name: "public",
              description: "Public guidance",
              location: AbsolutePath.make(path.join(tmp.path, "public.md")),
              content: "Public",
            })
            yield* Effect.promise(() =>
              Promise.all([
                fs.writeFile(flat.location, "public"),
                fs.writeFile(path.join(tmp.path, "secret.md"), "secret"),
              ]),
            )
            current = [flat]
            expect(
              yield* executeTool(registry, {
                sessionID,
                ...toolIdentity,
                call: { type: "tool-call", id: "call-flat-skill", name: "skill", input: { name: "public" } },
              }),
            ).toEqual({ type: "text", value: SkillTool.toModelOutput(flat, []) })
            expect(
              yield* executeTool(registry, {
                sessionID,
                ...toolIdentity,
                call: {
                  type: "tool-call",
                  id: "call-flat-neighbor",
                  name: "skill",
                  input: { name: "public", resource: "secret.md" },
                },
              }),
            ).toEqual({ type: "error", value: "Unable to load skill public" })
            expect(yield* Effect.promise(() => fs.readFile(outside, "utf8"))).toBe("not a package resource")
          }).pipe(Effect.provide(skillToolLayer))
        }),
      ),
    ),
  )
})
