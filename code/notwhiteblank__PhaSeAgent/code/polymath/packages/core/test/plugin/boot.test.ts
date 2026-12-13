import path from "path"
import { describe, expect } from "bun:test"
import { Effect, Layer, Schema } from "effect"
import { AgentV2 } from "@polymath-ai/core/agent"
import { Config } from "@polymath-ai/core/config"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Global } from "@polymath-ai/core/global"
import { Location } from "@polymath-ai/core/location"
import { ModelsDev } from "@polymath-ai/core/models-dev"
import { PluginInternal } from "@polymath-ai/core/plugin/internal"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SkillV2 } from "@polymath-ai/core/skill"
import { location } from "../fixture/location"
import { tmpdir } from "../fixture/tmpdir"
import { testEffect } from "../lib/effect"

const it = testEffect(Layer.empty)

describe("Location plugin boot", () => {
  it.live("does not expose empty Agent and Skill registries while initial transforms are still loading", () =>
    Effect.gen(function* () {
      const tmp = yield* Effect.acquireRelease(
        Effect.promise(() => tmpdir()),
        (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
      )
      yield* Effect.promise(() => Bun.write(path.join(tmp.path, "skills", "route", "SKILL.md"),
        "---\nname: route\ndescription: Route a scientific question\n---\nSelect a specialist.\n"))
      const entries = [new Config.Document({ type: "document", info: Schema.decodeUnknownSync(Config.Info)({
        default_agent: "research", agents: { research: { description: "Research assistant" } },
        skills: [path.join(tmp.path, "skills")],
      }) })]
      yield* Effect.gen(function* () {
        const agents = yield* AgentV2.Service
        const skills = yield* SkillV2.Service
        expect(String((yield* agents.select()).info?.id)).toBe("research")
        expect((yield* skills.list()).map((skill) => skill.name)).toContain("route")
      }).pipe(Effect.provide(AppNodeBuilder.build(LayerNode.group([PluginInternal.node, AgentV2.node, SkillV2.node]), [
        [Location.node, Layer.succeed(Location.Service, location({ directory: AbsolutePath.make(tmp.path) }))],
        [Global.node, Global.layerWith({ home: tmp.path, config: path.join(tmp.path, "global"), data: path.join(tmp.path, "data"), cache: path.join(tmp.path, "cache") })],
        [Config.node, Layer.succeed(Config.Service, Config.Service.of({ entries: () => Effect.sleep("20 millis").pipe(Effect.as(entries)) }))],
        [ModelsDev.node, Layer.succeed(ModelsDev.Service, ModelsDev.Service.of({ get: () => Effect.succeed({}), refresh: () => Effect.void }))],
      ])))
    }),
  )
})
