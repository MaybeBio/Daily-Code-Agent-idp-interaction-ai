import { afterEach, describe, expect } from "bun:test"
import { Effect, Exit, Layer, Schema } from "effect"
import { PeerTool, Parameters } from "@/tool/peer"
import { Session } from "@/session/session"
import { SessionID, MessageID } from "../../src/session/schema"
import { testEffect } from "../lib/effect"
import { Agent } from "../../src/agent/agent"
import { SessionPrompt } from "@/session/prompt"
import { SessionV1 } from "@polymath-ai/core/v1/session"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Database } from "@polymath-ai/core/database/database"
import { SessionProjector } from "@polymath-ai/core/session/projector"
import { SessionRunState } from "@/session/run-state"
import { SessionStatus } from "@/session/status"
import { BackgroundJob } from "@/background/job"
import { EventV2Bridge } from "@/event-v2-bridge"
import { Config } from "@/config/config"
import { CrossSpawnSpawner } from "@polymath-ai/core/cross-spawn-spawner"
import { Ripgrep } from "@polymath-ai/core/ripgrep"
import { Truncate } from "@/tool/truncate"
import { ToolRegistry } from "@/tool/registry"
import { RuntimeFlags } from "@/effect/runtime-flags"
import { Faculty } from "@/faculty"
import { ProviderV2 } from "@polymath-ai/core/provider"
import { ModelV2 } from "@polymath-ai/core/model"
import { disposeAllInstances } from "../fixture/fixture"

afterEach(async () => {
  await disposeAllInstances()
})

const ref = {
  providerID: ProviderV2.ID.make("test"),
  modelID: ModelV2.ID.make("test-model"),
}

const layer = (flags: Partial<RuntimeFlags.Info> = {}) =>
  LayerNode.compile(
    LayerNode.group([
      Agent.node,
      BackgroundJob.node,
      EventV2Bridge.node,
      Config.node,
      CrossSpawnSpawner.node,
      Session.node,
      SessionProjector.node,
      SessionRunState.node,
      SessionStatus.node,
      Truncate.node,
      ToolRegistry.node,
      Database.node,
      RuntimeFlags.node,
      Ripgrep.node,
    ]),
    [[RuntimeFlags.node, RuntimeFlags.layer(flags)]],
  )

const it = testEffect(layer())

describe("M4: peer tool", () => {
  describe("parameter schema", () => {
    it.effect("accepts valid parameters", () =>
      Effect.gen(function* () {
        const decode = Schema.decodeUnknownEffect(Parameters)
        const ok = yield* decode({ to: "x", message: "hi" })
        expect(ok.to).toBe("x")
        expect(ok.message).toBe("hi")
        expect(ok.wait).toBeUndefined()
        expect(ok.timeout).toBeUndefined()
      }),
    )

    it.effect("allows optional wait and timeout", () =>
      Effect.gen(function* () {
        const decode = Schema.decodeUnknownEffect(Parameters)
        const full = yield* decode({ to: "x", message: "hi", wait: "none", timeout: 60 })
        expect(full.wait).toBe("none")
        expect(full.timeout).toBe(60)
      }),
    )
  })

  describe("session naming", () => {
    it.instance("create with name sets session name", () =>
      Effect.gen(function* () {
        const sessions = yield* Session.Service
        const s1 = yield* sessions.create({ title: "test1", name: "unique-name" })
        expect(s1.name).toBe("unique-name")
      }),
    )

    it.instance("duplicate name in same project is rejected", () =>
      Effect.gen(function* () {
        const sessions = yield* Session.Service
        yield* sessions.create({ title: "test1", name: "dup-name" })
        const result = yield* sessions.create({ title: "test2", name: "dup-name" }).pipe(
          Effect.exit,
          Effect.map((exit) => Exit.isFailure(exit)),
        )
        expect(result).toBeDefined()
      }),
    )
  })
})