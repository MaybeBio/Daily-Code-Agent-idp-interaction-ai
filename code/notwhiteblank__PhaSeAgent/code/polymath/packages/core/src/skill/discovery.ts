export * as SkillDiscovery from "./discovery"

import { Context, Effect, Layer } from "effect"
import { FSUtil } from "../fs-util"
import { Global } from "../global"
import { makeGlobalNode } from "../effect/app-node"
import { httpClient } from "../effect/app-node-platform"
import { AbsolutePath } from "../schema"
import { RemoteDefinitions } from "../config/remote-definitions"

export interface Interface {
  readonly pull: (url: string) => Effect.Effect<AbsolutePath[]>
}

export class Service extends Context.Service<Service, Interface>()("@polymath/v2/SkillDiscovery") {}

const layer = Layer.effect(
  Service,
  RemoteDefinitions.make({ collection: "skills", entrypoints: (name) => ["SKILL.md", `${name}.md`] }),
)

export const node = makeGlobalNode({ service: Service, layer, deps: [httpClient, FSUtil.node, Global.node] })
