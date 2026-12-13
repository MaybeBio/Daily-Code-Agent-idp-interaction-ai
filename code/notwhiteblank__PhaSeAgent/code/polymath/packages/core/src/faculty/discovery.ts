export * as FacultyDiscovery from "./discovery"

import { Context, Effect, Layer } from "effect"
import { RemoteDefinitions } from "../config/remote-definitions"
import { makeGlobalNode } from "../effect/app-node"
import { httpClient } from "../effect/app-node-platform"
import { FSUtil } from "../fs-util"
import { Global } from "../global"
import { AbsolutePath } from "../schema"

export interface Interface {
  readonly pull: (url: string) => Effect.Effect<AbsolutePath[]>
}

export class Service extends Context.Service<Service, Interface>()("@polymath/FacultyDiscovery") {}

const layer = Layer.effect(
  Service,
  RemoteDefinitions.make({ collection: "faculties", entrypoints: () => ["faculty.md"] }),
)

export const node = makeGlobalNode({ service: Service, layer, deps: [httpClient, FSUtil.node, Global.node] })
