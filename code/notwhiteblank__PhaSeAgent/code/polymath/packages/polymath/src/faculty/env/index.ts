export * as FacultyEnv from "."

import { Context, Effect, Layer } from "effect"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { Faculty } from "@/faculty"
import { Scan } from "./scan"

export interface Interface {
  readonly status: (faculty: Faculty.Info) => Effect.Effect<Scan.EnvStatus[]>
  readonly all: () => Effect.Effect<Scan.EnvStatus[]>
  readonly remove: (name: string) => Effect.Effect<void>
}

export class Service extends Context.Service<Service, Interface>()("@polymath/FacultyEnv") {}

const layer = Layer.effect(
  Service,
  Effect.gen(function* () {
    const fsys = yield* FSUtil.Service

    const provide = <A, E, R>(effect: Effect.Effect<A, E, R>) =>
      effect.pipe(Effect.provideService(FSUtil.Service, fsys))

    const status = Effect.fn("FacultyEnv.status")(function* (faculty: Faculty.Info) {
      const scanned = yield* provide(Scan.scan())
      const declared = faculty.environments ?? []
      const byName = new Map(scanned.map((item) => [item.env, item]))
      return declared.map((name) => byName.get(name) ?? { env: name, path: Scan.envDir(name), manifest: undefined })
    })

    const all = Effect.fn("FacultyEnv.all")(function* () {
      return yield* provide(Scan.scan())
    })

    const remove = Effect.fn("FacultyEnv.remove")(function* (name: string) {
      const dir = Scan.envDir(name)
      if (yield* fsys.isDir(dir)) {
        yield* fsys.remove(dir, { recursive: true, force: true }).pipe(Effect.catch(() => Effect.void))
      }
    })

    return Service.of({ status, all, remove })
  }),
)

export const node = LayerNode.make({
  service: Service,
  layer,
  deps: [FSUtil.node],
})
