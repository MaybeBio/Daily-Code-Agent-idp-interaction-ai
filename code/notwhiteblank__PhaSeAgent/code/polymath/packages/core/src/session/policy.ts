export * as SessionPolicy from "./policy"

import path from "path"
import { Context, Effect, Layer } from "effect"
import { Permission } from "@polymath-ai/schema/permission"
import { AgentV2 } from "../agent"
import { Faculty } from "../faculty"
import { Global } from "../global"
import { Location } from "../location"
import { makeLocationNode } from "../effect/app-node"
import { ModelV2 } from "../model"
import { SessionSchema } from "./schema"

/** Immutable input to one provider turn and its child tool invocations. */
export interface Selection {
  readonly agent: AgentV2.Selection
  readonly faculty: Faculty.Info | undefined
  readonly permissions: Permission.Ruleset
  readonly workdir: string
}

export type Error = Faculty.NotFoundError | Faculty.HiddenError

export interface Interface {
  readonly resolve: (session: SessionSchema.Info, agent?: AgentV2.ID) => Effect.Effect<Selection, Error>
}

export class Service extends Context.Service<Service, Interface>()("@polymath/SessionPolicy") {}

export const permits = (selection: Selection, capability: { readonly type: "skill" | "mcp"; readonly name: string }) =>
  Faculty.permits(selection.faculty, capability)

export const model = (selection: Selection, saved?: ModelV2.Ref, explicit?: ModelV2.Ref) =>
  explicit ?? selection.agent.info?.model ?? selection.faculty?.model ?? saved

const layer = Layer.effect(
  Service,
  Effect.gen(function* () {
    const agents = yield* AgentV2.Service
    const faculties = yield* Faculty.Service
    const location = yield* Location.Service
    const global = yield* Global.Service
    return Service.of({
      resolve: Effect.fn("SessionPolicy.resolve")(function* (session, agentID) {
        const agent = yield* agents.select(agentID ?? session.agent)
        const faculty = yield* faculties.select(session.faculty)
        const workdir =
          faculty?.workdir?.policy === "scratch"
            ? path.join(
                location.project.directory,
                ".polymath",
                "faculty-work",
                encodeURIComponent(session.id),
                faculty.name,
              )
            : faculty?.workdir?.policy === "path"
              ? path.resolve(
                  location.project.directory,
                  faculty.workdir.path?.startsWith("~/")
                    ? path.join(global.home, faculty.workdir.path.slice(2))
                    : (faculty.workdir.path ?? ""),
                )
              : location.directory
        const scratch: Permission.Ruleset =
          faculty?.workdir?.policy === "scratch"
            ? [
                {
                  action: "external_directory",
                  resource: path.join(workdir, "*").replaceAll("\\", "/"),
                  effect: "allow",
                },
              ]
            : []
        return {
          agent,
          faculty,
          workdir,
          permissions: agent.info
            ? [...agent.info.permissions, ...(faculty?.permission ?? []), ...scratch, ...(session.permissions ?? [])]
            : [{ action: "*", resource: "*", effect: "deny" }],
        }
      }),
    })
  }),
)

export const node = makeLocationNode({
  service: Service,
  layer,
  deps: [AgentV2.node, Faculty.node, Location.node, Global.node],
})
