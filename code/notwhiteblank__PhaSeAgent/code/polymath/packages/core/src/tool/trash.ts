export * as TrashTool from "./trash"

import path from "path"
import { Effect, Layer, Schema } from "effect"
import { ConfigPhaseagent } from "../config/phaseagent"
import { makeLocationNode } from "../effect/app-node"
import { FSUtil } from "../fs-util"
import { Location } from "../location"
import { PermissionV2 } from "../permission"
import { ToolRegistry } from "./registry"
import { Tool } from "./tool"
import { Tools } from "./tools"

const name = "trash"

const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const tools = yield* Tools.Service
    const fs = yield* FSUtil.Service
    const location = yield* Location.Service
    const permission = yield* PermissionV2.Service
    yield* tools
      .register({
        [name]: Tool.make({
          description:
            "Move a discarded intermediate directory under experiments/<tag>/work to the current project's recoverable trash. This tool preserves the directory and its contents.",
          input: Schema.Struct({ path: Schema.String }),
          output: Schema.Struct({ destination: Schema.String }),
          toModelOutput: ({ output }) => [{ type: "text", text: `Moved to ${output.destination}` }],
          execute: (input, context) =>
            Effect.gen(function* () {
              const root = yield* Effect.promise(() => ConfigPhaseagent.findProjectRoot(location.directory))
              if (!root) return yield* new Tool.Failure({ message: "Trash requires an initialized project" })
              const project = yield* fs.realPath(root)
              const source = path.resolve(location.directory, input.path)
              const canonical = yield* fs.realPath(source)
              const relative = path.relative(project, canonical)
              if (
                canonical !== source ||
                !/^experiments\/[^/]+\/work(?:\/[^/]+)+$/.test(relative) ||
                !(yield* fs.isDir(canonical))
              )
                return yield* new Tool.Failure({
                  message: "Select a real intermediate directory below experiments/<tag>/work/",
                })
              yield* permission.assert({
                action: name,
                resources: [canonical],
                sessionID: context.sessionID,
                agent: context.agent,
                policy: context.policy,
                source: { type: "tool", messageID: context.assistantMessageID, callID: context.toolCallID },
              })
              const state = path.join(project, ".phaseagent")
              if ((yield* fs.realPath(state)) !== state)
                return yield* new Tool.Failure({ message: "Unexpected project state directory" })
              const trash = path.join(state, "trash")
              yield* fs.ensureDir(trash)
              if ((yield* fs.realPath(trash)) !== trash)
                return yield* new Tool.Failure({ message: "Unexpected project trash directory" })
              const destination = path.join(trash, `${path.basename(canonical)}-${crypto.randomUUID()}`)
              yield* fs.rename(canonical, destination)
              return { destination }
            }).pipe(
              Effect.mapError((error) =>
                error instanceof Tool.Failure
                  ? error
                  : new Tool.Failure({ message: error.message || "Unable to move intermediate directory", error }),
              ),
            ),
        }),
      })
      .pipe(Effect.orDie)
  }),
)

export const node = makeLocationNode({
  name: "tool/trash",
  layer,
  deps: [ToolRegistry.node, FSUtil.node, Location.node, PermissionV2.node],
})
