import { Commands } from "../commands"
import { Runtime } from "../../framework/runtime"
import { Effect, Option } from "effect"

export default Runtime.handler(Commands, (input) =>
  Effect.gen(function* () {
    const faculty = Option.getOrUndefined(input.faculty)
    const tag = Option.getOrUndefined(input.tag)
    const sessionID = Option.getOrUndefined(input.session)
    const sandbox = Option.getOrUndefined(input.sandbox)
    if (tag) process.env.PHASEAGENT_RUN_TAG = tag
    const { runTui } = yield* Effect.promise(() => import("../../tui"))
    yield* runTui({
      faculty,
      scratch: input.scratch,
      tag,
      sessionID,
      auto: input.auto,
      fullAuto: input["full-auto"],
      sandbox,
    })
  }),
)
