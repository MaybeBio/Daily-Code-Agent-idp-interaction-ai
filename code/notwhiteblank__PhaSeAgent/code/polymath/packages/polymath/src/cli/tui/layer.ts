import { run as runTui, type TuiInput } from "@polymath-ai/tui"
import { Global } from "@polymath-ai/core/global"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { Effect } from "effect"

export function run(input: TuiInput) {
  return runTui(input).pipe(Effect.provide(AppNodeBuilder.build(Global.node)))
}
