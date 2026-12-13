#!/usr/bin/env bun

import { NodeRuntime, NodeServices } from "@effect/platform-node"
import { Effect } from "effect"
import { Commands } from "./commands/commands"
import { Runtime } from "./framework/runtime"

declare const POLYMATH_VERSION: string | undefined

const Handlers = Runtime.handlers(Commands, {
  $: () => import("./commands/handlers/default"),
  api: () => import("./commands/handlers/api"),
  debug: {
    agents: () => import("./commands/handlers/debug/agents"),
    isolation: () => import("./commands/handlers/debug/isolation"),
  },
  migrate: () => import("./commands/handlers/migrate"),
  run: () => import("./commands/handlers/run"),
})

Runtime.run(Commands, Handlers, {
  version: typeof POLYMATH_VERSION === "string" ? POLYMATH_VERSION : "0.1.0",
}).pipe(
  Effect.provide(NodeServices.layer),
  Effect.scoped,
  NodeRuntime.runMain,
)
