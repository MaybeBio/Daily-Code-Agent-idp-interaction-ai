export * as ConfigPaths from "./paths"

import path from "path"
import { Flag } from "@polymath-ai/core/flag/flag"
import { Global } from "@polymath-ai/core/global"
import { unique } from "remeda"
import * as Effect from "effect/Effect"
import { FSUtil } from "@polymath-ai/core/fs-util"

export const files = Effect.fn("ConfigPaths.projectFiles")(function* (
  name: string,
  directory: string,
  worktree?: string,
) {
  const afs = yield* FSUtil.Service
  return (yield* afs.up({
    targets: [`${name}.jsonc`, `${name}.json`],
    start: directory,
    stop: worktree,
  })).toReversed()
})

export const directories = Effect.fn("ConfigPaths.directories")(function* (directory: string, worktree?: string) {
  if (Flag.POLYMATH_CONFIG_ONLY) {
    if (!Flag.POLYMATH_CONFIG_DIR) {
      return yield* Effect.die(new Error("POLYMATH_CONFIG_ONLY requires POLYMATH_CONFIG_DIR"))
    }
    return [path.resolve(Flag.POLYMATH_CONFIG_DIR)]
  }
  const afs = yield* FSUtil.Service
  return unique([
    Global.Path.config,
    ...(!Flag.POLYMATH_DISABLE_PROJECT_CONFIG
      ? yield* afs.up({
          targets: [".polymath"],
          start: directory,
          stop: worktree,
        })
      : []),
    ...(yield* afs.up({
      targets: [".polymath"],
      start: Global.Path.home,
      stop: Global.Path.home,
    })),
    ...(Flag.POLYMATH_CONFIG_DIR ? [Flag.POLYMATH_CONFIG_DIR] : []),
  ])
})

export function fileInDirectory(dir: string, name: string) {
  return [path.join(dir, `${name}.json`), path.join(dir, `${name}.jsonc`)]
}
