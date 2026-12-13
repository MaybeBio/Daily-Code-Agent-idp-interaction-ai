export * as Manifest from "./manifest"

import path from "path"
import { Effect } from "effect"
import { FSUtil } from "@polymath-ai/core/fs-util"

export const fileName = ".env-manifest.md"

export const read = Effect.fn("Manifest.read")(function* (envDir: string) {
  const fsys = yield* FSUtil.Service
  return yield* fsys.readFileStringSafe(path.join(envDir, fileName)).pipe(
    Effect.catch(() => Effect.succeed(undefined)),
  )
})
