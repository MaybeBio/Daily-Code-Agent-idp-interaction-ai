export * as Scan from "./scan"

import path from "path"
import { Effect } from "effect"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { Global } from "@polymath-ai/core/global"
import { Manifest } from "./manifest"

export interface EnvStatus {
  readonly env: string
  readonly path: string
  readonly manifest: string | undefined
}

export const envRoot = () => path.join(Global.Path.cache, "faculty-envs", "envs")

export const envDir = (name: string) => path.join(envRoot(), name)

export const scan = Effect.fn("Scan.scan")(function* () {
  const fsys = yield* FSUtil.Service
  const root = envRoot()
  if (!(yield* fsys.existsSafe(root))) return [] as EnvStatus[]
  const entries = yield* fsys.readDirectoryEntries(root).pipe(Effect.catch(() => Effect.succeed([])))
  const statuses: EnvStatus[] = []
  for (const entry of entries) {
    if (entry.type !== "directory") continue
    const dir = path.join(root, entry.name)
    const manifest = yield* Manifest.read(dir)
    statuses.push({ env: entry.name, path: dir, manifest })
  }
  return statuses.sort((a, b) => a.env.localeCompare(b.env))
})
