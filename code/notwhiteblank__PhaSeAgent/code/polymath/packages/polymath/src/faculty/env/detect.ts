export * as Detect from "./detect"

import os from "os"
import path from "path"
import { Effect } from "effect"
import { FSUtil } from "@polymath-ai/core/fs-util"

export interface Candidate {
  readonly path: string
  readonly source: "path" | "location"
}

const BINARIES = ["mamba", "conda", "micromamba"] as const

const COMMON_LOCATIONS = [
  "~/miniforge3",
  "~/miniforge-pypy3",
  "~/mambaforge",
  "~/miniconda3",
  "~/anaconda3",
  "/opt/miniforge3",
  "/opt/mambaforge",
  "/opt/miniconda3",
  "/opt/conda",
  "/usr/local/miniforge3",
]

const expand = (p: string) => (p.startsWith("~/") ? path.join(os.homedir(), p.slice(2)) : p)

const rootFromBinary = (binary: string): string => {
  const dir = path.dirname(binary)
  if (path.basename(dir) === "condabin") return path.dirname(dir)
  if (path.basename(dir) === "bin") return path.dirname(dir)
  return dir
}

export const detect = Effect.fn("Detect.detect")(function* () {
  const fsys = yield* FSUtil.Service
  const seen = new Set<string>()
  const candidates: Candidate[] = []

  for (const name of BINARIES) {
    const binary = Bun.which(name)
    if (!binary) continue
    const root = rootFromBinary(binary)
    if (seen.has(root)) continue
    const valid =
      (yield* fsys.isFile(path.join(root, "bin", "conda"))) ||
      (yield* fsys.isFile(path.join(root, "bin", "mamba"))) ||
      (yield* fsys.isFile(path.join(root, "condabin", "conda")))
    if (!valid) continue
    seen.add(root)
    candidates.push({ path: root, source: "path" })
  }

  for (const location of COMMON_LOCATIONS) {
    const root = expand(location)
    if (seen.has(root)) continue
    const valid =
      (yield* fsys.isFile(path.join(root, "bin", "conda"))) ||
      (yield* fsys.isFile(path.join(root, "bin", "mamba"))) ||
      (yield* fsys.isFile(path.join(root, "condabin", "conda")))
    if (!valid) continue
    seen.add(root)
    candidates.push({ path: root, source: "location" })
  }

  return candidates
})
