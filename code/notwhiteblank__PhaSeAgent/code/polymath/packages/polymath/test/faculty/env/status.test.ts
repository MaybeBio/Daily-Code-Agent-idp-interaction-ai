import { describe, expect } from "bun:test"
import path from "path"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { Effect } from "effect"
import { Faculty } from "../../../src/faculty"
import { FacultyEnv } from "../../../src/faculty/env"
import { Scan } from "../../../src/faculty/env/scan"
import { testEffect } from "../../lib/effect"

const it = testEffect(LayerNode.compile(LayerNode.group([FacultyEnv.node, FSUtil.node])))

const faculty = (name: string, environments: string[]): Faculty.Info =>
  ({ name, environments, options: {} }) as Faculty.Info

describe("faculty env status", () => {
  it.instance("reports a declared env as missing when its directory is absent", () =>
    Effect.gen(function* () {
      const svc = yield* FacultyEnv.Service
      const statuses = yield* svc.status(faculty("f", ["phasepred"]))
      expect(statuses).toEqual([{ env: "phasepred", path: Scan.envDir("phasepred"), manifest: undefined }])
    }),
  )

  it.instance("returns an empty list for a faculty without environments", () =>
    Effect.gen(function* () {
      const svc = yield* FacultyEnv.Service
      expect(yield* svc.status(faculty("f", []))).toEqual([])
    }),
  )

  it.instance("all() lists an installed env with its manifest", () =>
    Effect.gen(function* () {
      const fsys = yield* FSUtil.Service
      const dir = Scan.envDir("phasepred")
      yield* fsys.ensureDir(dir)
      const manifest = "# env: phasepred\n## mamba\n- python=3.12\n"
      yield* fsys.writeFileString(path.join(dir, ".env-manifest.md"), manifest)
      const all = yield* FacultyEnv.Service.use((svc) => svc.all())
      expect(all).toEqual([{ env: "phasepred", path: dir, manifest }])
    }),
  )

  it.instance("remove deletes an installed env directory", () =>
    Effect.gen(function* () {
      const fsys = yield* FSUtil.Service
      const dir = Scan.envDir("phasepred")
      yield* fsys.ensureDir(dir)
      yield* FacultyEnv.Service.use((svc) => svc.remove("phasepred"))
      expect(yield* fsys.existsSafe(dir)).toBe(false)
    }),
  )
})
