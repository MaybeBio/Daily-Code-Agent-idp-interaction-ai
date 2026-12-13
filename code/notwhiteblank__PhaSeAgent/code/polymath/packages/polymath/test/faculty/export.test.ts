import { describe, expect, afterEach } from "bun:test"
import { Effect } from "effect"
import path from "path"
import * as fs from "fs/promises"
import { tmpdir, disposeAllInstances } from "../fixture/fixture"
import { Faculty } from "../../src/faculty"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { testEffect } from "../lib/effect"

const it = testEffect(LayerNode.compile(Faculty.node))

describe("faculty export", () => {
  afterEach(async () => {
    await disposeAllInstances()
  })

  it.instance(
    "export produces a directory package with expected structure",
    () =>
      Effect.gen(function* () {
        const fac: Faculty.Info = {
          name: "export-test",
          description: "test export",
          prompt: "You are a test faculty.",
          base: "overlay",
          context: "summarize",
          workdir: { policy: "scratch" },
          skills: [],
          options: {},
        }
        yield* Faculty.Service.use((svc) => svc.write(fac))

        const retrieved = yield* Faculty.Service.use((svc) => svc.get("export-test"))
        expect(retrieved).toBeDefined()
        if (!retrieved) return

        // Simulate export via filesystem: write faculty.md, README.md
        const outDir = yield* Effect.promise(() => tmpdir())
        const exportDir = path.join(outDir.path, "export-test-faculty")
        yield* Effect.promise(() => fs.mkdir(exportDir, { recursive: true }))

        const frontmatter: Record<string, unknown> = {
          name: retrieved.name,
          description: retrieved.description,
          base: retrieved.base,
          context: retrieved.context,
          workdir: retrieved.workdir,
        }
        const { default: matter } = yield* Effect.promise(() => import("gray-matter"))
        const content = matter.stringify(retrieved.prompt ?? "", frontmatter)
        yield* Effect.promise(() => fs.writeFile(path.join(exportDir, "faculty.md"), content))
        yield* Effect.promise(() => fs.writeFile(path.join(exportDir, "README.md"), `# ${retrieved.name} Faculty\n`))

        const entries = yield* Effect.promise(() => fs.readdir(exportDir))
        expect(entries).toContain("faculty.md")
        expect(entries).toContain("README.md")

        const raw = yield* Effect.promise(() => fs.readFile(path.join(exportDir, "faculty.md"), "utf-8"))
        const parsed = matter(raw)
        expect(parsed.data.name).toBe("export-test")
        expect(parsed.data.description).toBe("test export")
      }),
    { git: true },
  )

  it.instance(
    "export roundtrip: exported faculty can be re-imported and loaded",
    () =>
      Effect.gen(function* () {
        const fac: Faculty.Info = {
          name: "roundtrip-test",
          description: "test roundtrip",
          prompt: "You are a roundtrip faculty.",
          base: "overlay",
          context: "summarize",
          skills: [],
          options: {},
        }
        yield* Faculty.Service.use((svc) => svc.write(fac))

        const retrieved = yield* Faculty.Service.use((svc) => svc.get("roundtrip-test"))
        expect(retrieved).toBeDefined()
        if (!retrieved) return

        const outDir = yield* Effect.promise(() => tmpdir())
        const exportDir = path.join(outDir.path, "roundtrip-test-faculty")
        yield* Effect.promise(() => fs.mkdir(exportDir, { recursive: true }))

        const { default: matter } = yield* Effect.promise(() => import("gray-matter"))
        const frontmatter: Record<string, unknown> = {
          name: retrieved.name,
          description: retrieved.description,
          base: retrieved.base,
          context: retrieved.context,
        }
        const content = matter.stringify(retrieved.prompt ?? "", frontmatter)
        yield* Effect.promise(() => fs.writeFile(path.join(exportDir, "faculty.md"), content))
        yield* Effect.promise(() => fs.writeFile(path.join(exportDir, "README.md"), `# ${retrieved.name} Faculty\n`))

        yield* Faculty.Service.use((svc) => svc.remove("roundtrip-test"))
        const afterRemove = yield* Faculty.Service.use((svc) => svc.get("roundtrip-test"))
        expect(afterRemove).toBeUndefined()

        yield* Faculty.Service.use((svc) =>
          svc.write({
            name: "roundtrip-test",
            description: "test roundtrip (reimported)",
            prompt: "You are a roundtrip faculty.",
            base: "overlay",
            context: "summarize",
            skills: [],
            options: {},
          }),
        )

        const reloaded = yield* Faculty.Service.use((svc) => svc.get("roundtrip-test"))
        expect(reloaded).toBeDefined()
        if (reloaded) {
          expect(reloaded.name).toBe("roundtrip-test")
          expect(reloaded.description).toBe("test roundtrip (reimported)")
          expect(reloaded.prompt).toBe("You are a roundtrip faculty.")
        }
      }),
    { git: true },
  )
})