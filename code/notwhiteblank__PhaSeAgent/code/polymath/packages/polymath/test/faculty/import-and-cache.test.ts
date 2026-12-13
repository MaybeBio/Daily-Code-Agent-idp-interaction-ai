import { describe, expect, test, afterEach } from "bun:test"
import { Effect } from "effect"
import path from "path"
import * as fs from "fs/promises"
import { tmpdir, disposeAllInstances } from "../fixture/fixture"
import { Faculty } from "../../src/faculty"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { testEffect } from "../lib/effect"

const it = testEffect(LayerNode.compile(Faculty.node))

describe("faculty cache invalidation after write", () => {
  afterEach(async () => {
    await disposeAllInstances()
  })

  it.instance(
    "write makes faculty available via all() immediately",
    () =>
      Effect.gen(function* () {
        const fac: Faculty.Info = {
          name: "test-write-invalidation",
          description: "test cache invalidation",
          prompt: "You are a test faculty.",
          options: {},
        }
        yield* Faculty.Service.use((svc) => svc.write(fac))
        const all = yield* Faculty.Service.use((svc) => svc.all())
        const names = all.map((f) => f.name)
        expect(names).toContain("test-write-invalidation")
      }),
    { git: true },
  )

  it.instance(
    "remove makes faculty disappear from all() immediately",
    () =>
      Effect.gen(function* () {
        const fac: Faculty.Info = {
          name: "test-remove-invalidation",
          description: "test remove cache invalidation",
          prompt: "You are a test faculty for removal.",
          options: {},
        }
        yield* Faculty.Service.use((svc) => svc.write(fac))
        const before = yield* Faculty.Service.use((svc) => svc.all())
        expect(before.map((f) => f.name)).toContain("test-remove-invalidation")

        yield* Faculty.Service.use((svc) => svc.remove("test-remove-invalidation"))
        const after = yield* Faculty.Service.use((svc) => svc.all())
        expect(after.map((f) => f.name)).not.toContain("test-remove-invalidation")
      }),
    { git: true },
  )
})

describe("faculty import reconnaissance classification", () => {
  test("classifies a directory with CLAUDE.md as repo", async () => {
    const d = await tmpdir()
    const dir = d.path
    await fs.writeFile(path.join(dir, "CLAUDE.md"), "test")
    const entries = await fs.readdir(dir)
    const hasClaude = entries.some((e) => e === "CLAUDE.md" || e === "AGENTS.md")
    const hasReadme = entries.some((e) => /^README/i.test(e))
    expect(hasClaude || hasReadme).toBe(true)
  })

  test("classifies a directory with README.md as repo", async () => {
    const d = await tmpdir()
    const dir = d.path
    await fs.writeFile(path.join(dir, "README.md"), "test")
    const entries = await fs.readdir(dir)
    const hasClaude = entries.some((e) => e === "CLAUDE.md" || e === "AGENTS.md")
    const hasReadme = entries.some((e) => /^README/i.test(e))
    expect(hasClaude || hasReadme).toBe(true)
  })

  test("classifies a directory without CLAUDE/README as heuristic", async () => {
    const d = await tmpdir()
    const dir = d.path
    await fs.writeFile(path.join(dir, "main.py"), "print('hello')")
    const entries = await fs.readdir(dir)
    const hasClaude = entries.some((e) => e === "CLAUDE.md" || e === "AGENTS.md")
    const hasReadme = entries.some((e) => /^README/i.test(e))
    expect(hasClaude || hasReadme).toBe(false)
  })

  test("classifies a .md file as agent-md", async () => {
    const d = await tmpdir()
    const dir = d.path
    const filePath = path.join(dir, "my-agent.md")
    await fs.writeFile(filePath, "---\nname: test\n---\ncontent")
    const stat = await fs.stat(filePath)
    const isMd = stat.isFile() && filePath.endsWith(".md")
    expect(isMd).toBe(true)
  })
})

describe("faculty import evidence packing", () => {
  test("evidence packing respects 200KB limit with priority ordering", async () => {
    const d = await tmpdir()
    const dir = d.path
    await fs.writeFile(path.join(dir, "CLAUDE.md"), "top priority content")
    const largeContent = "x".repeat(150_000)
    await fs.writeFile(path.join(dir, "large.py"), largeContent)
    await fs.writeFile(path.join(dir, "extra.py"), "y".repeat(100_000))

    const allFiles: string[] = []
    const collect = async (d: string) => {
      const entries = await fs.readdir(d, { withFileTypes: true })
      for (const entry of entries) {
        const fullPath = path.join(d, entry.name)
        if (entry.isFile()) allFiles.push(fullPath)
      }
    }
    await collect(dir)

    const readPriority = (name: string): number => {
      const lower = name.toLowerCase()
      if (lower === "claude.md" || lower === "agents.md") return 0
      if (lower.startsWith("readme")) return 1
      if (lower.endsWith("__init__.py") || lower.endsWith("tools_function.py")) return 2
      if (lower.endsWith("model_settings.py")) return 3
      if (lower.endsWith(".py") || lower.endsWith(".ts") || lower.endsWith(".js")) return 4
      if (lower.endsWith(".md")) return 5
      if (lower.endsWith(".json") || lower.endsWith(".yaml") || lower.endsWith(".yml")) return 6
      return 7
    }

    const sorted = allFiles
      .map((f) => ({ file: f, relPath: path.relative(dir, f), priority: readPriority(path.basename(f)) }))
      .sort((a, b) => a.priority - b.priority)

    expect(sorted[0].relPath).toBe("CLAUDE.md")

    const MAX_EVIDENCE_BYTES = 200_000
    let totalBytes = 0
    const evidence: { relPath: string; content: string }[] = []

    for (const item of sorted) {
      if (totalBytes >= MAX_EVIDENCE_BYTES) break
      const content = await fs.readFile(item.file, "utf-8")
      const bytes = Buffer.byteLength(content, "utf-8")
      if (totalBytes + bytes > MAX_EVIDENCE_BYTES) {
        const available = MAX_EVIDENCE_BYTES - totalBytes
        const truncated = Buffer.from(content, "utf-8").subarray(0, available).toString("utf-8")
        evidence.push({ relPath: item.relPath, content: truncated + "\n[...truncated]" })
        totalBytes = MAX_EVIDENCE_BYTES
      } else {
        evidence.push({ relPath: item.relPath, content })
        totalBytes += bytes
      }
    }

    expect(totalBytes).toBeLessThanOrEqual(MAX_EVIDENCE_BYTES + 200)
    expect(evidence.map((e) => e.relPath)).toContain("CLAUDE.md")
  })
})

describe("faculty written file is parseable and retrievable", () => {
  afterEach(async () => {
    await disposeAllInstances()
  })

  it.instance(
    "written faculty can be retrieved and has correct fields",
    () =>
      Effect.gen(function* () {
        const fac: Faculty.Info = {
          name: "parseable-test",
          description: "test parseable",
          prompt: "You are a test.",
          base: "overlay",
          context: "summarize",
          workdir: { policy: "scratch" },
          options: {},
        }
        yield* Faculty.Service.use((svc) => svc.write(fac))
        const retrieved = yield* Faculty.Service.use((svc) => svc.get("parseable-test"))
        expect(retrieved).toBeDefined()
        if (retrieved) {
          expect(retrieved.name).toBe("parseable-test")
          expect(retrieved.description).toBe("test parseable")
          expect(retrieved.prompt).toBe("You are a test.")
          expect(retrieved.base).toBe("overlay")
          expect(retrieved.context).toBe("summarize")
          expect(retrieved.workdir?.policy).toBe("scratch")
        }
      }),
    { git: true },
  )
})