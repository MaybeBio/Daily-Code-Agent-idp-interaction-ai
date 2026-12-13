import { describe, expect, test } from "bun:test"
import fs from "fs/promises"
import path from "path"
import {
  applyEnvironments,
  environmentExtraction,
  findEnvironmentManifests,
  MANIFEST_NAMES,
} from "../../src/cli/import-environments"

describe("faculty import environment reconnaissance", () => {
  test("recognizes every supported manifest name", () => {
    const files = [
      "pixi.toml",
      "environment.yml",
      "environment.yaml",
      "conda.yml",
      "renv.lock",
      "requirements.txt",
      "pyproject.toml",
      "uv.lock",
    ]
    expect(findEnvironmentManifests(files).sort()).toEqual([...files].sort())
    expect(MANIFEST_NAMES).toContain("pixi.toml")
    expect(MANIFEST_NAMES).toContain("environment.yml")
    expect(MANIFEST_NAMES).toContain("renv.lock")
    expect(MANIFEST_NAMES).toContain("requirements.txt")
    expect(MANIFEST_NAMES).toContain("pyproject.toml")
    expect(MANIFEST_NAMES).toContain("uv.lock")
  })

  test("detects manifests nested in subdirectories by basename", () => {
    const files = [
      "README.md",
      "CASSIA_python/pyproject.toml",
      "packages/api/uv.lock",
      "envs/conda.yml",
      "not-a-manifest.txt",
    ]
    expect(findEnvironmentManifests(files).sort()).toEqual([
      "CASSIA_python/pyproject.toml",
      "envs/conda.yml",
      "packages/api/uv.lock",
    ])
  })

  test("ignores files that are not environment manifests", () => {
    const files = ["package.json", "build.gradle", "go.mod", "Cargo.toml", "CLAUDE.md", "foo.toml"]
    expect(findEnvironmentManifests(files)).toEqual([])
  })

  test("empty evidence set yields no manifests", () => {
    expect(findEnvironmentManifests([])).toEqual([])
  })

  test("extraction prompt block is empty without manifests and names files when present", () => {
    expect(environmentExtraction([])).toBe("")
    const block = environmentExtraction(["CASSIA_python/pyproject.toml", "renv.lock"])
    expect(block).toContain("CASSIA_python/pyproject.toml")
    expect(block).toContain("renv.lock")
    expect(block).toContain("pyproject.toml -> \"uv\"")
    expect(block).toContain("renv.lock -> \"renv\"")
    expect(block).toContain("environments")
  })

  test("applyEnvironments writes environments and primary to frontmatter", () => {
    const frontmatter: Record<string, unknown> = { description: "x" }
    applyEnvironments(frontmatter, { environments: { py: { manifest: "pixi.toml" } }, primary: "py" })
    expect(frontmatter.environments).toEqual({ py: { manifest: "pixi.toml" } })
    expect(frontmatter.primary).toBe("py")
  })

  test("applyEnvironments defaults primary to the first declared environment", () => {
    const frontmatter: Record<string, unknown> = {}
    applyEnvironments(frontmatter, { environments: { a: {}, b: {} } })
    expect(frontmatter.primary).toBe("a")
  })

  test("applyEnvironments no-ops without environments", () => {
    const frontmatter: Record<string, unknown> = { description: "x" }
    applyEnvironments(frontmatter, {})
    expect(frontmatter.environments).toBeUndefined()
    expect(frontmatter.primary).toBeUndefined()
  })
})

describe("faculty import recon on scholar-rag-mcp (read-only reference)", () => {
  const scholarDir = path.resolve(import.meta.dir, "../../../../../scholar-rag-mcp")

  async function listTree(root: string, dir = root): Promise<string[]> {
    const entries = await fs.readdir(dir, { withFileTypes: true })
    const result: string[] = []
    for (const entry of entries) {
      if (entry.name === "node_modules" || entry.name === ".git" || entry.name.startsWith(".")) continue
      const full = path.join(dir, entry.name)
      if (entry.isDirectory()) {
        result.push(...(await listTree(root, full)))
      } else {
        result.push(path.relative(root, full))
      }
    }
    return result
  }

  const hasScholar = async () => {
    try {
      await fs.stat(scholarDir)
      return true
    } catch {
      return false
    }
  }

  test("detects the project pixi.toml", async () => {
    if (!(await hasScholar())) return
    const relPaths = await listTree(scholarDir)
    expect(findEnvironmentManifests(relPaths)).toContain("pixi.toml")
  })
})