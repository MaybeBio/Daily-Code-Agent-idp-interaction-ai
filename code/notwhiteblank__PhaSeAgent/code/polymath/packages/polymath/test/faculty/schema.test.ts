import { describe, expect, test } from "bun:test"
import { Exit, Schema } from "effect"
import { Faculty } from "../../src/faculty"

const decode = Schema.decodeUnknownExit(Faculty.Info)

function expectFailure(input: unknown) {
  const result = decode(input)
  expect(Exit.isFailure(result)).toBe(true)
}

describe("faculty schema", () => {
  test("decodes a minimal faculty", () => {
    const result = decode({ name: "cell-annotation", options: {} })
    expect(Exit.isSuccess(result)).toBe(true)
    if (Exit.isSuccess(result)) {
      expect(result.value.name).toBe("cell-annotation")
    }
  })

  test("decodes a full faculty", () => {
    const result = decode({
      name: "cell-annotation",
      description: "CASSIA single cell annotation",
      prompt: "You are a single cell annotation expert.",
      base: "overlay",
      model: { providerID: "anthropic", modelID: "claude-sonnet-4-5" },
      instructions: ["docs/annotation.md"],
      skills: ["cassia-api"],
      mcp: { cellxgene: true },
      permission: [{ permission: "edit", pattern: "*.h5ad", action: "deny" }],
      workdir: { policy: "scratch" },
      context: "summarize",
      context_needs: "species, tissue, data file paths",
      exports: ["output/*.csv"],
      hidden: false,
      options: {},
    })
    expect(Exit.isSuccess(result)).toBe(true)
  })

  test("rejects invalid names", () => {
    expectFailure({ name: "Bad_Name", options: {} })
    expectFailure({ name: "UPPER", options: {} })
    expectFailure({ name: "-leading-hyphen", options: {} })
    expectFailure({ name: "", options: {} })
    expectFailure({ options: {} })
  })

  test("accepts valid name shapes", () => {
    for (const name of ["a", "cell-annotation", "v2", "0based"]) {
      expect(Exit.isSuccess(decode({ name, options: {} }))).toBe(true)
    }
  })

  test("rejects unknown base", () => {
    expectFailure({ name: "a", base: "append", options: {} })
  })

  test("rejects unknown context strategy", () => {
    expectFailure({ name: "a", context: "forget", options: {} })
  })

  test("rejects unknown workdir policy", () => {
    expectFailure({ name: "a", workdir: { policy: "elsewhere" }, options: {} })
  })

  test("rejects path workdir without policy", () => {
    expectFailure({ name: "a", workdir: { path: "/tmp/work" }, options: {} })
  })

  test("rejects non-boolean mcp reference values", () => {
    expectFailure({ name: "a", mcp: { server: "yes" }, options: {} })
  })

  test("accepts inline mcp definitions", () => {
    const local = decode({
      name: "a",
      mcp: { local: { type: "local", command: ["node", "server.js"] } },
      options: {},
    })
    expect(Exit.isSuccess(local)).toBe(true)
    const remote = decode({
      name: "a",
      mcp: { remote: { type: "remote", url: "https://example.com/mcp" } },
      options: {},
    })
    expect(Exit.isSuccess(remote)).toBe(true)
  })
})
