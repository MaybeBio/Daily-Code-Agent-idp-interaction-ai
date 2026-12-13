import { afterEach, describe, expect } from "bun:test"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Cause, Effect, Exit } from "effect"
import path from "path"
import { disposeAllInstances, provideInstance, TestInstance } from "../fixture/fixture"
import { testEffect } from "../lib/effect"
import { Faculty } from "../../src/faculty"

const it = testEffect(LayerNode.compile(Faculty.node))

const load = Faculty.Service.use((svc) => svc.all())
const get = (name: string) => Faculty.Service.use((svc) => svc.get(name))
const defaultFaculty = Faculty.Service.use((svc) => svc.default())

const write = (file: string, text: string) => Effect.promise(() => Bun.write(file, text))

const withConfigDir = Effect.fn("FacultyTest.withConfigDir")(function* <A, E, R>(
  dir: string,
  self: Effect.Effect<A, E, R>,
) {
  const prev = process.env.POLYMATH_CONFIG_DIR
  process.env.POLYMATH_CONFIG_DIR = dir
  return yield* self.pipe(
    Effect.ensuring(
      Effect.sync(() => {
        if (prev === undefined) delete process.env.POLYMATH_CONFIG_DIR
        else process.env.POLYMATH_CONFIG_DIR = prev
      }),
    ),
  )
})

afterEach(async () => {
  await disposeAllInstances()
})

describe("faculty discovery and merge", () => {
  it.instance(
    "loads faculty from project polymath.json",
    () =>
      Effect.gen(function* () {
        const faculty = yield* get("reviewer")
        expect(faculty?.description).toBe("Review specialist")
        expect(faculty?.context).toBe("summarize")
        expect(faculty?.base).toBe("overlay")
        expect(faculty?.workdir).toEqual({ policy: "inherit" })
      }),
    {
      config: {
        faculty: {
          reviewer: { description: "Review specialist" },
        },
      },
    },
  )

  it.instance(
    "loads faculty markdown with frontmatter and prompt body",
    () =>
      Effect.gen(function* () {
        const faculty = yield* get("cell-annotation")
        expect(faculty?.description).toBe("CASSIA single cell annotation")
        expect(faculty?.prompt).toBe("You are a single cell annotation expert.")
        expect(faculty?.base).toBe("replace")
        expect(String(faculty?.model?.providerID)).toBe("anthropic")
        expect(String(faculty?.model?.modelID)).toBe("claude-sonnet-4-5")
        expect(faculty?.skills).toEqual(["cassia-api"])
        expect(faculty?.mcp).toEqual({ cellxgene: true })
        expect(faculty?.context).toBe("isolate")
        expect(faculty?.workdir).toEqual({ policy: "scratch" })
        expect(faculty?.permission).toEqual([{ permission: "edit", pattern: "*.h5ad", action: "deny" }])
      }),
    {
      git: true,
      init: (dir) =>
        write(
          path.join(dir, ".polymath", "faculty", "cell-annotation.md"),
          `---
description: CASSIA single cell annotation
base: replace
model: anthropic/claude-sonnet-4-5
skills: [cassia-api]
mcp:
  cellxgene: true
permission:
  edit: { "*.h5ad": deny }
workdir: { policy: scratch }
context: isolate
---
You are a single cell annotation expert.`,
        ),
    },
  )

  it.instance(
    "markdown wins over json in the same config directory",
    () =>
      Effect.gen(function* () {
        const faculty = yield* get("reviewer")
        expect(faculty?.description).toBe("from markdown")
        expect(faculty?.prompt).toBe("Markdown prompt.")
      }),
    {
      git: true,
      config: {
        faculty: {
          reviewer: { description: "from project json" },
        },
      },
      init: (dir) =>
        Effect.gen(function* () {
          yield* write(
            path.join(dir, ".polymath", "polymath.json"),
            JSON.stringify({ faculty: { reviewer: { description: "from dir json" } } }),
          )
          yield* write(
            path.join(dir, ".polymath", "faculty", "reviewer.md"),
            `---
description: from markdown
---
Markdown prompt.`,
          )
        }),
    },
  )

  it.instance(
    "later config directory wins over earlier directory",
    () =>
      Effect.gen(function* () {
        const test = yield* TestInstance
        const override = yield* withConfigDir(path.join(test.directory, "override-config"), get("reviewer"))
        expect(override?.description).toBe("from override dir")
        expect(override?.prompt).toBe("Override prompt.")
      }),
    {
      git: true,
      init: (dir) =>
        Effect.gen(function* () {
          yield* write(
            path.join(dir, ".polymath", "faculty", "reviewer.md"),
            `---
description: from project
---
Project prompt.`,
          )
          yield* write(
            path.join(dir, "override-config", "faculty", "reviewer.md"),
            `---
description: from override dir
---
Override prompt.`,
          )
        }),
    },
  )

  it.instance(
    "closer project polymath.json wins over parent",
    () =>
      Effect.gen(function* () {
        const test = yield* TestInstance
        const sub = path.join(test.directory, "sub")
        const faculty = yield* get("reviewer").pipe(provideInstance(sub))
        expect(faculty?.description).toBe("from sub")
      }),
    {
      git: true,
      config: {
        faculty: { reviewer: { description: "from root" } },
      },
      init: (dir) =>
        Effect.gen(function* () {
          const sub = path.join(dir, "sub")
          yield* Effect.promise(() => import("fs/promises").then((fs) => fs.mkdir(sub, { recursive: true })))
          yield* write(
            path.join(sub, "polymath.json"),
            JSON.stringify({ faculty: { reviewer: { description: "from sub" } } }),
          )
        }),
    },
  )

  it.instance(
    "field-level merge combines json sources",
    () =>
      Effect.gen(function* () {
        const faculty = yield* get("reviewer")
        expect(faculty?.description).toBe("from dir json")
        expect(faculty?.context).toBe("carry")
      }),
    {
      git: true,
      config: {
        faculty: {
          reviewer: { description: "from project json", context: "carry" },
        },
      },
      init: (dir) =>
        write(
          path.join(dir, ".polymath", "polymath.json"),
          JSON.stringify({ faculty: { reviewer: { description: "from dir json" } } }),
        ),
    },
  )

  it.instance(
    "disable removes a faculty",
    () =>
      Effect.gen(function* () {
        const faculty = yield* get("reviewer")
        expect(faculty).toBeUndefined()
      }),
    {
      config: {
        faculty: {
          reviewer: { description: "Review specialist", disable: true },
        },
      },
    },
  )

  it.instance(
    "rejects faculty with invalid name and keeps the rest",
    () =>
      Effect.gen(function* () {
        const faculties = yield* load
        expect(faculties.map((f) => f.name)).toEqual(["good"])
      }),
    {
      git: true,
      init: (dir) =>
        Effect.gen(function* () {
          yield* write(
            path.join(dir, ".polymath", "faculty", "Bad_Name.md"),
            `---
description: invalid name
---
Body.`,
          )
          yield* write(
            path.join(dir, ".polymath", "faculty", "good.md"),
            `---
description: valid faculty
---
Body.`,
          )
        }),
    },
  )

  it.instance(
    "all() sorts faculties by name",
    () =>
      Effect.gen(function* () {
        const faculties = yield* load
        expect(faculties.map((f) => f.name)).toEqual(["alpha", "zebra"])
      }),
    {
      config: {
        faculty: {
          zebra: { description: "Zebra" },
          alpha: { description: "Alpha" },
        },
      },
    },
  )

  it.instance(
    "default() returns undefined without default_faculty",
    () =>
      Effect.gen(function* () {
        const faculty = yield* defaultFaculty
        expect(faculty).toBeUndefined()
      }),
    {
      config: {
        faculty: { reviewer: { description: "Review specialist" } },
      },
    },
  )

  it.instance(
    "default() resolves default_faculty",
    () =>
      Effect.gen(function* () {
        const faculty = yield* defaultFaculty
        expect(faculty?.name).toBe("reviewer")
      }),
    {
      config: {
        default_faculty: "reviewer",
        faculty: { reviewer: { description: "Review specialist" } },
      },
    },
  )

  it.instance(
    "default() fails when default_faculty is missing",
    () =>
      Effect.gen(function* () {
        const exit = yield* defaultFaculty.pipe(Effect.exit)
        expect(Exit.isFailure(exit)).toBe(true)
        if (Exit.isFailure(exit)) expect(Cause.pretty(exit.cause)).toContain('default faculty "ghost" not found')
      }),
    {
      config: {
        default_faculty: "ghost",
        faculty: { reviewer: { description: "Review specialist" } },
      },
    },
  )

  it.instance(
    "default() fails when default_faculty is hidden",
    () =>
      Effect.gen(function* () {
        const exit = yield* defaultFaculty.pipe(Effect.exit)
        expect(Exit.isFailure(exit)).toBe(true)
        if (Exit.isFailure(exit)) expect(Cause.pretty(exit.cause)).toContain('default faculty "reviewer" is hidden')
      }),
    {
      config: {
        default_faculty: "reviewer",
        faculty: { reviewer: { description: "Review specialist", hidden: true } },
      },
    },
  )
})
