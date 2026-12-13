import fs from "fs/promises"
import path from "path"
import { describe, expect } from "bun:test"
import { Effect, Layer, Schema } from "effect"
import { Config } from "@polymath-ai/core/config"
import { ConfigPhaseagent } from "@polymath-ai/core/config/phaseagent"
import { ConfigV1 } from "@polymath-ai/core/v1/config/config"
import { ConfigMigrateV1 } from "@polymath-ai/core/v1/config/migrate"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Faculty } from "@polymath-ai/core/faculty"
import { FacultyDiscovery } from "@polymath-ai/core/faculty/discovery"
import { Global } from "@polymath-ai/core/global"
import { Location } from "@polymath-ai/core/location"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SkillV2 } from "@polymath-ai/core/skill"
import { ConfigSkillPlugin } from "@polymath-ai/core/config/plugin/skill"
import { location } from "./fixture/location"
import { tmpdir } from "./fixture/tmpdir"
import { testEffect } from "./lib/effect"

const it = testEffect(Layer.empty)
const temporary = Effect.acquireRelease(
  Effect.promise(() => tmpdir()),
  (tmp) => Effect.promise(() => tmp[Symbol.asyncDispose]()),
)

function buildLayer(directory: string, home: string, globalConfig: string) {
  return AppNodeBuilder.build(LayerNode.group([Config.node, Faculty.node, FacultyDiscovery.node, SkillV2.node]), [
    [Global.node, Global.layerWith({ home, config: globalConfig, cache: path.join(directory, ".cache") })],
    [Location.node, Layer.succeed(Location.Service, location({ directory: AbsolutePath.make(directory) }))],
  ])
}

describe("ConfigPhaseagent and PhaSeAgent core runtime", () => {
  it.live("discovers .phaseagent upward, stops at $HOME, and initializes project.json + .gitignore", () =>
    Effect.scoped(
      temporary.pipe(
        Effect.flatMap((tmp) =>
          Effect.promise(async () => {
            const home = path.join(tmp.path, "home")
            const project = path.join(home, "study")
            const nested = path.join(project, "01_analysis", "figures")
            await fs.mkdir(path.join(home, ".phaseagent"), { recursive: true })
            await fs.mkdir(nested, { recursive: true })

            // Outside any project below $HOME -> must NOT treat $HOME/.phaseagent as project root
            const outside = path.join(home, "other", "sub")
            await fs.mkdir(outside, { recursive: true })
            expect(await ConfigPhaseagent.findProjectRoot(outside, home)).toBeUndefined()

            // Initialize project
            const init1 = await ConfigPhaseagent.initProject(project, { name: "ALS-study" })
            expect(init1.created).toBe(true)
            expect(init1.project_id.startsWith("proj_")).toBe(true)
            expect(await ConfigPhaseagent.findProjectRoot(nested, home)).toBe(project)

            // Re-init preserves project_id and .gitignore entry is not duplicated
            const init2 = await ConfigPhaseagent.initProject(project)
            expect(init2.created).toBe(false)
            expect(init2.project_id).toBe(init1.project_id)

            const gitignore = await Bun.file(path.join(project, ".gitignore")).text()
            expect(gitignore.split("\n").filter((line) => line.trim() === ".phaseagent/traces/").length).toBe(1)
          }),
        ),
      ),
    ),
  )

  it.live("interpolates {env:VAR} from .env, resolves skill_dirs priority, merges incremental faculty, and invalidates caches", () =>
    Effect.scoped(
      temporary.pipe(
        Effect.flatMap((tmp) =>
          Effect.gen(function* () {
            const home = path.join(tmp.path, "home")
            const globalDir = path.join(tmp.path, "global")
            const repoSkills = path.join(tmp.path, "repo-skills")
            const globalSkills = path.join(tmp.path, "global-skills")
            const project = path.join(tmp.path, "project")
            const nested = path.join(project, "sub")

            yield* Effect.promise(async () => {
              await fs.mkdir(home, { recursive: true })
              await fs.mkdir(globalDir, { recursive: true })
              await fs.mkdir(path.join(repoSkills, "shared-skill"), { recursive: true })
              await fs.mkdir(path.join(globalSkills, "shared-skill"), { recursive: true })
              await fs.mkdir(path.join(project, ".phaseagent", "skills", "shared-skill"), { recursive: true })
              await fs.mkdir(nested, { recursive: true })

              await Bun.write(
                path.join(repoSkills, "shared-skill", "SKILL.md"),
                "---\nname: shared-skill\ndescription: from repo\n---\n# repo",
              )
              await Bun.write(
                path.join(globalSkills, "shared-skill", "SKILL.md"),
                "---\nname: shared-skill\ndescription: from global\n---\n# global",
              )
              await Bun.write(
                path.join(project, ".phaseagent", "skills", "shared-skill", "SKILL.md"),
                "---\nname: shared-skill\ndescription: from project\n---\n# project",
              )

              await Bun.write(
                path.join(globalDir, "polymath.jsonc"),
                JSON.stringify({
                  skill_dirs: [repoSkills, globalSkills],
                  faculty: {
                    researcher: {
                      description: "Base researcher",
                      skills: ["skill-a", "skill-b"],
                      environments: ["llps-cpu", "bio-core"],
                      mcp: {
                        srv: {
                          type: "remote",
                          url: "https://example.org/{env:TEST_INTERP_TOKEN}",
                        },
                      },
                    },
                  },
                }),
              )

              await Bun.write(path.join(project, ".env"), "TEST_INTERP_TOKEN=secret-from-dotenv\n")
              await ConfigPhaseagent.initProject(project)
              await Bun.write(
                path.join(project, ".phaseagent", "project.json"),
                JSON.stringify({
                  project_id: "proj_test123",
                  faculty_overrides: {
                    researcher: {
                      add_skills: ["shared-skill"],
                      remove_skills: ["skill-b"],
                      add_environments: ["proj-env"],
                      remove_environments: ["bio-core"],
                    },
                  },
                }),
              )
            })

            const runtimeLayer = buildLayer(nested, home, globalDir)
            yield* Effect.gen(function* () {
              const config = yield* Config.Service
              const facultyService = yield* Faculty.Service
              const skillService = yield* SkillV2.Service

              // Register ConfigSkillPlugin transform manually for this test
              const entries = yield* config.entries()
              const globalDoc = entries.find(
                (e): e is Config.Document => e.type === "document" && e.path?.startsWith(globalDir) === true,
              )
              expect(globalDoc?.info.faculty?.researcher.mcp?.srv).toMatchObject({
                type: "remote",
                url: "https://example.org/secret-from-dotenv",
              })

              const researcher = yield* facultyService.get("researcher")
              expect(researcher?.skills).toEqual(["skill-a", "shared-skill"])
              expect(researcher?.environments).toEqual(["llps-cpu", "proj-env"])

              // Populate skill sources in priority order (repo -> global -> project)
              yield* skillService.transform((draft) => {
                draft.source(SkillV2.DirectorySource.make({ type: "directory", path: AbsolutePath.make(repoSkills) }))
                draft.source(SkillV2.DirectorySource.make({ type: "directory", path: AbsolutePath.make(globalSkills) }))
                draft.source(
                  SkillV2.DirectorySource.make({
                    type: "directory",
                    path: AbsolutePath.make(path.join(project, ".phaseagent", "skills")),
                  }),
                )
              })
              const skills1 = yield* skillService.list()
              expect(skills1.find((s) => s.name === "shared-skill")?.description).toBe("from project")

              // Update project.json and SKILL.md, then invalidate caches for hot reload
              yield* Effect.promise(async () => {
                await Bun.write(
                  path.join(project, ".phaseagent", "project.json"),
                  JSON.stringify({
                    project_id: "proj_test123",
                    faculty_overrides: {
                      researcher: {
                        add_skills: ["skill-c"],
                      },
                    },
                  }),
                )
                await Bun.write(
                  path.join(project, ".phaseagent", "skills", "shared-skill", "SKILL.md"),
                  "---\nname: shared-skill\ndescription: updated project\n---\n# updated",
                )
              })

              yield* facultyService.invalidateCache()
              if (skillService.invalidateCache) yield* skillService.invalidateCache()

              const researcher2 = yield* facultyService.get("researcher")
              expect(researcher2?.skills).toEqual(["skill-a", "skill-b", "skill-c"])

              const skills2 = yield* skillService.list()
              expect(skills2.find((s) => s.name === "shared-skill")?.description).toBe("updated project")
            }).pipe(Effect.provide(runtimeLayer))
          }),
        ),
      ),
    ),
  )

  it.live("preserves skill_dirs and sandbox when migrating mixed V1/V2 config", () =>
    Effect.sync(() => {
      const mixed = {
        default_faculty: "research-coordinator",
        sandbox: "default",
        skill_dirs: ["../skills", "../skills/bioSkills"],
        faculties_dir: "faculties",
        environments_catalog: "../environments/catalog.json",
        libraries: ["../libraries/phasearticle.json"],
        mcp: {
          pubmed: { type: "local", command: ["npx", "-y", "pubmed"], enabled: true },
        },
        permission: {
          bash: "ask",
          websearch: "allow",
        },
      }
      expect(ConfigMigrateV1.isV1(mixed)).toBe(true)
      const decoded = Schema.decodeUnknownSync(ConfigV1.Info)(mixed)
      const migrated = ConfigMigrateV1.migrate(decoded)
      expect(migrated.skill_dirs).toEqual(["../skills", "../skills/bioSkills"])
      expect(migrated.sandbox).toBe("default")
      expect(migrated.faculties_dir).toBe("faculties")
      expect(migrated.environments_catalog).toBe("../environments/catalog.json")
      expect(migrated.libraries).toEqual(["../libraries/phasearticle.json"])
    }),
  )
})
