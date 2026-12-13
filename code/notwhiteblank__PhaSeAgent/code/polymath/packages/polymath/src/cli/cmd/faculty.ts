import { EOL } from "os"
import { Effect, Schema } from "effect"
import { cmd } from "./cmd"
import { effectCmd, fail } from "../effect-cmd"
import * as prompts from "@clack/prompts"
import { UI } from "../ui"
import { Global } from "@polymath-ai/core/global"
import path from "path"
import * as fs from "fs/promises"
import matter from "gray-matter"
import { Filesystem } from "@/util/filesystem"
import { applyEnvironments, environmentExtraction, findEnvironmentManifests } from "../import-environments"

const FacultyListCommand = effectCmd({
  command: "list",
  describe: "list all available faculties",
  handler: Effect.fn("Cli.faculty.list")(function* () {
    const { Faculty } = yield* Effect.promise(() => import("../../faculty"))
    const faculties = yield* Faculty.Service.use((svc) => svc.all())
    for (const faculty of faculties) {
      const description = faculty.description ? ` - ${faculty.description}` : ""
      process.stdout.write(`${faculty.name} (${faculty.context ?? "summarize"})${description}` + EOL)
    }
  }),
})

const FacultyShowCommand = effectCmd({
  command: "show <name>",
  describe: "show the resolved definition of a faculty",
  handler: Effect.fn("Cli.faculty.show")(function* (args: { name: string }) {
    const { Faculty } = yield* Effect.promise(() => import("../../faculty"))
    const faculty = yield* Faculty.Service.use((svc) => svc.get(args.name))
    if (!faculty) return yield* fail(`faculty "${args.name}" not found`)
    process.stdout.write(JSON.stringify(faculty, null, 2) + EOL)
    return undefined
  }),
})

const FacultyCreateCommand = effectCmd({
  command: "create",
  describe: "create a new faculty interactively using LLM",
  builder: (yargs) =>
    yargs
      .option("description", {
        type: "string",
        describe: "what the faculty should do",
      })
      .option("model", {
        type: "string",
        alias: ["m"],
        describe: "model to use in the format of provider/model",
      }),
  handler: Effect.fn("Cli.faculty.create")(function* (args) {
    const { InstanceRef } = yield* Effect.promise(() => import("@/effect/instance-ref"))
    const { Faculty } = yield* Effect.promise(() => import("../../faculty"))
    const { Provider } = yield* Effect.promise(() => import("@/provider/provider"))
    const maybeCtx = yield* InstanceRef
    if (!maybeCtx) return yield* Effect.die("InstanceRef not provided")
    const ctx = maybeCtx
    const facultySvc = yield* Faculty.Service
    const runLocalEffect = <A, E>(effect: Effect.Effect<A, E>) =>
      Effect.runPromise(effect.pipe(Effect.provideService(InstanceRef, ctx)))

    yield* Effect.promise(async () => {
      const cliDescription = args.description
      const isFullyNonInteractive = cliDescription !== undefined

      if (!isFullyNonInteractive) {
        UI.empty()
        prompts.intro("Create faculty")
      }

      const project = ctx.project
      let targetPath: string
      if (project.vcs === "git") {
        let scope: "global" | "project" = "project"
        if (!isFullyNonInteractive) {
          const scopeResult = await prompts.select({
            message: "Location",
            options: [
              { label: "Current project", value: "project" as const, hint: ctx.worktree },
              { label: "Global", value: "global" as const, hint: Global.Path.config },
            ],
          })
          if (prompts.isCancel(scopeResult)) throw new UI.CancelledError()
          scope = scopeResult
        }
        targetPath = path.join(scope === "global" ? Global.Path.config : path.join(ctx.worktree, ".polymath"), "faculty")
      } else {
        targetPath = path.join(ctx.directory, ".polymath", "faculty")
      }

      let description: string
      if (cliDescription) {
        description = cliDescription
      } else {
        const query = await prompts.text({
          message: "Description",
          placeholder: "What should this faculty do?",
          validate: (x: string | undefined) => (x && x.length > 0 ? undefined : "Required"),
        })
        if (prompts.isCancel(query)) throw new UI.CancelledError()
        description = query
      }

      const spinner = prompts.spinner()
      spinner.start("Generating faculty configuration...")
      const model = args.model ? Provider.parseModel(args.model) : undefined
      const generated = await runLocalEffect(facultySvc.generate({ description, model })).catch((error: Error) => {
        spinner.stop(`LLM failed to generate faculty: ${error.message}`, 1)
        if (isFullyNonInteractive) process.exit(1)
        throw new UI.CancelledError()
      })
      spinner.stop(`Faculty ${generated.name} generated`)

      const frontmatter: Record<string, unknown> = { description: generated.description }
      if (generated.base) frontmatter.base = generated.base
      if (generated.skills && generated.skills.length > 0) frontmatter.skills = generated.skills
      if (generated.mcp && Object.keys(generated.mcp).length > 0) frontmatter.mcp = generated.mcp
      if (generated.workdir_policy) frontmatter.workdir = { policy: generated.workdir_policy }
      if (generated.workdir_path) {
        frontmatter.workdir = { ...(frontmatter.workdir as object || {}), policy: "path", path: generated.workdir_path }
      }
      if (generated.context) frontmatter.context = generated.context
      if (generated.context_needs) frontmatter.context_needs = generated.context_needs
      if (generated.permissions && Object.keys(generated.permissions).length > 0) frontmatter.permission = generated.permissions
      if (generated.hidden) frontmatter.hidden = true

      const content = matter.stringify(generated.systemPrompt, frontmatter)
      const filePath = path.join(targetPath, `${generated.name}.md`)

      await fs.mkdir(targetPath, { recursive: true })

      if (await Filesystem.exists(filePath)) {
        if (isFullyNonInteractive) {
          console.error(`Error: Faculty file already exists: ${filePath}`)
          process.exit(1)
        }
        prompts.log.error(`Faculty file already exists: ${filePath}`)
        throw new UI.CancelledError()
      }

      await Filesystem.write(filePath, content)

      if (isFullyNonInteractive) {
        console.log(filePath)
      } else {
        prompts.log.success(`Faculty created: ${filePath}`)
        prompts.outro("Done")
      }
    })
  }),
})

const FacultyImportCommand = effectCmd({
  command: "import <path>",
  describe: "import a project or agent as a faculty",
  builder: (yargs) =>
    yargs
      .positional("path", {
        type: "string",
        describe: "path to the project directory or markdown file to import",
      })
      .option("yes", {
        type: "boolean",
        alias: ["y"],
        describe: "skip confirmation prompts",
      }),
  handler: Effect.fn("Cli.faculty.import")(function* (args) {
    const { InstanceRef } = yield* Effect.promise(() => import("@/effect/instance-ref"))
    const { Faculty } = yield* Effect.promise(() => import("../../faculty"))
    const { Provider } = yield* Effect.promise(() => import("@/provider/provider"))
    const maybeCtx = yield* InstanceRef
    if (!maybeCtx) return yield* Effect.die("InstanceRef not provided")
    const ctx = maybeCtx
    const facultySvc = yield* Faculty.Service
    const runLocalEffect = <A, E>(effect: Effect.Effect<A, E>) =>
      Effect.runPromise(effect.pipe(Effect.provideService(InstanceRef, ctx)))

    const importPath = path.resolve(args.path)
    const skipConfirm = args.yes ?? false

    yield* Effect.promise(async () => {
      UI.empty()
      prompts.intro("Import faculty")
      const stat = await fs.stat(importPath).catch(() => {
        console.error(`Error: path not found: ${importPath}`)
        process.exit(1)
      })

      // Phase 1: Reconnaissance
      const spinner = prompts.spinner()
      spinner.start("Analyzing source...")

      type Classification = "repo" | "agent-md" | "heuristic"
      let classification: Classification
      let evidenceFiles: { relPath: string; content: string }[] = []

      if (stat.isDirectory()) {
        const entries = await fs.readdir(importPath)
        const hasClaude = entries.some((e) => e === "CLAUDE.md" || e === "AGENTS.md")
        const hasReadme = entries.some((e) => /^README/i.test(e))
        classification = hasClaude || hasReadme ? "repo" : "heuristic"
      } else if (stat.isFile() && importPath.endsWith(".md")) {
        classification = "agent-md"
      } else {
        console.error("Error: unsupported path type. Provide a directory or .md file.")
        process.exit(1)
      }

      // Phase 2: Evidence packing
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

      const MAX_EVIDENCE_BYTES = 200_000

      if (classification === "agent-md") {
        const content = await fs.readFile(importPath, "utf-8")
        evidenceFiles = [{ relPath: path.basename(importPath), content }]
      } else if (classification === "repo") {
        const allFiles: string[] = []
        const collect = async (dir: string) => {
          const entries = await fs.readdir(dir, { withFileTypes: true })
          for (const entry of entries) {
            const fullPath = path.join(dir, entry.name)
            if (entry.isDirectory()) {
              if (!entry.name.startsWith(".") && entry.name !== "node_modules" && entry.name !== "__pycache__") {
                await collect(fullPath)
              }
            } else if (entry.isFile() && !entry.name.startsWith(".")) {
              allFiles.push(fullPath)
            }
          }
        }
        await collect(importPath)

        const sorted = allFiles
          .map((f) => ({ file: f, relPath: path.relative(importPath, f), priority: readPriority(path.basename(f)) }))
          .sort((a, b) => a.priority - b.priority)

        let totalBytes = 0
        for (const item of sorted) {
          if (totalBytes >= MAX_EVIDENCE_BYTES) break
          try {
            const content = await fs.readFile(item.file, "utf-8")
            const bytes = Buffer.byteLength(content, "utf-8")
            if (totalBytes + bytes > MAX_EVIDENCE_BYTES) {
              const available = MAX_EVIDENCE_BYTES - totalBytes
              const truncated = Buffer.from(content, "utf-8").subarray(0, available).toString("utf-8")
              evidenceFiles.push({ relPath: item.relPath, content: truncated + "\n[...truncated]" })
              totalBytes = MAX_EVIDENCE_BYTES
            } else {
              evidenceFiles.push({ relPath: item.relPath, content })
              totalBytes += bytes
            }
          } catch { /* skip */ }
        }
      } else {
        const entries = await fs.readdir(importPath)
        const textFiles = entries.filter((e) => {
          const ext = path.extname(e).toLowerCase()
          return [".md", ".txt", ".py", ".ts", ".js", ".json", ".yaml", ".yml", ".toml", ".cfg", ".ini"].includes(ext)
        })
        let totalBytes = 0
        for (const file of textFiles.slice(0, 10)) {
          if (totalBytes >= MAX_EVIDENCE_BYTES) break
          try {
            const content = await fs.readFile(path.join(importPath, file), "utf-8")
            const bytes = Buffer.byteLength(content, "utf-8")
            if (totalBytes + bytes > MAX_EVIDENCE_BYTES) {
              const available = MAX_EVIDENCE_BYTES - totalBytes
              const truncated = Buffer.from(content, "utf-8").subarray(0, available).toString("utf-8")
              evidenceFiles.push({ relPath: file, content: truncated + "\n[...truncated]" })
              totalBytes = MAX_EVIDENCE_BYTES
            } else {
              evidenceFiles.push({ relPath: file, content })
              totalBytes += bytes
            }
          } catch { /* skip */ }
        }
      }

      spinner.stop(`Analyzed ${classification} source (${evidenceFiles.length} files, ${evidenceFiles.reduce((s, f) => s + Buffer.byteLength(f.content, "utf-8"), 0)} bytes)`)

      const manifests = findEnvironmentManifests(evidenceFiles.map((f) => f.relPath))

      // Phase 3: LLM extraction
      const spinner2 = prompts.spinner()
      spinner2.start("Extracting faculty structure...")

      const evidenceStr = evidenceFiles
        .map((f) => `--- ${f.relPath} ---\n${f.content}`)
        .join("\n\n")

      const { generateObject } = await import("ai")

      const ImportedFaculty = Schema.Struct({
        name: Schema.String,
        description: Schema.String,
        systemPrompt: Schema.String,
        base: Schema.String,
        skills: Schema.optional(Schema.Array(Schema.String)),
        mcp: Schema.optional(Schema.Record(Schema.String, Schema.Unknown)),
        workdir_policy: Schema.optional(Schema.String),
        workdir_path: Schema.optional(Schema.String),
        context: Schema.optional(Schema.String),
        context_needs: Schema.optional(Schema.String),
        permissions: Schema.optional(Schema.Record(Schema.String, Schema.Unknown)),
        hidden: Schema.optional(Schema.Boolean),
        environments: Schema.optional(Schema.Array(Schema.String)),
        sourceFiles: Schema.optional(Schema.Array(Schema.String)),
        fieldSources: Schema.optional(Schema.Record(Schema.String, Schema.String)),
      })

      const extractionPrompt = `You are a faculty architect. Analyze the following source files from a project or agent and extract a faculty configuration that captures its domain expertise.

Source files:
${evidenceStr.slice(0, 100_000)}

Based on the source, produce a faculty configuration with:
- name: a short kebab-case identifier
- description: concise summary of what this faculty does
- systemPrompt: a detailed prompt that instructs an AI agent how to perform the domain task described in the source
- base: "overlay" or "replace"
- skills: relevant skill names (if any)
- mcp: relevant MCP servers (if any)
- workdir_policy: "scratch" for tools that generate files, "inherit" otherwise
- context: "summarize" (default)
- context_needs: what information the target faculty needs to know from the user
- permissions: any permission restrictions needed
- sourceFiles: list of source files that were most informative
- fieldSources: for each field, note which source file(s) provided the information

Mapping rules:
- README/CLAUDE.md/AGENTS.md → description, systemPrompt, context_needs
- Python/JS/TS source files → systemPrompt (tool usage, API patterns)
- __init__.py exports → skills (available tools/functions)
- model_settings.py → model preferences
- tools_function.py → systemPrompt (available API functions)
- markdown content → systemPrompt (domain knowledge)

${environmentExtraction(manifests)}
Return ONLY the JSON object, no other text, do not wrap in backticks.`

      let generated: any
      try {
        const { AppRuntime } = await import("@/effect/app-runtime")
        generated = await AppRuntime.runPromise(
          Effect.gen(function* () {
            const provider = yield* Provider.Service
            const defaultModel = yield* provider.defaultModel()
            const resolved = yield* provider.getModel(defaultModel.providerID, defaultModel.modelID)
            const language = yield* provider.getLanguage(resolved)
            return yield* Effect.promise(() =>
              generateObject({
                model: language,
                schema: Object.assign(
                  Schema.toStandardSchemaV1(ImportedFaculty),
                  Schema.toStandardJSONSchemaV1(ImportedFaculty),
                ),
                messages: [
                  { role: "system", content: "You are a faculty architect that extracts domain expertise from source code into faculty configurations." },
                  { role: "user", content: extractionPrompt },
                ],
                temperature: 0.3,
              }).then((r) => r.object),
            )
          }),
        )
      } catch (error: any) {
        spinner2.stop(`LLM extraction failed: ${error.message}`, 1)
        process.exit(1)
      }
      spinner2.stop(`Faculty ${generated.name} extracted`)

      // Phase 4: Confirmation and write
      console.log("\n" + "=".repeat(60))
      console.log("Generated Faculty Draft:")
      console.log("=".repeat(60))
      console.log(`Name:        ${generated.name}`)
      console.log(`Description: ${generated.description}`)
      console.log(`Base:        ${generated.base}`)
      console.log(`Context:     ${generated.context ?? "summarize"}`)
      console.log(`Workdir:     ${generated.workdir_policy ?? "inherit"}`)
      if (generated.context_needs) console.log(`Needs:       ${generated.context_needs}`)
      if (generated.skills?.length) console.log(`Skills:      ${generated.skills.join(", ")}`)
      if (generated.mcp && Object.keys(generated.mcp).length > 0) {
        console.log(`MCP:         ${Object.keys(generated.mcp).join(", ")}`)
      }
      if (generated.environments && Object.keys(generated.environments).length > 0) {
        console.log(`Environments: ${Object.keys(generated.environments).join(", ")}`)
      }
      if (generated.sourceFiles?.length) {
        console.log(`\nSource files used:`)
        for (const sf of generated.sourceFiles) console.log(`  - ${sf}`)
      }
      if (generated.fieldSources) {
        console.log(`\nField sources (field → file):`)
        for (const [field, file] of Object.entries(generated.fieldSources as Record<string, string>)) {
          console.log(`  ${field}: ${file}`)
        }
      }
      console.log("\n" + "-".repeat(60))
      console.log("System Prompt Preview:")
      console.log(generated.systemPrompt.slice(0, 500) + (generated.systemPrompt.length > 500 ? "\n..." : ""))
      console.log("=".repeat(60))

      if (!skipConfirm) {
        const confirm = await prompts.confirm({
          message: "Write this faculty?",
          initialValue: true,
        })
        if (prompts.isCancel(confirm) || !confirm) {
          prompts.log.warn("Import cancelled")
          prompts.outro("Done")
          return
        }
      }

      // Write faculty
      const frontmatter: Record<string, unknown> = { description: generated.description }
      if (generated.base) frontmatter.base = generated.base
      if (generated.skills?.length) frontmatter.skills = generated.skills
      if (generated.mcp && Object.keys(generated.mcp).length > 0) frontmatter.mcp = generated.mcp
      if (generated.workdir_policy) frontmatter.workdir = { policy: generated.workdir_policy }
      if (generated.workdir_path) {
        frontmatter.workdir = { ...(frontmatter.workdir as object || {}), policy: "path", path: generated.workdir_path }
      }
      if (generated.context) frontmatter.context = generated.context
      if (generated.context_needs) frontmatter.context_needs = generated.context_needs
      if (generated.permissions && Object.keys(generated.permissions).length > 0) frontmatter.permission = generated.permissions
      if (generated.hidden) frontmatter.hidden = true
      applyEnvironments(frontmatter, generated)

      const content = matter.stringify(generated.systemPrompt, frontmatter)
      const base = ctx.project.vcs ? ctx.worktree : ctx.directory
      const facultyDir = path.join(base, ".polymath", "faculty")
      const filePath = path.join(facultyDir, `${generated.name}.md`)

      await fs.mkdir(facultyDir, { recursive: true })

      if (await Filesystem.exists(filePath)) {
        prompts.log.warn(`Faculty file already exists, will overwrite: ${filePath}`)
      }

      await Filesystem.write(filePath, content)
      prompts.log.success(`Faculty written: ${filePath}`)

      // Phase 5: Post-write validation
      const spinner3 = prompts.spinner()
      spinner3.start("Validating...")
      try {
        const reloaded = await runLocalEffect(facultySvc.get(generated.name))
        if (!reloaded) {
          spinner3.stop("Validation failed: faculty not found after write", 1)
          process.exit(1)
        }
        spinner3.stop(`Faculty ${generated.name} validated and ready`)
        prompts.log.success(`Faculty "${generated.name}" is now available`)
        console.log(`\nNext steps:`)
        console.log(`  - Use: polymath run --faculty ${generated.name}`)
        console.log(`  - View: polymath faculty show ${generated.name}`)
        console.log(`  - Edit: ${filePath}`)
      } catch (err: any) {
        spinner3.stop(`Validation failed: ${err.message}`, 1)
        process.exit(1)
      }

      prompts.outro("Done")
    })
  }),
})

const FacultyExportCommand = effectCmd({
  command: "export <name>",
  describe: "export a faculty as a distributable directory package",
  builder: (yargs) =>
    yargs
      .positional("name", {
        type: "string",
        describe: "faculty name to export",
      })
      .option("out", {
        type: "string",
        describe: "output directory (default: <name>-faculty/ in current dir)",
      }),
  handler: Effect.fn("Cli.faculty.export")(function* (args) {
    const typ = args as { name: string; out?: string }
    const { Faculty } = yield* Effect.promise(() => import("../../faculty"))
    const faculty = yield* Faculty.Service.use((svc) => svc.get(typ.name))
    if (!faculty) return yield* fail(`faculty "${typ.name}" not found`)

    const outDir = path.resolve(typ.out ?? `${typ.name}-faculty`)
    yield* Effect.promise(() => fs.mkdir(outDir, { recursive: true }))

    // Write faculty.md
    const frontmatter: Record<string, unknown> = {}
    if (faculty.description !== undefined) frontmatter.description = faculty.description
    if (faculty.base !== undefined) frontmatter.base = faculty.base
    if (faculty.model) frontmatter.model = `${faculty.model.providerID}/${faculty.model.modelID}`
    if (faculty.instructions !== undefined) frontmatter.instructions = faculty.instructions
    if (faculty.skills !== undefined) frontmatter.skills = faculty.skills
    if (faculty.mcp !== undefined) frontmatter.mcp = faculty.mcp
    if (faculty.permission !== undefined) frontmatter.permission = faculty.permission
    if (faculty.workdir !== undefined) frontmatter.workdir = faculty.workdir
    if (faculty.context !== undefined) frontmatter.context = faculty.context
    if (faculty.context_needs !== undefined) frontmatter.context_needs = faculty.context_needs
    if (faculty.exports !== undefined) frontmatter.exports = faculty.exports
    if (faculty.hidden !== undefined) frontmatter.hidden = faculty.hidden

    const content = matter.stringify(faculty.prompt ?? "", frontmatter)
    yield* Effect.promise(() => fs.writeFile(path.join(outDir, "faculty.md"), content))

    // Copy skills if declared
    if (faculty.skills && faculty.skills.length > 0) {
      const { Skill } = yield* Effect.promise(() => import("../../skill"))
      const allSkills = yield* Skill.Service.use((svc) => svc.all())
      for (const skillName of faculty.skills) {
        const skill = allSkills.find((s) => s.name === skillName)
        if (!skill) {
          yield* Effect.logWarning("skill not found, skipping", { name: skillName })
          continue
        }
        const skillDir = path.join(outDir, "skills", skillName)
        yield* Effect.promise(() => fs.mkdir(skillDir, { recursive: true }))
        const mdContent = matter.stringify(skill.content, { name: skill.name, description: skill.description })
        yield* Effect.promise(() => fs.writeFile(path.join(skillDir, "SKILL.md"), mdContent))
      }
    }

    // Write README.md
    const readme = [
      `# ${faculty.name} Faculty`,
      "",
      faculty.description ?? "",
      "",
      "## Installation",
      "",
      `1. Copy the \`faculty.md\` file to your project's \`.polymath/faculty/\` directory, or run:`,
      `   \`polymath faculty import ${outDir}\``,
      "",
      faculty.skills && faculty.skills.length > 0
        ? `2. Copy the \`skills/\` directory to your project's \`.polymath/skills/\` directory (optional, if skills are needed).`
        : "",
      "",
      "## Fields",
      "",
      `- **base**: ${faculty.base ?? "overlay"}`,
      `- **context**: ${faculty.context ?? "summarize"}`,
      `- **workdir**: ${faculty.workdir?.policy ?? "inherit"}`,
      faculty.model ? `- **model**: ${faculty.model.providerID}/${faculty.model.modelID}` : "",
      faculty.skills && faculty.skills.length > 0 ? `- **skills**: ${faculty.skills.join(", ")}` : "",
      faculty.mcp ? `- **mcp**: ${Object.keys(faculty.mcp).join(", ")}` : "",
    ]
      .filter(Boolean)
      .join("\n")
    yield* Effect.promise(() => fs.writeFile(path.join(outDir, "README.md"), readme + EOL))

    process.stdout.write(`Exported faculty "${faculty.name}" to ${outDir}` + EOL)
  }),
})

const FacultyImportExportCommand = effectCmd({
  command: "import <path>",
  describe: "import a project, agent, or faculty export package as a faculty",
  builder: (yargs) =>
    yargs
      .positional("path", {
        type: "string",
        describe: "path to the project directory, markdown file, or faculty export package to import",
      })
      .option("yes", {
        type: "boolean",
        alias: ["y"],
        describe: "skip confirmation prompts",
      }),
  handler: Effect.fn("Cli.faculty.import.export")(function* (args) {
    const { InstanceRef } = yield* Effect.promise(() => import("@/effect/instance-ref"))
    const { Faculty } = yield* Effect.promise(() => import("../../faculty"))
    const { Provider } = yield* Effect.promise(() => import("@/provider/provider"))
    const maybeCtx = yield* InstanceRef
    if (!maybeCtx) return yield* Effect.die("InstanceRef not provided")
    const ctx = maybeCtx
    const facultySvc = yield* Faculty.Service
    const runLocalEffect = <A, E>(effect: Effect.Effect<A, E>) =>
      Effect.runPromise(effect.pipe(Effect.provideService(InstanceRef, ctx)))

    const importPath = path.resolve(args.path)
    const skipConfirm = args.yes ?? false

    yield* Effect.promise(async () => {
      UI.empty()
      prompts.intro("Import faculty")
      const stat = await fs.stat(importPath).catch(() => {
        console.error(`Error: path not found: ${importPath}`)
        process.exit(1)
      })

      // Phase 1: Reconnaissance
      const spinner = prompts.spinner()
      spinner.start("Analyzing source...")

      type Classification = "repo" | "agent-md" | "heuristic" | "faculty-export"
      let classification: Classification
      let evidenceFiles: { relPath: string; content: string }[] = []

      if (stat.isDirectory()) {
        const entries = await fs.readdir(importPath)
        const hasFacultyMd = entries.includes("faculty.md")
        const hasReadme = entries.some((e) => /^README/i.test(e))

        // Detect faculty export package: directory with faculty.md + README.md
        if (hasFacultyMd && hasReadme) {
          classification = "faculty-export"
        } else {
          const hasClaude = entries.some((e) => e === "CLAUDE.md" || e === "AGENTS.md")
          classification = hasClaude || hasReadme ? "repo" : "heuristic"
        }
      } else if (stat.isFile() && importPath.endsWith(".md")) {
        classification = "agent-md"
      } else {
        console.error("Error: unsupported path type. Provide a directory or .md file.")
        process.exit(1)
      }

      // Phase 2: Evidence packing (or direct copy for faculty-export)
      if (classification === "faculty-export") {
        spinner.stop(`Detected faculty export package`)

        // Read faculty.md directly
        const facultyMd = await fs.readFile(path.join(importPath, "faculty.md"), "utf-8")
        const parsed = matter(facultyMd)
        const frontmatter = parsed.data as Record<string, unknown>
        const name = frontmatter.name as string
        if (!name) {
          console.error("Error: faculty.md has no name in frontmatter")
          process.exit(1)
        }

        if (!skipConfirm) {
          console.log(`\nFaculty: ${name}`)
          if (frontmatter.description) console.log(`Description: ${frontmatter.description}`)
          console.log(`\nFaculty file: ${path.join(importPath, "faculty.md")}`)
          const confirm = await prompts.confirm({
            message: "Import this faculty?",
            initialValue: true,
          })
          if (prompts.isCancel(confirm) || !confirm) {
            prompts.log.warn("Import cancelled")
            prompts.outro("Done")
            return
          }
        }

        // Write faculty.md to .polymath/faculty/
        const base = ctx.project.vcs ? ctx.worktree : ctx.directory
        const facultyDir = path.join(base, ".polymath", "faculty")
        await fs.mkdir(facultyDir, { recursive: true })
        const filePath = path.join(facultyDir, `${name}.md`)
        await fs.writeFile(filePath, facultyMd)
        prompts.log.success(`Faculty written: ${filePath}`)

        // Copy skills if present
        const skillsDir = path.join(importPath, "skills")
        try {
          const skillEntries = await fs.readdir(skillsDir)
          const targetSkillsDir = path.join(base, ".polymath", "skills")
          for (const skillName of skillEntries) {
            const skillSrc = path.join(skillsDir, skillName, "SKILL.md")
            try {
              await fs.stat(skillSrc)
              const skillDest = path.join(targetSkillsDir, skillName, "SKILL.md")
              await fs.mkdir(path.dirname(skillDest), { recursive: true })
              await fs.copyFile(skillSrc, skillDest)
              prompts.log.success(`Skill copied: ${skillName}`)
            } catch { /* skip if no SKILL.md */ }
          }
        } catch { /* no skills directory */ }

        // Post-write validation
        const spinner3 = prompts.spinner()
        spinner3.start("Validating...")
        try {
          const reloaded = await runLocalEffect(facultySvc.get(name))
          if (!reloaded) {
            spinner3.stop("Validation failed: faculty not found after write", 1)
            process.exit(1)
          }
          spinner3.stop(`Faculty ${name} validated and ready`)
          prompts.log.success(`Faculty "${name}" is now available`)
          console.log(`\nNext steps:`)
          console.log(`  - Use: polymath run --faculty ${name}`)
          console.log(`  - View: polymath faculty show ${name}`)
          console.log(`  - Edit: ${filePath}`)
        } catch (err: any) {
          spinner3.stop(`Validation failed: ${err.message}`, 1)
          process.exit(1)
        }

        prompts.outro("Done")
        return
      }

      // Original import flow for non-export packages (unchanged below)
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

      const MAX_EVIDENCE_BYTES = 200_000

      if (classification === "agent-md") {
        const content = await fs.readFile(importPath, "utf-8")
        evidenceFiles = [{ relPath: path.basename(importPath), content }]
      } else if (classification === "repo") {
        const allFiles: string[] = []
        const collect = async (dir: string) => {
          const entries = await fs.readdir(dir, { withFileTypes: true })
          for (const entry of entries) {
            const fullPath = path.join(dir, entry.name)
            if (entry.isDirectory()) {
              if (!entry.name.startsWith(".") && entry.name !== "node_modules" && entry.name !== "__pycache__") {
                await collect(fullPath)
              }
            } else if (entry.isFile() && !entry.name.startsWith(".")) {
              allFiles.push(fullPath)
            }
          }
        }
        await collect(importPath)

        const sorted = allFiles
          .map((f) => ({ file: f, relPath: path.relative(importPath, f), priority: readPriority(path.basename(f)) }))
          .sort((a, b) => a.priority - b.priority)

        let totalBytes = 0
        for (const item of sorted) {
          if (totalBytes >= MAX_EVIDENCE_BYTES) break
          try {
            const content = await fs.readFile(item.file, "utf-8")
            const bytes = Buffer.byteLength(content, "utf-8")
            if (totalBytes + bytes > MAX_EVIDENCE_BYTES) {
              const available = MAX_EVIDENCE_BYTES - totalBytes
              const truncated = Buffer.from(content, "utf-8").subarray(0, available).toString("utf-8")
              evidenceFiles.push({ relPath: item.relPath, content: truncated + "\n[...truncated]" })
              totalBytes = MAX_EVIDENCE_BYTES
            } else {
              evidenceFiles.push({ relPath: item.relPath, content })
              totalBytes += bytes
            }
          } catch { /* skip */ }
        }
      } else {
        const entries = await fs.readdir(importPath)
        const textFiles = entries.filter((e) => {
          const ext = path.extname(e).toLowerCase()
          return [".md", ".txt", ".py", ".ts", ".js", ".json", ".yaml", ".yml", ".toml", ".cfg", ".ini"].includes(ext)
        })
        let totalBytes = 0
        for (const file of textFiles.slice(0, 10)) {
          if (totalBytes >= MAX_EVIDENCE_BYTES) break
          try {
            const content = await fs.readFile(path.join(importPath, file), "utf-8")
            const bytes = Buffer.byteLength(content, "utf-8")
            if (totalBytes + bytes > MAX_EVIDENCE_BYTES) {
              const available = MAX_EVIDENCE_BYTES - totalBytes
              const truncated = Buffer.from(content, "utf-8").subarray(0, available).toString("utf-8")
              evidenceFiles.push({ relPath: file, content: truncated + "\n[...truncated]" })
              totalBytes = MAX_EVIDENCE_BYTES
            } else {
              evidenceFiles.push({ relPath: file, content })
              totalBytes += bytes
            }
          } catch { /* skip */ }
        }
      }

      spinner.stop(`Analyzed ${classification} source (${evidenceFiles.length} files, ${evidenceFiles.reduce((s, f) => s + Buffer.byteLength(f.content, "utf-8"), 0)} bytes)`)

      const manifests = findEnvironmentManifests(evidenceFiles.map((f) => f.relPath))

      // Phase 3: LLM extraction
      const spinner2 = prompts.spinner()
      spinner2.start("Extracting faculty structure...")

      const evidenceStr = evidenceFiles
        .map((f) => `--- ${f.relPath} ---\n${f.content}`)
        .join("\n\n")

      const { generateObject } = await import("ai")

      const ImportedFaculty = Schema.Struct({
        name: Schema.String,
        description: Schema.String,
        systemPrompt: Schema.String,
        base: Schema.String,
        skills: Schema.optional(Schema.Array(Schema.String)),
        mcp: Schema.optional(Schema.Record(Schema.String, Schema.Unknown)),
        workdir_policy: Schema.optional(Schema.String),
        workdir_path: Schema.optional(Schema.String),
        context: Schema.optional(Schema.String),
        context_needs: Schema.optional(Schema.String),
        permissions: Schema.optional(Schema.Record(Schema.String, Schema.Unknown)),
        hidden: Schema.optional(Schema.Boolean),
        environments: Schema.optional(Schema.Array(Schema.String)),
        sourceFiles: Schema.optional(Schema.Array(Schema.String)),
        fieldSources: Schema.optional(Schema.Record(Schema.String, Schema.String)),
      })

      const extractionPrompt = `You are a faculty architect. Analyze the following source files from a project or agent and extract a faculty configuration that captures its domain expertise.

Source files:
${evidenceStr.slice(0, 100_000)}

Based on the source, produce a faculty configuration with:
- name: a short kebab-case identifier
- description: concise summary of what this faculty does
- systemPrompt: a detailed prompt that instructs an AI agent how to perform the domain task described in the source
- base: "overlay" or "replace"
- skills: relevant skill names (if any)
- mcp: relevant MCP servers (if any)
- workdir_policy: "scratch" for tools that generate files, "inherit" otherwise
- context: "summarize" (default)
- context_needs: what information the target faculty needs to know from the user
- permissions: any permission restrictions needed
- sourceFiles: list of source files that were most informative
- fieldSources: for each field, note which source file(s) provided the information

Mapping rules:
- README/CLAUDE.md/AGENTS.md → description, systemPrompt, context_needs
- Python/JS/TS source files → systemPrompt (tool usage, API patterns)
- __init__.py exports → skills (available tools/functions)
- model_settings.py → model preferences
- tools_function.py → systemPrompt (available API functions)
- markdown content → systemPrompt (domain knowledge)

${environmentExtraction(manifests)}
Return ONLY the JSON object, no other text, do not wrap in backticks.`

      let generated: any
      try {
        const { AppRuntime } = await import("@/effect/app-runtime")
        generated = await AppRuntime.runPromise(
          Effect.gen(function* () {
            const provider = yield* Provider.Service
            const defaultModel = yield* provider.defaultModel()
            const resolved = yield* provider.getModel(defaultModel.providerID, defaultModel.modelID)
            const language = yield* provider.getLanguage(resolved)
            return yield* Effect.promise(() =>
              generateObject({
                model: language,
                schema: Object.assign(
                  Schema.toStandardSchemaV1(ImportedFaculty),
                  Schema.toStandardJSONSchemaV1(ImportedFaculty),
                ),
                messages: [
                  { role: "system", content: "You are a faculty architect that extracts domain expertise from source code into faculty configurations." },
                  { role: "user", content: extractionPrompt },
                ],
                temperature: 0.3,
              }).then((r) => r.object),
            )
          }),
        )
      } catch (error: any) {
        spinner2.stop(`LLM extraction failed: ${error.message}`, 1)
        process.exit(1)
      }
      spinner2.stop(`Faculty ${generated.name} extracted`)

      // Phase 4: Confirmation and write
      console.log("\n" + "=".repeat(60))
      console.log("Generated Faculty Draft:")
      console.log("=".repeat(60))
      console.log(`Name:        ${generated.name}`)
      console.log(`Description: ${generated.description}`)
      console.log(`Base:        ${generated.base}`)
      console.log(`Context:     ${generated.context ?? "summarize"}`)
      console.log(`Workdir:     ${generated.workdir_policy ?? "inherit"}`)
      if (generated.context_needs) console.log(`Needs:       ${generated.context_needs}`)
      if (generated.skills?.length) console.log(`Skills:      ${generated.skills.join(", ")}`)
      if (generated.mcp && Object.keys(generated.mcp).length > 0) {
        console.log(`MCP:         ${Object.keys(generated.mcp).join(", ")}`)
      }
      if (generated.environments && Object.keys(generated.environments).length > 0) {
        console.log(`Environments: ${Object.keys(generated.environments).join(", ")}`)
      }
      if (generated.sourceFiles?.length) {
        console.log(`\nSource files used:`)
        for (const sf of generated.sourceFiles) console.log(`  - ${sf}`)
      }
      if (generated.fieldSources) {
        console.log(`\nField sources (field → file):`)
        for (const [field, file] of Object.entries(generated.fieldSources as Record<string, string>)) {
          console.log(`  ${field}: ${file}`)
        }
      }
      console.log("\n" + "-".repeat(60))
      console.log("System Prompt Preview:")
      console.log(generated.systemPrompt.slice(0, 500) + (generated.systemPrompt.length > 500 ? "\n..." : ""))
      console.log("=".repeat(60))

      if (!skipConfirm) {
        const confirm = await prompts.confirm({
          message: "Write this faculty?",
          initialValue: true,
        })
        if (prompts.isCancel(confirm) || !confirm) {
          prompts.log.warn("Import cancelled")
          prompts.outro("Done")
          return
        }
      }

      // Write faculty
      const frontmatter: Record<string, unknown> = { description: generated.description }
      if (generated.base) frontmatter.base = generated.base
      if (generated.skills?.length) frontmatter.skills = generated.skills
      if (generated.mcp && Object.keys(generated.mcp).length > 0) frontmatter.mcp = generated.mcp
      if (generated.workdir_policy) frontmatter.workdir = { policy: generated.workdir_policy }
      if (generated.workdir_path) {
        frontmatter.workdir = { ...(frontmatter.workdir as object || {}), policy: "path", path: generated.workdir_path }
      }
      if (generated.context) frontmatter.context = generated.context
      if (generated.context_needs) frontmatter.context_needs = generated.context_needs
      if (generated.permissions && Object.keys(generated.permissions).length > 0) frontmatter.permission = generated.permissions
      if (generated.hidden) frontmatter.hidden = true
      applyEnvironments(frontmatter, generated)

      const content = matter.stringify(generated.systemPrompt, frontmatter)
      const base = ctx.project.vcs ? ctx.worktree : ctx.directory
      const facultyDir = path.join(base, ".polymath", "faculty")
      const filePath = path.join(facultyDir, `${generated.name}.md`)

      await fs.mkdir(facultyDir, { recursive: true })

      if (await Filesystem.exists(filePath)) {
        prompts.log.warn(`Faculty file already exists, will overwrite: ${filePath}`)
      }

      await Filesystem.write(filePath, content)
      prompts.log.success(`Faculty written: ${filePath}`)

      // Phase 5: Post-write validation
      const spinner3 = prompts.spinner()
      spinner3.start("Validating...")
      try {
        const reloaded = await runLocalEffect(facultySvc.get(generated.name))
        if (!reloaded) {
          spinner3.stop("Validation failed: faculty not found after write", 1)
          process.exit(1)
        }
        spinner3.stop(`Faculty ${generated.name} validated and ready`)
        prompts.log.success(`Faculty "${generated.name}" is now available`)
        console.log(`\nNext steps:`)
        console.log(`  - Use: polymath run --faculty ${generated.name}`)
        console.log(`  - View: polymath faculty show ${generated.name}`)
        console.log(`  - Edit: ${filePath}`)
      } catch (err: any) {
        spinner3.stop(`Validation failed: ${err.message}`, 1)
        process.exit(1)
      }

      prompts.outro("Done")
    })
  }),
})

const FacultyRemoveCommand = effectCmd({
  command: "remove <name>",
  describe: "remove a faculty definition",
  builder: (yargs) =>
    yargs
      .positional("name", {
        type: "string",
        describe: "faculty name",
      })
      .option("yes", {
        type: "boolean",
        alias: ["y"],
        describe: "skip confirmation prompts",
      }),
  handler: Effect.fn("Cli.faculty.remove")(function* (args) {
    const { Faculty } = yield* Effect.promise(() => import("../../faculty"))
    const faculty = yield* Faculty.Service.use((svc) => svc.get(args.name))
    if (!faculty) return yield* fail(`faculty "${args.name}" not found`)
    yield* Faculty.Service.use((svc) => svc.remove(args.name))
    process.stdout.write(`Removed faculty ${args.name}` + EOL)
    return undefined
  }),
})

export const FacultyCommand = cmd({
  command: "faculty",
  describe: "manage faculties",
  builder: (yargs) =>
    yargs
      .command(FacultyListCommand)
      .command(FacultyShowCommand)
      .command(FacultyCreateCommand)
      .command(FacultyExportCommand)
      .command(FacultyImportExportCommand)
      .command(FacultyRemoveCommand)
      .demandCommand(),
  async handler() {},
})