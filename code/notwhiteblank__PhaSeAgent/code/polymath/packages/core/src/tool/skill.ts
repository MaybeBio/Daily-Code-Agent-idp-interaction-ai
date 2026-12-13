export * as SkillTool from "./skill"

import path from "path"
import { ToolFailure } from "@polymath-ai/llm"
import { Effect, Layer, Schema } from "effect"
import { makeLocationNode } from "../effect/app-node"
import { FSUtil } from "../fs-util"
import { SkillV2 } from "../skill"
import { PermissionV2 } from "../permission"
import { ToolRegistry } from "./registry"
import { Tool } from "./tool"
import { Tools } from "./tools"

export const name = "skill"
const FILE_LIMIT = 10
const REFERENCE_LIMIT = 50

export const Input = Schema.Struct({
  name: Schema.String.annotate({ description: "The name of the skill from the available skills list" }),
  resource: Schema.String.pipe(Schema.optional).annotate({
    description:
      "Optional relative Markdown resource within this skill package, such as references/method.md. Reads documentation only; does not execute scripts or grant directory access.",
  }),
})

export const Output = Schema.Struct({
  name: Schema.String,
  directory: Schema.String,
  output: Schema.String,
})

export const description = [
  "Load a specialized skill when the task at hand matches one of the available skills in the system context.",
  "",
  "Use this tool to inject the skill's instructions and resources into the current conversation. The output may contain detailed workflow guidance as well as references to scripts, files, etc. in the same directory as the skill.",
  "",
  "The skill name must match one of the available skills in the system context.",
  "To read a packaged Markdown reference, call this tool again with the same name and a relative resource path. Ordinary external file, write, and execution permissions remain unchanged.",
].join("\n")

export const toModelOutput = (skill: SkillV2.Info, files: ReadonlyArray<string>) => {
  const directory = path.dirname(skill.location)
  return [
    `<skill_content name="${skill.name}">`,
    `# Skill: ${skill.name}`,
    "",
    skill.content.trim(),
    "",
    `Base directory for this skill: ${directory}`,
    "Relative paths in this skill (e.g., scripts/, reference/) are relative to this base directory.",
    `Read a Markdown reference with skill({ name: "${skill.name}", resource: "references/method.md" }).`,
    "All files under scripts/ are listed. Other resources may be sampled.",
    "",
    "<skill_files>",
    ...files.map((file) => `<file>${path.relative(directory, file)}</file>`),
    "</skill_files>",
    "</skill_content>",
  ].join("\n")
}

const unableToLoad = (name: string, error?: unknown) =>
  new ToolFailure({ message: `Unable to load skill ${name}`, error })

const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const tools = yield* Tools.Service
    const fs = yield* FSUtil.Service
    const skills = yield* SkillV2.Service
    const permission = yield* PermissionV2.Service
    yield* tools
      .register({
        [name]: Tool.make({
          description,
          input: Input,
          output: Output,
          toModelOutput: ({ output }) => [{ type: "text", text: output.output }],
          execute: (input, context) =>
            Effect.gen(function* () {
              yield* permission
                .assert({
                  action: name,
                  resources: [input.name],
                  save: [input.name],
                  sessionID: context.sessionID,
                  agent: context.agent,
                  policy: context.policy,
                  source: { type: "tool", messageID: context.assistantMessageID, callID: context.toolCallID },
                })
                .pipe(Effect.mapError((error) => unableToLoad(input.name, error)))
              const current = yield* skills.list()
              const skill = current.find((skill) => skill.name === input.name)
              if (!skill) return yield* unableToLoad(input.name)
              return yield* Effect.gen(function* () {
                const directory = path.dirname(skill.location)
                if (input.resource !== undefined) {
                  // Skill permission authorizes only package documentation. Canonical
                  // containment prevents a resource symlink from reading outside it.
                  if (path.basename(skill.location) !== "SKILL.md" || path.isAbsolute(input.resource))
                    return yield* unableToLoad(input.name)
                  const root = yield* fs.realPath(directory)
                  const requested = path.resolve(root, input.resource)
                  if (!FSUtil.contains(root, requested) || path.extname(requested).toLowerCase() !== ".md")
                    return yield* unableToLoad(input.name)
                  const target = yield* fs.realPath(requested)
                  if (
                    !FSUtil.contains(root, target) ||
                    path.extname(target).toLowerCase() !== ".md" ||
                    !(yield* fs.isFile(target))
                  )
                    return yield* unableToLoad(input.name)
                  const content = yield* fs.readFileString(target)
                  return {
                    name: skill.name,
                    directory,
                    output: `# Skill resource: ${skill.name}/${input.resource}\n\n${content}`,
                  }
                }
                const resources =
                  path.basename(skill.location) === "SKILL.md"
                    ? (yield* fs.glob("**/*", { cwd: directory, absolute: true, include: "file", dot: true }))
                        .filter((file) => path.basename(file) !== "SKILL.md")
                        .toSorted()
                    : []
                const inDirectory = (file: string, name: string) =>
                  path.relative(directory, file).startsWith(name + path.sep)
                const files = [
                  ...resources.filter((file) => inDirectory(file, "scripts")),
                  ...resources.filter((file) => inDirectory(file, "references")).slice(0, REFERENCE_LIMIT),
                  ...resources
                    .filter((file) => !inDirectory(file, "scripts") && !inDirectory(file, "references"))
                    .slice(0, FILE_LIMIT),
                ]
                return {
                  name: skill.name,
                  directory,
                  output: toModelOutput(skill, files),
                }
              }).pipe(Effect.mapError((error) => unableToLoad(input.name, error)))
            }),
        }),
      })
      .pipe(Effect.orDie)
  }),
)

export const node = makeLocationNode({
  name: "tool/skill",
  layer,
  deps: [ToolRegistry.node, FSUtil.node, SkillV2.node, PermissionV2.node],
})
