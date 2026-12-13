import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { Context, Effect, Layer } from "effect"

import { InstanceState } from "@/effect/instance-state"

import PROMPT_ANTHROPIC from "./prompt/anthropic.txt"
import PROMPT_DEFAULT from "./prompt/default.txt"
import PROMPT_BEAST from "./prompt/beast.txt"
import PROMPT_GEMINI from "./prompt/gemini.txt"
import PROMPT_GPT from "./prompt/gpt.txt"
import PROMPT_KIMI from "./prompt/kimi.txt"
import PROMPT_META from "./prompt/meta.txt"

import PROMPT_CODEX from "./prompt/codex.txt"
import PROMPT_TRINITY from "./prompt/trinity.txt"
import type { Provider } from "@/provider/provider"
import type { Agent } from "@/agent/agent"
import type { Faculty } from "@/faculty"
import { FacultyEnv } from "@/faculty/env"
import { Scan } from "@/faculty/env/scan"
import { Permission } from "@/permission"
import { Skill } from "@/skill"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { Location } from "@polymath-ai/core/location"
import { LocationServiceMap, locationServiceMapLayer } from "@polymath-ai/core/location-services"
import { Reference } from "@polymath-ai/core/reference"
import { MCP } from "@/mcp"
import { PermissionV1 } from "@polymath-ai/core/v1/permission"

export function provider(model: Provider.Model) {
  if (model.api.id.includes("muse")) {
    const name = model.api.id.includes("muse-glimmer") ? "Muse Glimmer" : "Muse Spark"
    return [PROMPT_META.replaceAll("{{MODEL_NAME}}", name)]
  }
  if (model.api.id.includes("gpt-4") || model.api.id.includes("o1") || model.api.id.includes("o3"))
    return [PROMPT_BEAST]
  if (model.api.id.includes("gpt")) {
    if (model.api.id.includes("codex")) {
      return [PROMPT_CODEX]
    }
    return [PROMPT_GPT]
  }
  if (model.api.id.includes("gemini-")) return [PROMPT_GEMINI]
  if (model.api.id.includes("claude")) return [PROMPT_ANTHROPIC]
  if (model.api.id.toLowerCase().includes("trinity")) return [PROMPT_TRINITY]
  if (
    model.api.id.toLowerCase().includes("kimi") ||
    ["kimi-for-coding", "moonshotai", "moonshotai-cn"].includes(model.providerID)
  )
    return [PROMPT_KIMI]
  return [PROMPT_DEFAULT]
}

export interface Interface {
  readonly environment: (model: Provider.Model) => Effect.Effect<string[]>
  readonly skills: (agent: Agent.Info, permission?: PermissionV1.Ruleset) => Effect.Effect<string | undefined>
  readonly mcp: (
    agent: Agent.Info,
    permission?: PermissionV1.Ruleset,
    faculty?: Faculty.Info,
  ) => Effect.Effect<string | undefined>
  readonly env: (faculty: Faculty.Info) => Effect.Effect<string | undefined>
}

const MAX_ENVIRONMENT_BLOCK_LINES = 30

function summarizeManifest(manifest: string | undefined): string {
  if (!manifest) return "（无清单）"
  const items = manifest
    .trim()
    .split("\n")
    .map((line) => line.trim())
    .filter((line) => line.length > 0 && !line.startsWith("#"))
  const summary = items.slice(0, 8).join("; ")
  return items.length > 8 ? `${summary} …` : summary
}

export function formatEnvironmentBlock(
  faculty: Faculty.Info,
  statuses: Scan.EnvStatus[],
): string | undefined {
  const envs = faculty.environments ?? []
  if (envs.length === 0) return undefined
  const lines = statuses.map((status) => {
    const inventory = summarizeManifest(status.manifest)
    return `- ${status.env}: ${status.path}（inventory: ${inventory}）`
  })
  const block = [
    `<environment faculty="${faculty.name}">`,
    ...lines,
    "激活方式：mamba run -p <prefix> <cmd>（或 mamba shell hook 后 activate -p <prefix>），详见 skills/faculty-env/SKILL.md。",
    "</environment>",
  ]
  return block.slice(0, MAX_ENVIRONMENT_BLOCK_LINES).join("\n")
}

export class Service extends Context.Service<Service, Interface>()("@polymath/SystemPrompt") {}

const layer = Layer.effect(
  Service,
  Effect.gen(function* () {
    const skill = yield* Skill.Service
    const mcp = yield* MCP.Service
    const locations = yield* LocationServiceMap.Service
    const facultyEnv = yield* FacultyEnv.Service

    return Service.of({
      environment: Effect.fn("SystemPrompt.environment")(function* (model: Provider.Model) {
        const ctx = yield* InstanceState.context
        const references = yield* Effect.gen(function* () {
          return (yield* (yield* Reference.Service).list()).filter((reference) => reference.description !== undefined)
        }).pipe(Effect.provide(locations.get(Location.Ref.make({ directory: AbsolutePath.make(ctx.directory) }))))
        return [
          [
            `You are powered by the model named ${model.api.id}. The exact model ID is ${model.providerID}/${model.api.id}`,
            `Here is some useful information about the environment you are running in:`,
            `<env>`,
            `  Working directory: ${ctx.directory}`,
            `  Workspace root folder: ${ctx.worktree}`,
            `  Is directory a git repo: ${ctx.project.vcs === "git" ? "yes" : "no"}`,
            `  Platform: ${process.platform}`,
            `  Today's date: ${new Date().toDateString()}`,
            `</env>`,
          ].join("\n"),
          references.length === 0
            ? undefined
            : [
                "Project references provide additional directories that can be accessed when relevant.",
                "<available_references>",
                ...references
                  .toSorted((a, b) => a.name.localeCompare(b.name))
                  .flatMap((reference) => [
                    "  <reference>",
                    `    <name>${reference.name}</name>`,
                    `    <path>${reference.path}</path>`,
                    ...(reference.description === undefined
                      ? []
                      : [`    <description>${reference.description}</description>`]),
                    "  </reference>",
                  ]),
                "</available_references>",
              ].join("\n"),
        ].filter((part): part is string => part !== undefined)
      }),

      skills: Effect.fn("SystemPrompt.skills")(function* (agent: Agent.Info, permission?: PermissionV1.Ruleset) {
        const ruleset = Permission.merge(agent.permission, permission ?? [])
        if (Permission.disabled(["skill"], ruleset).has("skill")) return

        const list = yield* skill.available(agent, permission)

        return [
          "Skills provide specialized instructions and workflows for specific tasks.",
          "Use the skill tool to load a skill when a task matches its description.",
          // the agents seem to ingest the information about skills a bit better if we present a more verbose
          // version of them here and a less verbose version in tool description, rather than vice versa.
          Skill.fmt(list, { verbose: true }),
        ].join("\n")
      }),

      mcp: Effect.fn("SystemPrompt.mcp")(function* (
        agent: Agent.Info,
        permission?: PermissionV1.Ruleset,
        faculty?: Faculty.Info,
      ) {
        const ruleset = Permission.merge(agent.permission, permission ?? [])
        const whitelist = faculty?.mcp ? new Set(Object.keys(faculty.mcp)) : undefined
        const instructions = (yield* mcp.instructions()).filter((item) => {
          if (whitelist && !whitelist.has(item.name)) return false
          return item.tools.length === 0 || Permission.disabled(item.tools, ruleset).size < item.tools.length
        })
        if (instructions.length === 0) return

        return [
          "<mcp_instructions>",
          ...instructions.flatMap((item) => [
            `  <server name="${item.name}">`,
            ...item.instructions.split("\n").map((line) => `    ${line}`),
            "  </server>",
          ]),
          "</mcp_instructions>",
        ].join("\n")
      }),

      env: Effect.fn("SystemPrompt.env")(function* (faculty: Faculty.Info) {
        if (!faculty.environments || faculty.environments.length === 0) return undefined
        const statuses = yield* facultyEnv.status(faculty)
        return formatEnvironmentBlock(faculty, statuses)
      }),
    })
  }),
)

const locationServiceMapNode = LayerNode.make({
  service: LocationServiceMap.Service,
  layer: locationServiceMapLayer,
  deps: [],
})

export const node = LayerNode.make({
  service: Service,
  layer: layer,
  deps: [Skill.node, MCP.node, locationServiceMapNode, FacultyEnv.node],
})

export * as SystemPrompt from "./system"
