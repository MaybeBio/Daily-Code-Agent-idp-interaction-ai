export * as ConfigPhaseagent from "./phaseagent"

import fs from "fs/promises"
import os from "os"
import path from "path"
import { parse } from "jsonc-parser"
import { Option, Schema } from "effect"
import { ConfigFaculty } from "./faculty"

export const ProjectConfig = Schema.Struct({
  project_id: Schema.String,
  name: Schema.String.pipe(Schema.optional),
  faculty_overrides: Schema.Record(Schema.String, ConfigFaculty.Info).pipe(Schema.optional),
  skill_dirs: Schema.Array(Schema.String).pipe(Schema.optional),
  skills: Schema.Array(Schema.String).pipe(Schema.optional),
  environments: Schema.Array(Schema.String).pipe(Schema.optional),
})
export type ProjectConfig = typeof ProjectConfig.Type

const decodeProjectConfig = Schema.decodeUnknownOption(ProjectConfig, {
  errors: "all",
  onExcessProperty: "ignore",
  propertyOrder: "original",
})

async function safeStat(target: string) {
  return fs.stat(target).catch(() => undefined)
}

export async function findProjectRoot(start: string, home = os.homedir()): Promise<string | undefined> {
  const resolvedHome = path.resolve(home)
  let current = path.resolve(start)
  const initialStat = await safeStat(current)
  const startDev = initialStat?.dev

  while (true) {
    if (current === resolvedHome) return undefined
    const currentStat = await safeStat(current)
    if (startDev !== undefined && currentStat !== undefined && currentStat.dev !== startDev) return undefined

    const marker = await safeStat(path.join(current, ".phaseagent"))
    if (marker?.isDirectory()) return current

    const parent = path.dirname(current)
    if (parent === current) return undefined
    const parentStat = await safeStat(parent)
    if (currentStat !== undefined && parentStat !== undefined && parentStat.dev !== currentStat.dev) return undefined
    current = parent
  }
}

export function parseDotEnv(content: string): Record<string, string> {
  const result: Record<string, string> = {}
  for (const rawLine of content.split(/\r?\n/)) {
    const trimmed = rawLine.trim()
    if (!trimmed || trimmed.startsWith("#")) continue
    const line = trimmed.startsWith("export ") ? trimmed.slice(7).trim() : trimmed
    const eq = line.indexOf("=")
    if (eq <= 0) continue
    const key = line.slice(0, eq).trim()
    if (!/^[A-Za-z_][A-Za-z0-9_]*$/.test(key)) continue
    const rawValue = line.slice(eq + 1).trim()
    const unquoted =
      (rawValue.startsWith('"') && rawValue.endsWith('"')) || (rawValue.startsWith("'") && rawValue.endsWith("'"))
        ? rawValue.slice(1, -1)
        : rawValue
    result[key] = unquoted
  }
  return result
}

export async function loadDotEnv(directories: readonly string[]): Promise<Record<string, string>> {
  const merged: Record<string, string> = {}
  for (const directory of directories) {
    const file = Bun.file(path.join(directory, ".env"))
    if (!(await file.exists())) continue
    const parsed = parseDotEnv(await file.text())
    Object.assign(merged, parsed)
  }
  return merged
}

export function interpolateEnv(value: unknown, env: Record<string, string>): unknown {
  if (typeof value === "string") {
    return value.replace(/\{env:([A-Za-z_][A-Za-z0-9_]*)\}/g, (_, name: string) => {
      const fromEnv = process.env[name]
      if (fromEnv !== undefined) return fromEnv
      return env[name] ?? ""
    })
  }
  if (Array.isArray(value)) return value.map((item) => interpolateEnv(item, env))
  if (typeof value === "object" && value !== null) {
    return Object.fromEntries(
      Object.entries(value).map(([key, item]) => {
        if (key !== "environment" || typeof item !== "object" || item === null || Array.isArray(item)) {
          return [key, interpolateEnv(item, env)]
        }
        // A process should inherit its own defaults when an optional environment binding is absent.
        const entries = Object.entries(item).filter(([, value]) => {
          const name = typeof value === "string" ? /^\{env:([A-Za-z_][A-Za-z0-9_]*)\}$/.exec(value)?.[1] : undefined
          return name === undefined || process.env[name] !== undefined || env[name] !== undefined
        })
        return [key, interpolateEnv(Object.fromEntries(entries), env)]
      }),
    )
  }
  return value
}

export async function readProjectConfig(projectRoot: string): Promise<ProjectConfig | undefined> {
  const file = Bun.file(path.join(projectRoot, ".phaseagent", "project.json"))
  if (!(await file.exists())) return undefined
  const text = await file.text()
  const parsed: unknown = parse(text, [], { allowTrailingComma: true })
  if (typeof parsed !== "object" || parsed === null) return undefined
  const normalized =
    "faculty_overrides" in parsed && typeof parsed.faculty_overrides === "object" && parsed.faculty_overrides !== null
      ? {
          ...parsed,
          faculty_overrides: Object.fromEntries(
            Object.entries(parsed.faculty_overrides).map(([name, entry]) => [name, ConfigFaculty.normalize(entry)]),
          ),
        }
      : parsed
  return Option.getOrUndefined(decodeProjectConfig(normalized))
}

export async function ensureGitignoreTraces(projectRoot: string): Promise<void> {
  const gitignorePath = path.join(projectRoot, ".gitignore")
  const file = Bun.file(gitignorePath)
  const entry = ".phaseagent/traces/"
  if (!(await file.exists())) {
    await Bun.write(gitignorePath, `${entry}\n`)
    return
  }
  const existing = await file.text()
  const lines = existing.split(/\r?\n/).map((line) => line.trim())
  if (lines.includes(entry) || lines.includes(".phaseagent/traces")) return
  const prefix = existing.length === 0 || existing.endsWith("\n") ? "" : "\n"
  await Bun.write(gitignorePath, `${existing}${prefix}${entry}\n`)
}

export async function initProject(
  projectRoot: string,
  options?: { name?: string },
): Promise<{ project_id: string; projectRoot: string; created: boolean }> {
  const resolved = path.resolve(projectRoot)
  const dotDir = path.join(resolved, ".phaseagent")
  await fs.mkdir(dotDir, { recursive: true })
  const existing = await readProjectConfig(resolved)
  if (existing) {
    await ensureGitignoreTraces(resolved)
    return { project_id: existing.project_id, projectRoot: resolved, created: false }
  }
  const projectId = `proj_${crypto.randomUUID().replaceAll("-", "").slice(0, 8)}`
  const payload: ProjectConfig = {
    project_id: projectId,
    name: options?.name ?? path.basename(resolved),
    faculty_overrides: {},
  }
  await Bun.write(path.join(dotDir, "project.json"), `${JSON.stringify(payload, null, 2)}\n`)
  await ensureGitignoreTraces(resolved)
  return { project_id: projectId, projectRoot: resolved, created: true }
}
