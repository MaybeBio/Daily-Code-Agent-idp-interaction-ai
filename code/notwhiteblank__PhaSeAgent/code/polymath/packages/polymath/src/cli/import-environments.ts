import path from "path"
import { isRecord } from "@/util/record"

export * as ImportEnvironments from "./import-environments"

export const MANIFEST_NAMES = [
  "pixi.toml",
  "environment.yml",
  "environment.yaml",
  "conda.yml",
  "renv.lock",
  "requirements.txt",
  "pyproject.toml",
  "uv.lock",
] as const

const manifestSet = new Set<string>(MANIFEST_NAMES)

export function findEnvironmentManifests(relPaths: readonly string[]): string[] {
  return relPaths.filter((relPath) => manifestSet.has(path.basename(relPath)))
}

export function environmentExtraction(manifests: readonly string[]): string {
  if (manifests.length === 0) return ""
  return `Environment manifests detected in the source: ${manifests.join(", ")}.

Produce an "environments" object capturing the reproducible runtimes present in these manifests:
- one entry per manifest; env names are short kebab-case identifiers (e.g. "py", "python", "r")
- pick "primary" as the environment used by the main workflow
- manager mapping: pixi.toml -> "pixi"; environment.yml/environment.yaml/conda.yml -> "conda";
  renv.lock -> "renv"; requirements.txt -> "venv"; pyproject.toml -> "uv"
- manifest: the relative path of the file under the imported directory (e.g. "packages/api/pyproject.toml")
- do not include the full dependency lists; the manifests are referenced directly
- list every source file under "fieldSources" just like the other fields`
}

export function applyEnvironments(
  frontmatter: Record<string, unknown>,
  generated: Readonly<Record<string, unknown>>,
): void {
  const environments = generated.environments
  if (!isRecord(environments) || Object.keys(environments).length === 0) return
  frontmatter.environments = environments
  frontmatter.primary = typeof generated.primary === "string" ? generated.primary : Object.keys(environments)[0]
}