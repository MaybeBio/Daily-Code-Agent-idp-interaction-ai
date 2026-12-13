#!/usr/bin/env bun

import { $ } from "bun"
import { createHash } from "node:crypto"
import fs from "node:fs/promises"
import path from "node:path"
import { fileURLToPath } from "node:url"
import { createSolidTransformPlugin } from "@opentui/solid/bun-plugin"
import cliPkg from "../package.json"

const cliDir = path.resolve(import.meta.dirname, "..")
const polymathRoot = path.resolve(cliDir, "../..")
const repoRoot = path.resolve(polymathRoot, "..")

function readFlag(flag: string, fallback: string): string {
  const idx = process.argv.indexOf(flag)
  if (idx >= 0 && idx + 1 < process.argv.length) {
    return process.argv[idx + 1]
  }
  return fallback
}

const version = readFlag("--version", "0.1.0")
const outDir = path.resolve(readFlag("--out-dir", `/tmp/phaseagent-release-${version}`))
const modelsCachePath = path.resolve(readFlag("--models-cache", "/tmp/phaseagent-models-dev.json"))
const skipInstall = process.argv.includes("--skip-install")
const compileOnly = process.argv.includes("--compile-only")
const assembleOnly = process.argv.includes("--assemble-only")
const singleTarget = process.argv.includes("--single")

interface BuildTarget {
  readonly os: "linux" | "darwin"
  readonly arch: "x64" | "arm64"
  readonly avx2?: false
}

const allTargets: ReadonlyArray<BuildTarget> = [
  { os: "linux", arch: "x64" },
  { os: "linux", arch: "x64", avx2: false },
  { os: "linux", arch: "arm64" },
  { os: "darwin", arch: "arm64" },
  { os: "darwin", arch: "x64" },
  { os: "darwin", arch: "x64", avx2: false },
]

const targets = singleTarget
  ? allTargets.filter((item) => item.os === process.platform && item.arch === process.arch && item.avx2 !== false)
  : allTargets

function targetPackageName(item: BuildTarget): string {
  return ["phaseagent", item.os, item.arch, item.avx2 === false ? "baseline" : undefined].filter(Boolean).join("-")
}

function bunCompileTarget(item: BuildTarget): Bun.Build.CompileTarget {
  return ["bun", item.os, item.arch, item.avx2 === false ? "baseline" : undefined]
    .filter(Boolean)
    .join("-") as Bun.Build.CompileTarget
}

async function fileExists(filepath: string): Promise<boolean> {
  return fs
    .stat(filepath)
    .then(() => true)
    .catch(() => false)
}

async function loadModelsSnapshot(): Promise<string> {
  const explicit = process.env.MODELS_DEV_API_JSON
  if (explicit && (await fileExists(explicit))) {
    return Bun.file(explicit).text()
  }
  if (await fileExists(modelsCachePath)) {
    return Bun.file(modelsCachePath).text()
  }
  const modelsUrl = process.env.POLYMATH_MODELS_URL || "https://models.opencode.ai"
  const text = await fetch(`${modelsUrl}/api.json`).then((res) => {
    if (!res.ok) throw new Error(`Failed to fetch ${modelsUrl}/api.json: HTTP ${res.status}`)
    return res.text()
  })
  await Bun.write(modelsCachePath, text)
  return text
}

async function compileBinaries(): Promise<void> {
  process.chdir(cliDir)
  if (!skipInstall) {
    const opentuiVer = cliPkg.dependencies["@opentui/core"]
    const watcherVer = cliPkg.dependencies["@parcel/watcher"]
    await $`bun install --os="*" --cpu="*" @opentui/core@${opentuiVer}`
    await $`bun install --os="*" --cpu="*" @parcel/watcher@${watcherVer}`
    await $`bun install --os="*" --cpu="*" @ff-labs/fff-bun@0.9.4`
  }

  const modelsData = await loadModelsSnapshot()
  const plugin = createSolidTransformPlugin()
  const treeSitterWorker = await Bun.file(fileURLToPath(import.meta.resolve("@opentui/core/parser.worker"))).text()
  const treeSitterWorkerPath = "opentui-tree-sitter-worker.js"
  const binariesDir = path.join(outDir, "binaries")
  await fs.rm(binariesDir, { recursive: true, force: true })
  await fs.mkdir(binariesDir, { recursive: true })

  for (const item of targets) {
    const pkgName = targetPackageName(item)
    const outfile = path.join(binariesDir, pkgName, "phaseagent-engine")
    await fs.mkdir(path.dirname(outfile), { recursive: true })
    console.log(`[compile] ${pkgName} -> ${outfile}`)

    const result = await Bun.build({
      entrypoints: ["./src/index.ts", treeSitterWorkerPath],
      files: {
        [treeSitterWorkerPath]: treeSitterWorker,
      },
      tsconfig: "./tsconfig.json",
      plugins: [plugin],
      external: ["node-gyp"],
      format: "esm",
      minify: true,
      sourcemap: "none",
      splitting: true,
      compile: {
        autoloadBunfig: false,
        autoloadDotenv: false,
        autoloadTsconfig: true,
        autoloadPackageJson: true,
        target: bunCompileTarget(item),
        outfile,
        execArgv: [`--user-agent=phaseagent/${version}`, "--use-system-ca", "--"],
        windows: {},
      },
      define: {
        POLYMATH_VERSION: JSON.stringify(version),
        POLYMATH_CLI_NAME: JSON.stringify("phaseagent"),
        POLYMATH_MODELS_DEV: modelsData,
        POLYMATH_CHANNEL: JSON.stringify("latest"),
        OTUI_TREE_SITTER_WORKER_PATH: JSON.stringify(`/$bunfs/root/${treeSitterWorkerPath}`),
        POLYMATH_LIBC: item.os === "linux" ? JSON.stringify("glibc") : "undefined",
        FFF_LIBC: item.os === "linux" ? JSON.stringify("gnu") : "undefined",
        ...(item.os === "linux" ? { "process.env.OPENTUI_LIBC": JSON.stringify("glibc") } : {}),
      },
    })

    if (!result.success) {
      for (const log of result.logs) console.error(log)
      process.exit(1)
    }
    await fs.chmod(outfile, 0o755)

    if (item.os === process.platform && item.arch === process.arch && item.avx2 !== false) {
      const smoke = (await $`${outfile} --version`.text()).trim()
      console.log(`[smoke] ${pkgName} --version => ${smoke}`)
      if (!smoke.includes(version)) {
        throw new Error(`Unexpected smoke version output: ${smoke}`)
      }
    }
  }
}

const EXCLUDED_DIR_NAMES = new Set([
  ".git",
  "__pycache__",
  ".pytest_cache",
  ".ruff_cache",
  ".mypy_cache",
  ".venv",
  ".cache",
  ".runtime",
  "node_modules",
  ".turbo",
])

async function copyFilteredTree(
  srcDir: string,
  destDir: string,
  extraExclude?: (relPath: string) => boolean,
  relBase = "",
): Promise<void> {
  await fs.mkdir(destDir, { recursive: true })
  const entries = await fs.readdir(srcDir, { withFileTypes: true })
  for (const entry of entries) {
    if (EXCLUDED_DIR_NAMES.has(entry.name)) continue
    if (entry.name === ".DS_Store" || entry.name.endsWith(".pyc") || entry.name.endsWith(".pyo")) continue
    if (entry.name === ".env" || (entry.name.startsWith(".env.") && entry.name !== ".env.example")) continue

    const relPath = relBase ? `${relBase}/${entry.name}` : entry.name
    if (extraExclude && extraExclude(relPath)) continue

    const srcPath = path.join(srcDir, entry.name)
    const destPath = path.join(destDir, entry.name)
    if (entry.isSymbolicLink()) {
      const target = await fs.readlink(srcPath)
      await fs.symlink(target, destPath)
      continue
    }
    if (entry.isDirectory()) {
      await copyFilteredTree(srcPath, destPath, extraExclude, relPath)
      continue
    }
    if (entry.isFile()) {
      await fs.copyFile(srcPath, destPath)
      const stat = await fs.stat(srcPath)
      await fs.chmod(destPath, stat.mode)
    }
  }
}

async function copyRuntimePayload(destRoot: string): Promise<void> {
  await fs.mkdir(path.join(destRoot, "bin"), { recursive: true })
  for (const file of ["bin/phaseagent", "bin/phaseagent.mjs", "install.sh", "README.md", "README_zh.md", "LICENSE", ".env.example"]) {
    const src = path.join(repoRoot, file)
    const dst = path.join(destRoot, file)
    await fs.mkdir(path.dirname(dst), { recursive: true })
    await fs.copyFile(src, dst)
    const stat = await fs.stat(src)
    await fs.chmod(dst, stat.mode)
  }

  await copyFilteredTree(
    path.join(repoRoot, "phaseagent"),
    path.join(destRoot, "phaseagent"),
    (rel) => rel === "cli/trace_static/data.json",
  )
  await copyFilteredTree(path.join(repoRoot, "skills"), path.join(destRoot, "skills"))
  const skillsGitignore = path.join(destRoot, "skills", ".gitignore")
  if (await fileExists(skillsGitignore)) {
    const cleaned = (await Bun.file(skillsGitignore).text())
      .split(/\r?\n/)
      .filter((line) => line.trim() !== "bioSkills/" && line.trim() !== "bioSkills")
      .join("\n")
    await Bun.write(skillsGitignore, cleaned)
  }
  await copyFilteredTree(path.join(repoRoot, "services/rag-local"), path.join(destRoot, "services/rag-local"))
  await copyFilteredTree(path.join(repoRoot, "services/research-tools"), path.join(destRoot, "services/research-tools"))
}

const POLYMATH_EXCLUDED_PREFIXES = [
  ".github/",
  "artifacts/",
  "github/",
  "specs/",
  "docs/superpowers/",
  "docs/polymath/work-log/",
  "docs/polymath/specs/",
]

const POLYMATH_EXCLUDED_FILES = new Set([
  "packages/cli/probe-render.tsx",
  "packages/core/script/accept-pdf.ts",
  "packages/console/app/src/asset/lander/polymath-comparison-min.mp4",
  "screenshot-uk.png",
])

async function copySanitizedPolymath(destPolymath: string): Promise<void> {
  const trackedRaw = await $`git -C ${polymathRoot} ls-files --cached --others --exclude-standard`.text()
  const files = trackedRaw
    .split(/\r?\n/)
    .map((line) => line.trim())
    .filter(Boolean)
    .filter((rel) => !rel.endsWith(".mp4"))
    .filter((rel) => !POLYMATH_EXCLUDED_FILES.has(rel))
    .filter((rel) => !POLYMATH_EXCLUDED_PREFIXES.some((prefix) => rel.startsWith(prefix)))

  for (const rel of files) {
    const src = path.join(polymathRoot, rel)
    const stat = await fs.lstat(src).catch(() => undefined)
    if (!stat || (!stat.isFile() && !stat.isSymbolicLink())) continue
    const dst = path.join(destPolymath, rel)
    await fs.mkdir(path.dirname(dst), { recursive: true })
    if (stat.isSymbolicLink()) {
      await fs.symlink(await fs.readlink(src), dst)
      continue
    }
    await fs.copyFile(src, dst)
    await fs.chmod(dst, stat.mode)
  }
}

function renderMonorepoGitignore(): string {
  return [
    "# Secrets & local environment files (never commit)",
    ".env",
    ".env.*",
    "!.env.example",
    "*.key",
    "*.pem",
    "secrets.*",
    "**/.polymath/polymath.json",
    "**/.polymath/polymath.jsonc",
    "**/.polymath/polymath.jsonc.*",
    "",
    "# Large data, runtime caches, traces, and build outputs",
    "/resources/",
    "/dist/",
    "**/.phaseagent/traces/",
    "**/.phaseagent/state/",
    "**/.phaseagent/logs/",
    "**/.phaseagent/quarantine/",
    "/phaseagent/cli/trace_static/data.json",
    "/services/rag-local/.runtime/",
    "/services/research-tools/.venv/",
    "/services/research-tools/.cache/",
    "",
    "# Standard caches & dependencies",
    "__pycache__/",
    "*.py[cod]",
    ".pytest_cache/",
    ".ruff_cache/",
    ".mypy_cache/",
    "node_modules/",
    ".turbo/",
    "polymath/packages/*/dist/",
    "polymath/artifacts/",
    ".venv/",
    ".DS_Store",
    "*.sqlite",
    "*.sqlite-journal",
    "*.log",
    "",
  ].join("\n")
}

function renderPublicDocsIndex(): string {
  return [
    "# PhaSeAgent Documentation Index",
    "",
    "| Document | Status | Summary |",
    "| --- | --- | --- |",
    "| [PhaSeAgent-重构与环境设计规范.md](PhaSeAgent-重构与环境设计规范.md) | Active | Architecture layers, in-process embedded CLI/TUI, project root discovery, Faculty/Skill customization, 3-tier isolated Miniforge environments, built-in sandbox permissions, and trace export |",
    "| [decisions/001-cli-in-process-and-milestone-trace.md](decisions/001-cli-in-process-and-milestone-trace.md) | Active (ADR) | Rationale for replacing background daemons and local TCP sockets with in-process memory routing, per-project SQLite isolation, and milestone trace streaming |",
    "",
  ].join("\n")
}

async function sha256File(filepath: string): Promise<string> {
  const bytes = await Bun.file(filepath).arrayBuffer()
  return createHash("sha256").update(Buffer.from(bytes)).digest("hex")
}

async function assembleArtifacts(): Promise<void> {
  const binariesDir = path.join(outDir, "binaries")
  const npmRoot = path.join(outDir, "npm")
  const tarballsDir = path.join(outDir, "npm-tarballs")
  const ghReleasesDir = path.join(outDir, "github-releases")
  const ghRepoDir = path.join(outDir, "github-repo")

  await fs.rm(npmRoot, { recursive: true, force: true })
  await fs.rm(tarballsDir, { recursive: true, force: true })
  await fs.rm(ghReleasesDir, { recursive: true, force: true })
  await fs.rm(ghRepoDir, { recursive: true, force: true })
  await fs.mkdir(npmRoot, { recursive: true })
  await fs.mkdir(tarballsDir, { recursive: true })
  await fs.mkdir(ghReleasesDir, { recursive: true })
  await fs.mkdir(ghRepoDir, { recursive: true })

  const optionalDependencies: Record<string, string> = {}

  for (const item of targets) {
    const pkgName = targetPackageName(item)
    const binSource = path.join(binariesDir, pkgName, "phaseagent-engine")
    if (!(await fileExists(binSource))) {
      throw new Error(`Missing compiled binary: ${binSource}`)
    }
    const pkgDir = path.join(npmRoot, pkgName)
    await fs.mkdir(path.join(pkgDir, "bin"), { recursive: true })
    const binDest = path.join(pkgDir, "bin", "phaseagent-engine")
    await fs.copyFile(binSource, binDest)
    await fs.chmod(binDest, 0o755)
    await fs.copyFile(path.join(repoRoot, "LICENSE"), path.join(pkgDir, "LICENSE"))

    await Bun.write(
      path.join(pkgDir, "package.json"),
      JSON.stringify(
        {
          name: pkgName,
          version,
          description: `Prebuilt ${item.os} ${item.arch}${item.avx2 === false ? " (baseline)" : ""} runtime engine for PhaSeAgent`,
          license: "MIT",
          repository: {
            type: "git",
            url: "git+https://github.com/notwhiteblank/PhaSeAgent.git",
          },
          preferUnplugged: true,
          os: [item.os],
          cpu: [item.arch],
        },
        null,
        2,
      ) + "\n",
    )

    await $`bun pm pack --destination ${tarballsDir}`.cwd(pkgDir)
    optionalDependencies[pkgName] = version
  }

  const basePayloadDir = path.join(outDir, "stage-base-payload")
  await fs.rm(basePayloadDir, { recursive: true, force: true })
  await copyRuntimePayload(basePayloadDir)

  // Main npm package: phaseagent
  const mainPkgDir = path.join(npmRoot, "phaseagent")
  await fs.mkdir(mainPkgDir, { recursive: true })
  await $`cp -a ${basePayloadDir}/. ${mainPkgDir}/`
  await fs.copyFile(path.join(repoRoot, "phaseagent/cli/postinstall.mjs"), path.join(mainPkgDir, "postinstall.mjs"))
  await Bun.write(
    path.join(mainPkgDir, "package.json"),
    JSON.stringify(
      {
        name: "phaseagent",
        version,
        description:
          "Multi-agent scientific research system for protein liquid-liquid phase separation (LLPS) and biomedical discovery",
        keywords: [
          "bioinformatics",
          "phase-separation",
          "llps",
          "biomolecular-condensates",
          "multi-agent",
          "scientific-discovery",
          "cli",
          "tui",
        ],
        homepage: "https://github.com/notwhiteblank/PhaSeAgent",
        repository: {
          type: "git",
          url: "git+https://github.com/notwhiteblank/PhaSeAgent.git",
        },
        bugs: {
          url: "https://github.com/notwhiteblank/PhaSeAgent/issues",
        },
        license: "MIT",
        type: "module",
        bin: {
          phaseagent: "./bin/phaseagent.mjs",
        },
        scripts: {
          postinstall: "node ./postinstall.mjs",
        },
        engines: {
          node: ">=18",
        },
        os: ["darwin", "linux"],
        cpu: ["arm64", "x64"],
        optionalDependencies,
      },
      null,
      2,
    ) + "\n",
  )

  await $`bun pm pack --destination ${tarballsDir}`.cwd(mainPkgDir)

  // Standalone GitHub Release bundles (non-baseline primary targets)
  const checksumLines: string[] = []
  for (const item of targets.filter((t) => t.avx2 !== false)) {
    const pkgName = targetPackageName(item)
    const stageRoot = path.join(outDir, "stage-release", `${item.os}-${item.arch}`)
    const bundleDir = path.join(stageRoot, "phaseagent")
    await fs.rm(stageRoot, { recursive: true, force: true })
    await fs.mkdir(bundleDir, { recursive: true })
    await $`cp -a ${basePayloadDir}/. ${bundleDir}/`
    const engineDst = path.join(bundleDir, "bin", ".phaseagent-engine")
    await fs.copyFile(path.join(binariesDir, pkgName, "phaseagent-engine"), engineDst)
    await fs.chmod(engineDst, 0o755)

    const archiveName = `phaseagent-v${version}-${item.os}-${item.arch}.tar.gz`
    const archivePath = path.join(ghReleasesDir, archiveName)
    await $`tar -czf ${archivePath} phaseagent`.cwd(stageRoot)
    await fs.rm(stageRoot, { recursive: true, force: true })
    const digest = await sha256File(archivePath)
    checksumLines.push(`${digest}  ${archiveName}`)
  }
  await Bun.write(path.join(ghReleasesDir, "SHA256SUMS.txt"), checksumLines.join("\n") + "\n")

  // Clean unified GitHub monorepo tree
  await $`cp -a ${basePayloadDir}/. ${ghRepoDir}/`
  await fs.rm(basePayloadDir, { recursive: true, force: true })
  await Bun.write(path.join(ghRepoDir, ".gitignore"), renderMonorepoGitignore())
  await fs.mkdir(path.join(ghRepoDir, "docs/decisions"), { recursive: true })
  await Bun.write(path.join(ghRepoDir, "docs/INDEX.md"), renderPublicDocsIndex())
  await fs.copyFile(
    path.join(repoRoot, "docs/PhaSeAgent-重构与环境设计规范.md"),
    path.join(ghRepoDir, "docs/PhaSeAgent-重构与环境设计规范.md"),
  )
  await fs.copyFile(
    path.join(repoRoot, "docs/decisions/001-cli-in-process-and-milestone-trace.md"),
    path.join(ghRepoDir, "docs/decisions/001-cli-in-process-and-milestone-trace.md"),
  )
  await copyFilteredTree(path.join(repoRoot, "tests"), path.join(ghRepoDir, "tests"))
  await copySanitizedPolymath(path.join(ghRepoDir, "polymath"))

  console.log(`[done] Artifacts assembled under ${outDir}`)
}

if (!assembleOnly) {
  await compileBinaries()
}
if (!compileOnly) {
  await assembleArtifacts()
}
