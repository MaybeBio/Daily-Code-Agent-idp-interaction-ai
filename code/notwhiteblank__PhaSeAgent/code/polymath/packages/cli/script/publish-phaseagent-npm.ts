#!/usr/bin/env bun

import { $ } from "bun"
import fs from "node:fs/promises"
import path from "node:path"

function readFlag(flag: string, fallback: string): string {
  const idx = process.argv.indexOf(flag)
  if (idx >= 0 && idx + 1 < process.argv.length) {
    return process.argv[idx + 1]
  }
  return fallback
}

const version = readFlag("--version", "0.1.0")
const releaseDir = path.resolve(readFlag("--release-dir", `/tmp/phaseagent-release-${version}`))
const tarballsDir = path.join(releaseDir, "npm-tarballs")
const otp = readFlag("--otp", "")
const dryRun = process.argv.includes("--dry-run")

const platformPackages = [
  "phaseagent-linux-x64",
  "phaseagent-linux-x64-baseline",
  "phaseagent-linux-arm64",
  "phaseagent-darwin-arm64",
  "phaseagent-darwin-x64",
  "phaseagent-darwin-x64-baseline",
]

async function isPublished(pkgName: string, ver: string): Promise<boolean> {
  const res = await $`npm view ${pkgName}@${ver} version`.nothrow()
  return res.exitCode === 0
}

async function publishTarball(pkgName: string): Promise<void> {
  const tgz = path.join(tarballsDir, `${pkgName}-${version}.tgz`)
  await fs.stat(tgz)
  if (!dryRun && (await isPublished(pkgName, version))) {
    console.log(`[skip] ${pkgName}@${version} is already published on npm`)
    return
  }
  const extraFlags = [
    ...(dryRun ? ["--dry-run"] : []),
    ...(otp ? [`--otp=${otp}`] : []),
  ]
  console.log(`[publish] ${pkgName}@${version} (${path.basename(tgz)})`)
  await $`npm publish ${tgz} --access public ${extraFlags}`
}

for (const pkgName of platformPackages) {
  await publishTarball(pkgName)
}
await publishTarball("phaseagent")
console.log(`[done] Published phaseagent@${version} and all ${platformPackages.length} platform packages.`)
