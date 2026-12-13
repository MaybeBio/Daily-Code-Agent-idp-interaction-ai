#!/usr/bin/env node

import childProcess from "node:child_process"
import fs from "node:fs"
import path from "node:path"
import { fileURLToPath } from "node:url"

const realFile = fs.realpathSync(fileURLToPath(import.meta.url))
const scriptDir = path.dirname(realFile)
const appDir = path.resolve(scriptDir, "..")

const env = { ...process.env }
if (!env.PHASEAGENT_APP_DIR) {
  env.PHASEAGENT_APP_DIR = appDir
}
env.PYTHONPATH = env.PYTHONPATH ? `${appDir}${path.delimiter}${env.PYTHONPATH}` : appDir

const forwardedSignals = ["SIGINT", "SIGTERM", "SIGHUP"]

function launch(pythonBin) {
  const child = childProcess.spawn(pythonBin, ["-m", "phaseagent.cli.main", ...process.argv.slice(2)], {
    stdio: "inherit",
    env,
  })
  const forwarders = {}
  for (const sig of forwardedSignals) {
    forwarders[sig] = () => {
      try {
        child.kill(sig)
      } catch {
        // Ignore signal forwarding errors when child already exited.
      }
    }
    process.on(sig, forwarders[sig])
  }
  const cleanup = () => {
    for (const sig of forwardedSignals) {
      process.removeListener(sig, forwarders[sig])
    }
  }
  child.on("error", (err) => {
    cleanup()
    if (err.code === "ENOENT" && pythonBin === "python3") {
      launch("python")
      return
    }
    console.error(`Error: failed to execute '${pythonBin}'. PhaSeAgent requires Python >= 3.10 in PATH.`)
    process.exit(1)
  })
  child.on("exit", (code, signal) => {
    cleanup()
    if (signal) {
      process.kill(process.pid, signal)
      return
    }
    process.exit(typeof code === "number" ? code : 0)
  })
}

launch(process.env.PHASEAGENT_PYTHON || "python3")
