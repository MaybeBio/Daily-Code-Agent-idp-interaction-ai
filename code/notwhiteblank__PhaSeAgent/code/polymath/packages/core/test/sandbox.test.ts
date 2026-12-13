import { afterEach, describe, expect, test } from "bun:test"
import path from "node:path"
import { tmpdir } from "./fixture/tmpdir"
import { Environment } from "../src/environment"
import { PermissionV2 } from "../src/permission"
import { Sandbox } from "../src/sandbox"

describe("Sandbox runtime mode", () => {
  afterEach(() => {
    Sandbox.clearRuntimeMode()
  })

  test("resolves precedence sessionID > directory > global > fallback > default", () => {
    expect(Sandbox.resolveRuntimeMode({})).toBe("default")
    expect(Sandbox.resolveRuntimeMode({ fallback: "read-only" })).toBe("read-only")

    Sandbox.setRuntimeMode("global", "auto")
    expect(Sandbox.resolveRuntimeMode({ fallback: "read-only" })).toBe("auto")

    Sandbox.setRuntimeMode("/tmp/proj", "full-access")
    expect(Sandbox.resolveRuntimeMode({ directory: "/tmp/proj" })).toBe("full-access")
    expect(Sandbox.resolveRuntimeMode({ directory: "/tmp/other" })).toBe("auto")

    Sandbox.setRuntimeMode("ses_123", "read-only")
    expect(Sandbox.resolveRuntimeMode({ sessionID: "ses_123", directory: "/tmp/proj" })).toBe("read-only")
    expect(Sandbox.getRuntimeMode("ses_123")).toBe("read-only")

    Sandbox.clearRuntimeMode("ses_123")
    expect(Sandbox.getRuntimeMode("ses_123")).toBeUndefined()
    expect(Sandbox.resolveRuntimeMode({ sessionID: "ses_123", directory: "/tmp/proj" })).toBe("full-access")
  })

  test("buildBwrapArgs binds /dev/urandom and core devices", () => {
    const args = Sandbox.buildBwrapArgs({
      mode: "default",
      command: "echo ok",
      projectRoot: "/tmp/proj",
    })
    const joined = args.join(" ")
    expect(joined).toContain("--dev-bind /dev/urandom /dev/urandom")
    expect(joined).toContain("--dev-bind /dev/null /dev/null")
    expect(joined.indexOf("--bind /tmp/proj /tmp/proj")).toBeLessThan(joined.indexOf("--dev /dev"))
  })

  test("buildBwrapArgs falls back to workdir when projectRoot is filesystem root", () => {
    const args = Sandbox.buildBwrapArgs({
      mode: "default",
      command: "echo ok",
      projectRoot: "/",
      workdir: "/tmp/test-fus-llps",
    })
    const joined = args.join(" ")
    expect(joined).not.toContain("--bind / /")
    expect(joined).toContain("--bind /tmp/test-fus-llps /tmp/test-fus-llps")
  })

  test("evaluateMode allows read-only pip list on official env pool while blocking pip install", () => {
    const ctx = {
      mode: "default" as const,
      projectRoot: "/tmp/test-fus-llps",
      phaseagentHome: "/tmp/pa-home",
    }
    const listDecision = PermissionV2.evaluateMode(
      {
        action: "bash",
        resources: ["/tmp/pa-home/envs/llps-cpu/bin/python -m pip list"],
        metadata: { command: "/tmp/pa-home/envs/llps-cpu/bin/python -m pip list" },
      },
      ctx,
    )
    expect(listDecision.effect).toBe("allow")

    const installDecision = PermissionV2.evaluateMode(
      {
        action: "bash",
        resources: ["/tmp/pa-home/envs/llps-cpu/bin/python -m pip install foo"],
        metadata: { command: "/tmp/pa-home/envs/llps-cpu/bin/python -m pip install foo" },
      },
      ctx,
    )
    expect(installDecision.effect).toBe("deny")

    const separateRmDecision = PermissionV2.evaluateMode(
      {
        action: "bash",
        resources: ["rm -rf work/tmp && /tmp/pa-home/envs/llps-cpu/bin/python script.py"],
        metadata: { command: "rm -rf work/tmp && /tmp/pa-home/envs/llps-cpu/bin/python script.py" },
      },
      ctx,
    )
    expect(separateRmDecision.effect).not.toBe("deny")

    const rmOfficialDecision = PermissionV2.evaluateMode(
      {
        action: "bash",
        resources: ["rm -rf /tmp/pa-home/envs/llps-cpu"],
        metadata: { command: "rm -rf /tmp/pa-home/envs/llps-cpu" },
      },
      ctx,
    )
    expect(rmOfficialDecision.effect).toBe("deny")
  })

  test("Environment.wrapCommand uses non-login /bin/bash or /bin/sh -c and writable cache dirs", async () => {
    await using tmp = await tmpdir()
    const mobidbDir = path.join(tmp.path, "envs", "llps-cpu", "opt", "mobidb-lite-src")
    await Bun.write(path.join(mobidbDir, "src", "mobidb_lite", "__main__.py"), "print('ok')\n")

    const wrapped = Environment.wrapCommand("python3 -V", "bio-scrna", { phaseagentHome: "/tmp/pa-home" })
    expect(wrapped.command).toMatch(/\/bin\/(bash|sh) -c/)
    expect(wrapped.command).not.toMatch(/\/bin\/(bash|sh) -lc/)
    expect(wrapped.env.XDG_CACHE_HOME).toBe("/tmp/phaseagent-cache")
    expect(wrapped.env.MPLCONFIGDIR).toBe("/tmp/phaseagent-cache/matplotlib")
    expect(wrapped.env.NUMBA_CACHE_DIR).toBe("/tmp/phaseagent-cache/numba")
    expect(wrapped.env.R_USER_CACHE_DIR).toBe("/tmp/phaseagent-cache/R")
    expect(wrapped.env.XDG_DATA_HOME).toBe("/tmp/pa-home/resources")
    expect(wrapped.env.PHASEPRED_DATA_ROOT).toBeUndefined()
    expect(wrapped.env.PHASEAGENT_DATALAKE_ROOT).toBe("/tmp/pa-home/resources/datalake")

    const wrappedCpu = Environment.wrapCommand("python3 -V", "llps-cpu", { phaseagentHome: tmp.path })
    expect(wrappedCpu.env.IDR_MOBIDBLITE_SRC).toBe(mobidbDir)
  })

  test("Sandbox.wrapCommand persists /tmp/phaseagent-cache across bwrap runs when phaseagentHome exists", async () => {
    await using tmp = await tmpdir()
    const paHome = path.join(tmp.path, "pa-home")
    const proj = path.join(tmp.path, "proj")
    await Bun.write(path.join(paHome, ".keep"), "")
    await Bun.write(path.join(proj, ".keep"), "")

    const first = Sandbox.wrapCommand({
      mode: "default",
      command: "mkdir -p /tmp/phaseagent-cache/numba && echo cached-jit > /tmp/phaseagent-cache/numba/marker",
      projectRoot: proj,
      phaseagentHome: paHome,
    })
    expect(first.ok).toBe(true)
    if (!first.ok) throw new Error(first.message)
    const r1 = Bun.spawnSync([first.executable, ...first.args], { cwd: first.cwd })
    expect({ exit: r1.exitCode, stderr: r1.stderr.toString() }).toEqual({ exit: 0, stderr: "" })

    const second = Sandbox.wrapCommand({
      mode: "default",
      command: 'test "$(cat /tmp/phaseagent-cache/numba/marker)" = cached-jit',
      projectRoot: proj,
      phaseagentHome: paHome,
    })
    expect(second.ok).toBe(true)
    if (!second.ok) throw new Error(second.message)
    const r2 = Bun.spawnSync([second.executable, ...second.args], { cwd: second.cwd })
    expect({ exit: r2.exitCode, stderr: r2.stderr.toString() }).toEqual({ exit: 0, stderr: "" })
  })

  test("Auto and Full Auto deny external access and classify local destructive work for review", () => {
    const baseCtx = {
      projectRoot: "/tmp/test-fus-llps",
      phaseagentHome: "/tmp/pa-home",
    }

    const escapeAuto = PermissionV2.evaluateMode(
      { action: "external_directory", resources: ["/other/dir/*"] },
      { ...baseCtx, mode: "auto" },
    )
    expect(escapeAuto.effect).toBe("deny")

    const escapeFull = PermissionV2.evaluateMode(
      { action: "external_directory", resources: ["/other/dir/*"] },
      { ...baseCtx, mode: "auto-full" },
    )
    expect(escapeFull.effect).toBe("deny")

    const rmAuto = PermissionV2.evaluateMode(
      { action: "bash", resources: ["rm -rf work/tmp"], metadata: { command: "rm -rf work/tmp" } },
      { ...baseCtx, mode: "auto" },
    )
    expect(rmAuto.effect).toBe("ask")

    const rmFull = PermissionV2.evaluateMode(
      { action: "bash", resources: ["rm -rf work/tmp"], metadata: { command: "rm -rf work/tmp" } },
      { ...baseCtx, mode: "auto-full" },
    )
    expect(rmFull).toMatchObject({ effect: "ask", category: "destructive-command" })

    const redlineFull = PermissionV2.evaluateMode(
      { action: "bash", resources: ["conda init"], metadata: { command: "conda init" } },
      { ...baseCtx, mode: "auto-full" },
    )
    expect(redlineFull.effect).toBe("deny")

    const wrapped = Sandbox.wrapCommand({
      mode: "auto-full",
      command: "echo ok",
      projectRoot: "/tmp/test-fus-llps",
      phaseagentHome: "/tmp/pa-home",
    })
    expect(wrapped.ok).toBe(true)
    if (wrapped.ok) {
      expect(wrapped.wrapped).toBe(true)
      expect(wrapped.args.join(" ")).toContain("--bind /tmp/test-fus-llps /tmp/test-fus-llps")
    }

    Sandbox.setRuntimeMode("ses_parent_1", "auto-full")
    expect(Sandbox.resolveRuntimeMode({ sessionID: "ses_child_1", parentSessionID: "ses_parent_1" })).toBe("auto-full")
    Sandbox.clearRuntimeMode()
  })

  test("auto-approves a direct public GET with curl config disabled, while writes remain under review", () => {
    const context = { mode: "auto-full" as const, projectRoot: "/tmp/test-project" }
    const assess = (command: string) => PermissionV2.evaluateMode({ action: "bash", resources: [command] }, context)
    expect(assess("curl -q -sS https://rest.uniprot.org/uniprotkb/P12345.json")).toMatchObject({
      effect: "allow",
      category: "public-research-read",
    })
    expect(assess("curl -q -X POST https://rest.uniprot.org/uniprotkb/P12345.json")).toMatchObject({
      effect: "ask",
      category: "network-command",
    })
    expect(assess("curl https://rest.uniprot.org/uniprotkb/P12345.json")).toMatchObject({
      effect: "ask",
      category: "network-command",
    })
    expect(assess("curl -q https://rest.uniprot.org.example.invalid/uniprotkb/P12345.json").effect).toBe("ask")
  })

  test("evaluateMode allows read-only config/resources/data inspection while blocking mutations", () => {
    const baseCtx = {
      projectRoot: "/tmp/test-fus-llps",
      phaseagentHome: "/tmp/pa-home",
      appDir: "/tmp/pa-app",
    }

    const multiReadCmd =
      'cat /tmp/pa-home/config.json; echo "=== resources ==="; ls -la /tmp/pa-home/resources; echo "=== data ==="; ls -la /tmp/pa-home/data'
    expect(
      PermissionV2.evaluateMode(
        { action: "bash", resources: [multiReadCmd], metadata: { command: multiReadCmd } },
        { ...baseCtx, mode: "auto" },
      ).effect,
    ).toBe("allow")
    expect(
      PermissionV2.evaluateMode(
        { action: "bash", resources: [multiReadCmd], metadata: { command: multiReadCmd } },
        { ...baseCtx, mode: "auto-full" },
      ).effect,
    ).toBe("allow")

    const mutatingTailCmd = 'cat /tmp/pa-home/config.json && echo "{}" > /tmp/pa-home/config.json'
    const mutAuto = PermissionV2.evaluateMode(
      { action: "bash", resources: [mutatingTailCmd], metadata: { command: mutatingTailCmd } },
      { ...baseCtx, mode: "auto" },
    )
    expect(mutAuto.category).toBe("global-config-edit")
    expect(mutAuto.effect).toBe("deny")
    const mutFull = PermissionV2.evaluateMode(
      { action: "bash", resources: [mutatingTailCmd], metadata: { command: mutatingTailCmd } },
      { ...baseCtx, mode: "auto-full" },
    )
    expect(mutFull.category).toBe("global-config-edit")
    expect(mutFull.effect).toBe("deny")

    for (const target of [
      "/tmp/pa-home/resources/datalake/README.md",
      "/tmp/pa-home/data/index.db",
      "/tmp/pa-home/config.json",
    ]) {
      for (const mode of ["default", "auto", "auto-full"] as const) {
        expect(PermissionV2.evaluateMode({ action: "read", resources: [target] }, { ...baseCtx, mode }).effect).toBe(
          "allow",
        )
      }
    }

    expect(
      PermissionV2.evaluateMode(
        { action: "write", resources: ["/tmp/pa-home/resources/datalake/README.md"] },
        { ...baseCtx, mode: "auto" },
      ).effect,
    ).toBe("deny")
    expect(
      PermissionV2.evaluateMode(
        { action: "write", resources: ["/tmp/pa-home/resources/datalake/README.md"] },
        { ...baseCtx, mode: "auto-full" },
      ).effect,
    ).toBe("deny")

    const otherConfigPath = `${process.env.HOME ?? "/home/user"}/.config/other/secret.json`
    expect(
      PermissionV2.evaluateMode({ action: "read", resources: [otherConfigPath] }, { ...baseCtx, mode: "auto" }).effect,
    ).toBe("deny")
    expect(
      PermissionV2.evaluateMode({ action: "read", resources: [otherConfigPath] }, { ...baseCtx, mode: "auto-full" })
        .effect,
    ).toBe("deny")
  })
})

test("bwrap hides sibling case names, prompt index and archive contents while preserving case writes and shared reads", async () => {
  await using tmp = await tmpdir()
  const project = path.join(tmp.path, "cases", "current")
  const subdirectory = path.join(project, "nested", "work")
  const resources = path.join(tmp.path, "resources")
  await Bun.write(path.join(subdirectory, ".keep"), "")
  await Bun.write(path.join(tmp.path, "cases", "sibling-secret", "marker"), "hidden")
  await Bun.write(path.join(tmp.path, "cases", "PROMPTS.md"), "hidden")
  await Bun.write(path.join(tmp.path, "archive", "marker"), "hidden")
  await Bun.write(path.join(resources, "marker"), "shared")
  const command = [
    'test "$(ls -A ../../..)" = current',
    "test ! -e ../../../PROMPTS.md",
    "test ! -e ../../../sibling-secret",
    "test ! -e ../../../../archive/marker",
    'test "$(cat ../../../../resources/marker)" = shared',
    "if (echo changed > ../../../../resources/marker) 2>/dev/null; then exit 17; fi",
    "echo ok > result",
  ].join("\n")
  const result = Sandbox.wrapCommand({
    mode: "auto",
    command: `set -e; ${command}`,
    projectRoot: project,
    appDir: tmp.path,
    workdir: subdirectory,
  })
  expect(result.ok).toBe(true)
  if (!result.ok) throw new Error(result.message)
  const child = Bun.spawnSync([result.executable, ...result.args], { cwd: result.cwd })
  expect({ exit: child.exitCode, stderr: child.stderr.toString() }).toEqual({ exit: 0, stderr: "" })
  expect(await Bun.file(path.join(subdirectory, "result")).text()).toBe("ok\n")
  expect(await Bun.file(path.join(resources, "marker")).text()).toBe("shared")
})

test("Auto allows compound shared-resource Bash reads and native shared reads without file-by-file prompts", () => {
  const context = {
    mode: "auto" as const,
    projectRoot: "/workspace/app/cases/current",
    appDir: "/workspace/app",
    phaseagentHome: "/workspace/phaseagent",
  }
  const shared = "/workspace/app/resources/samples/dataset.sqlite"
  expect(
    PermissionV2.evaluateMode(
      {
        action: "bash",
        resources: [`cd /workspace/app/resources; for p in samples; do find "$p"; done; python3 -c 'import sqlite3'`],
      },
      context,
    ).effect,
  ).toBe("allow")
  for (const mode of ["default", "read-only", "auto", "auto-full"] as const) {
    expect(
      PermissionV2.evaluateMode(
        {
          action: "external_directory",
          resources: ["/workspace/app/resources/samples/*"],
          metadata: { access: "read", filepath: shared },
        },
        { ...context, mode },
      ).effect,
    ).toBe("allow")
    expect(
      PermissionV2.evaluateMode(
        {
          action: "external_directory",
          resources: ["/workspace/app/resources/samples/*"],
        },
        { ...context, mode },
      ).effect,
    ).toBe("deny")
    expect(
      PermissionV2.evaluateMode(
        {
          action: "external_directory",
          resources: ["/workspace/app/cases/*"],
          metadata: { access: "read", filepath: "/workspace/app/cases" },
        },
        { ...context, mode },
      ).effect,
    ).toBe("deny")
  }
})
