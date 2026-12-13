import { PermissionV2 } from "@polymath-ai/core/permission"
import { Sandbox } from "@polymath-ai/core/sandbox"
import { Effect } from "effect"
import { Commands } from "../../commands"
import { Runtime } from "../../../framework/runtime"

export default Runtime.handler(
  Commands.commands.debug.commands.isolation,
  Effect.fn("cli.debug.isolation")(function* (input) {
    const mode = "default" as const
    const evaluate = (filepath: string) =>
      PermissionV2.evaluateMode(
        {
          action: "external_directory",
          resources: [filepath],
          metadata: { access: "read", filepath },
        },
        { projectRoot: input["project-root"], mode },
      )

    if (
      evaluate(input.visible).effect !== "allow" ||
      evaluate(input.hidden).effect !== "deny" ||
      evaluate(input["app-private"]).effect !== "deny"
    ) {
      return yield* Effect.fail(new Error("Native file isolation probe failed"))
    }

    const shell = Sandbox.wrapCommand({
      mode,
      projectRoot: input["project-root"],
      command: input.command,
    })
    if (!shell.ok) {
      return yield* Effect.fail(new Error(shell.message))
    }

    const result = Bun.spawnSync([shell.executable, ...shell.args], { stderr: "inherit" })
    if (result.exitCode !== 0) {
      return yield* Effect.fail(new Error("Bash file isolation probe failed"))
    }
  }),
)
