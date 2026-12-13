export * as BashJobTool from "./bash-job"

import { ToolFailure } from "@polymath-ai/llm"
import { Effect, Layer, Schema } from "effect"
import { makeLocationNode } from "../effect/app-node"
import { Location } from "../location"
import { PermissionV2 } from "../permission"
import { ShellJob } from "../shell-job"
import { JobOutput, jobOwner } from "./bash"
import { Tool } from "./tool"
import { Tools } from "./tools"
import { ToolRegistry } from "./registry"

export const Input = Schema.Struct({
  id: Schema.String,
  action: Schema.Literals(["status", "wait", "cancel"]),
  wait_ms: Schema.Number.check(Schema.isInt(), Schema.isGreaterThanOrEqualTo(0))
    .pipe(Schema.optional)
    .annotate({
      description: "Optional wait limit in milliseconds. Omit to await completion; expiration leaves the job running.",
    }),
})
const Output = Schema.Struct({ ...JobOutput.fields, output: ShellJob.Info.fields.output })

const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const tools = yield* Tools.Service
    const jobs = yield* ShellJob.Service
    const location = yield* Location.Service
    const permission = yield* PermissionV2.Service
    yield* tools
      .register({
        bash_job: Tool.make({
          description:
            "Observe, await, or cancel a host-managed shell job owned by this session and Location. wait without wait_ms awaits real process completion, avoiding repeated sleep/status calls. A wait limit only ends the wait. completed requires exit code 0; failed, timed_out, cancelled, interrupted are distinct outcomes. Host restart marks unfinished work interrupted and never replays it. Inspect scientific outputs/checkpoints separately before claiming the research completed. cancel waits for process cleanup. Cannot execute new commands or control another session's jobs.",
          input: Input,
          output: Output,
          structured: JobOutput,
          toStructuredOutput: ({ output }) => output,
          toModelOutput: ({ output }) => [{ type: "text", text: JSON.stringify(output) }],
          execute: (input, context) =>
            Effect.gen(function* () {
              const owner = jobOwner(context, location)
              // Check ownership before exposing metadata or requesting control permission.
              yield* jobs.get(owner, input.id)
              yield* permission.assert({
                action: "bash_job",
                resources: [`${input.action}:${input.id}`],
                sessionID: context.sessionID,
                agent: context.agent,
                policy: context.policy,
                source: { type: "tool", messageID: context.assistantMessageID, callID: context.toolCallID },
              })
              if (input.action === "cancel") return yield* jobs.cancel(owner, input.id)
              if (input.action === "wait") return yield* jobs.wait(owner, input.id, input.wait_ms)
              return yield* jobs.get(owner, input.id)
            }).pipe(
              Effect.mapError(
                (error) =>
                  new ToolFailure({
                    message:
                      error instanceof PermissionV2.CorrectedError
                        ? `Job control was rejected: ${error.feedback}`
                        : error instanceof PermissionV2.BlockedError
                          ? "Job control blocked by permission rules"
                          : error.message,
                    error,
                  }),
              ),
            ),
        }),
      })
      .pipe(Effect.orDie)
  }),
)

export const node = makeLocationNode({
  name: "tool/bash-job",
  layer,
  deps: [ToolRegistry.node, ShellJob.node, Location.node, PermissionV2.node],
})
