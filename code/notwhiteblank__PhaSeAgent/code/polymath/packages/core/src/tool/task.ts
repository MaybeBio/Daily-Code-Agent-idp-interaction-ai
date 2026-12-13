export * as TaskTool from "./task"

import { Effect, Layer, Schema, Semaphore } from "effect"
import { makeGlobalNode } from "../effect/app-node"
import { Faculty } from "../faculty"
import { LocationServiceMap } from "../location-service-map"
import { PermissionV2 } from "../permission"
import { SessionV2 } from "../session"
import { SessionMessage } from "../session/message"
import { SessionPolicy } from "../session/policy"
import { ApplicationTools } from "./application-tools"
import { Tool } from "./tool"

export const name = "task"
export const Input = Schema.Struct({
  description: Schema.String,
  prompt: Schema.String,
  faculty: Faculty.Name,
  task_id: Schema.optional(SessionV2.ID),
})
export const Output = Schema.Struct({
  task_id: SessionV2.ID,
  parentID: SessionV2.ID,
  faculty: Faculty.Name,
  status: Schema.Literals(["returned", "failed", "incomplete"]),
  output: Schema.String,
  execution: Schema.Struct({
    source: Schema.Literal("session_tool_states"),
    admittedMessageID: SessionMessage.ID,
    total: Schema.Number,
    completed: Schema.Number,
    failed: Schema.Number,
    unfinished: Schema.Number,
    omitted: Schema.Number,
    receipts: Schema.Array(
      Schema.Struct({
        messageID: SessionMessage.ID,
        callID: Schema.String,
        tool: Schema.String,
        state: Schema.Literals(["pending", "running", "completed", "error"]),
        executor: Schema.Literals(["host", "provider"]),
        exit: Schema.optional(Schema.Number),
        timeout: Schema.optional(Schema.Boolean),
      }),
    ),
  }),
})

// A follow-up has a new user message. Exact retries must keep the original
// response and receipts even when that child already completed later work.
const taskMessages = (messages: readonly SessionMessage.Message[], id: SessionMessage.ID) => {
  const index = messages.findIndex((message) => message.id === id)
  if (index === -1) return undefined
  const after = messages.slice(index + 1)
  const next = after.findIndex((message) => message.type === "user")
  return next === -1 ? after : after.slice(0, next)
}

/** Small host projection; tool settlement is not scientific acceptance. */
export const executionSummary = (messages: readonly SessionMessage.Message[], admittedMessageID: SessionMessage.ID) => {
  const receipts = messages.flatMap((message) =>
    message.type !== "assistant"
      ? []
      : message.content.flatMap((part) =>
          part.type !== "tool"
            ? []
            : [
                {
                  messageID: message.id,
                  callID: part.id,
                  tool: part.name,
                  state: part.state.status,
                  executor: part.provider?.executed === true ? ("provider" as const) : ("host" as const),
                  ...(part.name === "bash" && part.provider?.executed !== true && part.state.status === "completed"
                    ? {
                        ...(typeof part.state.structured.exit === "number" &&
                        Number.isFinite(part.state.structured.exit)
                          ? { exit: part.state.structured.exit }
                          : {}),
                        ...(typeof part.state.structured.timeout === "boolean"
                          ? { timeout: part.state.structured.timeout }
                          : {}),
                      }
                    : {}),
                },
              ],
        ),
  )
  return {
    source: "session_tool_states" as const,
    admittedMessageID,
    total: receipts.length,
    completed: receipts.filter((receipt) => receipt.state === "completed").length,
    failed: receipts.filter((receipt) => receipt.state === "error").length,
    unfinished: receipts.filter((receipt) => receipt.state === "pending" || receipt.state === "running").length,
    omitted: Math.max(0, receipts.length - 12),
    receipts: receipts.slice(-12),
  }
}

/** Registered at application boot so children use the same process-global Session executor. */
export const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const applications = yield* ApplicationTools.Service
    const sessions = yield* SessionV2.Service
    const locations = yield* LocationServiceMap.Service
    const childRuns = yield* Semaphore.make(4)
    yield* applications
      .register({
        [name]: Tool.make({
          description:
            "Delegate a bounded task to an independent child Session with the selected Faculty's own Skills, tools and context. The parent retains its role. Returns the child's answer and bounded host-recorded tool-state receipts for this prompt only, with Bash exit/timeout when known; omitted receipts are counted. A completed tool may exit nonzero or time out. These receipts are execution evidence, not proof of artifact correctness or scientific acceptance; returned means only that the agent stopped. Inspect artifacts and gaps; reuse valid execution evidence instead of rerunning solely to confirm that tools ran. Use task_id for focused follow-up to your own direct child. Separate task calls may run concurrently with distinct output paths. Child Sessions cannot delegate or switch Faculty by default. Discover Faculty names with faculty_list. No background parameter is supported.",
          input: Input,
          output: Output,
          toModelOutput: ({ output }) => [{ type: "text", text: JSON.stringify(output) }],
          execute: (input, context) =>
            Effect.gen(function* () {
              const parent = yield* sessions.get(context.sessionID)
              const capability = yield* Effect.gen(function* () {
                const permission = yield* PermissionV2.Service
                const faculties = yield* Faculty.Service
                const policies = yield* SessionPolicy.Service
                const policy = context.policy ?? (yield* policies.resolve(parent))
                yield* permission.assert({
                  action: name,
                  resources: [input.faculty],
                  sessionID: parent.id,
                  agent: context.agent,
                  policy,
                  source: { type: "tool", messageID: context.assistantMessageID, callID: context.toolCallID },
                })
                const faculty = yield* faculties.select(input.faculty)
                return { policy, faculty }
              }).pipe(Effect.provide(locations.get(parent.location)))
              const hash = new Bun.CryptoHasher("sha256")
                .update(JSON.stringify([parent.id, context.assistantMessageID, context.toolCallID]))
                .digest("hex")
              const childID = input.task_id ?? SessionV2.ID.make(`ses_task_${hash}`)
              if (input.task_id !== undefined) {
                const child = yield* sessions.get(childID)
                if (
                  child.parentID !== parent.id ||
                  child.location.directory !== parent.location.directory ||
                  child.location.workspaceID !== parent.location.workspaceID ||
                  child.faculty !== input.faculty
                )
                  return yield* new Tool.Failure({
                    message: "task_id must identify your direct child in this Location and Faculty",
                  })
              }
              const child = yield* sessions.create({
                id: childID,
                parentID: parent.id,
                title: input.description,
                location: parent.location,
                agent: context.agent,
                faculty: input.faculty,
                model: capability.faculty?.model ?? parent.model,
                // Preserve Session restrictions and directory boundaries, not the coordinator's Faculty tool denies.
                permissions: [
                  ...(parent.permissions ?? []).filter(
                    (rule) => rule.effect !== "allow" || rule.action === "external_directory",
                  ),
                  ...capability.policy.permissions.filter(
                    (rule) => rule.action === "external_directory" && rule.effect !== "allow",
                  ),
                  ...(capability.policy.agent.info?.permissions ?? []).filter((rule) => rule.effect === "deny"),
                  ...(capability.faculty?.permission ?? []).filter((rule) => rule.effect === "deny"),
                  { action: name, resource: "*", effect: "deny" },
                  { action: "faculty_switch", resource: "*", effect: "deny" },
                ],
              })
              if (child.parentID !== parent.id || child.faculty !== input.faculty)
                return yield* new Tool.Failure({ message: "Child identity conflicts with the admitted task" })
              const admitted = yield* sessions.prompt({
                sessionID: child.id,
                id: SessionMessage.ID.make(`msg_task_${hash}`),
                prompt: { text: input.prompt },
                resume: false,
              })
              const before = yield* sessions.messages({ sessionID: child.id, order: "asc" })
              const prior = taskMessages(before, admitted.id)
              if (admitted.promotedSeq !== undefined && prior === undefined)
                return yield* new Tool.Failure({ message: "Admitted child prompt is missing from session history" })
              const tail = prior?.findLast((message) => message.type === "assistant")
              // Exact retries of settled calls return the original result. New follow-ups have a new inbox row.
              if (
                admitted.promotedSeq === undefined ||
                !tail ||
                (!tail.error && tail.finish !== "stop" && tail.finish !== "length")
              ) {
                yield* childRuns.withPermit(
                  sessions.resume(child.id).pipe(Effect.onInterrupt(() => sessions.interrupt(child.id))),
                )
              }
              const messages = yield* sessions.messages({ sessionID: child.id, order: "asc" })
              const turn = taskMessages(messages, admitted.id)
              if (turn === undefined)
                return yield* new Tool.Failure({ message: "Admitted child prompt is missing from session history" })
              const final = turn.findLast((message) => message.type === "assistant")
              const output =
                final?.content
                  .filter((part) => part.type === "text")
                  .map((part) => part.text)
                  .join("\n") ?? ""
              return {
                task_id: child.id,
                parentID: parent.id,
                faculty: input.faculty,
                status: final?.error
                  ? ("failed" as const)
                  : final?.finish === "stop" && output.trim()
                    ? ("returned" as const)
                    : ("incomplete" as const),
                output: final?.error ? `${final.error.message}\n${output}` : output,
                execution: executionSummary(turn, admitted.id),
              }
            }).pipe(
              Effect.mapError((error) =>
                error instanceof Tool.Failure
                  ? error
                  : new Tool.Failure({ message: `Child task failed: ${error.message}`, error }),
              ),
            ),
        }),
      })
      .pipe(Effect.orDie)
  }),
)

export const node = makeGlobalNode({
  name: "tool/task",
  layer,
  deps: [ApplicationTools.node, SessionV2.node, LocationServiceMap.node],
})
