export * as SessionCompaction from "./compaction"

import { LLM, LLMError, LLMEvent, Message, type LLMRequest, type Model } from "@polymath-ai/llm"
import { DateTime, Effect, Stream } from "effect"
import type { Config } from "../config"
import type { EventV2 } from "../event"
import { SessionEvent } from "./event"
import { SessionMessage } from "./message"
import { SessionSchema } from "./schema"
import { Token } from "../util/token"
import { CompactionRequests } from "./compaction-requests"

const DEFAULT_BUFFER = 20_000
const DEFAULT_KEEP_TOKENS = 15_000
const SUMMARY_OUTPUT_TOKENS = 32_000
const SUMMARY_TEMPLATE = `Output exactly the Markdown structure shown inside <template> and keep the section order unchanged. Do not include the <template> tags in your response.
<template>
## Objective
- [one or two brief sentences describing what the user is trying to accomplish]

## Requirements
- [user constraints, required analyses and scope boundaries, including changes and cancellations]

## Decisions
- [method choices, their reasons, applicability, and rejected alternatives that matter for continuation]

## Work State
### Completed
- [finished work, verified facts, or changes made; otherwise "(none)"]

### Active
- [current work, partial changes, or investigation state; otherwise "(none)"]

### Blocked
- [blockers, failing commands, or unknowns; otherwise "(none)"]

## Next Move
1. [immediate concrete action, or "(none)"]
2. [next action if known, or "(none)"]

## Important Details
- [constraints/preferences, decisions and why, important facts/assumptions, exact context needed to continue, or "(none)"]

## Relevant Files
- [file or directory path: why it matters, or "(none)"]
</template>

Rules:
- Keep every section, even when empty.
- Use terse bullets, not prose paragraphs.
- Write Objective, Work State and Next Move before supporting details. Reserve enough output for every section.
- Preserve active session/job IDs, checkpoint and result paths, completed versus pending units, blockers and the next concrete action.
- Put large tables, matrices, sequences and repeated numeric results in referenced artifacts; do not copy them into memory.
- A successful shell wrapper is not proof of a completed calculation. Keep partial, interrupted and unverified work explicit.
- Keep the summary concise without omitting unfinished branches, unresolved questions, or method prerequisites. Do not impose an arbitrary item count or discard work just because it has not been started.
- For every required branch, preserve whether it is completed, active, not started, blocked, cancelled, or inapplicable, and why. An unstarted method is not automatically out of scope.
- Preserve exact critical file paths, symbols, commands, error strings, URLs, and identifiers when known.
- Do not mention the summary process or that context was compacted.`
const SUMMARY_UPDATE_INSTRUCTIONS = `The <prior-summary> summarizes everything that happened before the <conversation>. Construct a new summary that combines both. The <prior-summary> is discarded after this: anything you do not carry into the new summary is lost.

When combining:
- Carry forward objectives, constraints, user directives, decisions, and parallel workstreams from the <prior-summary> even when the <conversation> does not mention them. Drop only what is finished and no longer needed.
- The <conversation> is more recent than the <prior-summary>. Where they conflict, the conversation wins: state the corrected fact and drop the old claim.
- Add new progress, decisions, constraints, and context from the conversation.
- Move completed work from "Active" to "Completed".
- If a blocker has been resolved, update the summary to reflect that while keeping any details still needed to continue the work.
- Update "Objective" and "Next Move" to reflect the current work state.`

type Entry = {
  readonly seq: number
  readonly message: SessionMessage.Message
}

type Settings = {
  readonly auto: boolean
  readonly buffer: number
  readonly tokens: number
}

type Dependencies = {
  readonly events: EventV2.Interface
  readonly llm: {
    readonly stream: (request: LLMRequest) => Stream.Stream<LLMEvent, LLMError>
  }
  readonly config: readonly Config.Entry[]
}

type Input = {
  readonly sessionID: SessionSchema.ID
  readonly entries: readonly Entry[]
  readonly model: Model
  readonly request: LLMRequest
}

const estimate = (value: unknown) => Token.estimate(JSON.stringify(value))

const truncate = (value: string, limit?: number) => {
  if (limit === undefined || value.length <= limit) return value
  const half = Math.floor(limit / 2)
  return `${value.slice(0, half)}\n[${value.length - 2 * half} characters omitted]\n${value.slice(-half)}`
}

export const serializeToolContent = (
  content: SessionMessage.ToolStateCompleted["content"],
  structured?: SessionMessage.ToolStateCompleted["structured"],
) =>
  content.length === 0 && structured !== undefined
    ? JSON.stringify(structured)
    : content
        .map((item) =>
          item.type === "text"
            ? item.text
            : `[Attached ${item.mime}${item.name === undefined ? "" : `: ${item.name}`}]`,
        )
        .join("\n")

const serialize = (message: SessionMessage.Message, toolLimit?: number) => {
  if (message.type === "user") {
    const files = message.files?.map((file) => `[Attached ${file.mime}: ${file.name ?? file.uri}]`) ?? []
    return [`[User]: ${message.text}`, ...files].join("\n")
  }
  if (message.type === "assistant") {
    return message.content
      .flatMap((part) => {
        if (part.type === "text") return [`[Assistant]: ${part.text}`]
        if (part.type === "reasoning") return []
        const input = typeof part.state.input === "string" ? part.state.input : JSON.stringify(part.state.input)
        if (part.state.status === "completed")
          return [
            `[Assistant tool call]: ${part.name}(${input})`,
            `[Tool result]: ${truncate(serializeToolContent(part.state.content, part.state.structured), toolLimit)}`,
          ]
        if (part.state.status === "error")
          return [`[Assistant tool call]: ${part.name}(${input})`, `[Tool error]: ${part.state.error.message}`]
        return [`[Assistant tool call]: ${part.name}(${input})`]
      })
      .join("\n")
  }
  if (message.type === "system") return `[System update]: ${message.text}`
  if (message.type === "synthetic") return `[Synthetic context]: ${message.text}`
  if (message.type === "shell") return `[Shell]: ${message.command}\n${truncate(message.output, toolLimit)}`
  return ""
}

const settings = (documents: readonly Config.Entry[]) => {
  const configured = documents
    .filter((entry): entry is Config.Document => entry.type === "document")
    .flatMap((entry) => (entry.info.compaction ? [entry.info.compaction] : []))
  return configured.reduce<Settings>(
    (result, current) => ({
      auto: current.auto ?? result.auto,
      buffer: current.buffer ?? result.buffer,
      tokens: current.keep?.tokens ?? result.tokens,
    }),
    { auto: true, buffer: DEFAULT_BUFFER, tokens: DEFAULT_KEEP_TOKENS },
  )
}

const select = (
  conversation: readonly string[],
  tokens: number,
): { readonly head: string; readonly recent: string } | undefined => {
  if (conversation.length === 0) return
  let total = 0
  let split = conversation.length
  for (let index = conversation.length - 1; index >= 0; index--) {
    const next = total + Token.estimate(conversation[index])
    if (next > tokens) break
    total = next
    split = index
  }
  return {
    head: conversation.slice(0, split).join("\n\n"),
    recent: conversation.slice(split).join("\n\n"),
  }
}

export const buildPrompt = (input: {
  readonly previousSummary?: string
  readonly context: readonly string[]
  readonly handoff?: {
    readonly from?: string
    readonly to: string
    readonly targetDescription?: string
    readonly targetContextNeeds?: string
    readonly targetEnvironmentNames?: readonly string[]
  }
}) => {
  const conversation = `Here is the conversation so far:\n\n<conversation>\n${input.context.join("\n\n")}\n</conversation>`
  const base = !input.previousSummary
    ? [
        conversation,
        "Create a new anchored summary from the conversation history in the <conversation> tags above so another coding agent can continue the work.",
        SUMMARY_TEMPLATE,
      ]
    : [
        conversation,
        `Here is the summary of the conversation before the <conversation> above:\n\n<prior-summary>\n${input.previousSummary}\n</prior-summary>`,
        SUMMARY_UPDATE_INSTRUCTIONS,
        SUMMARY_TEMPLATE,
      ]
  if (!input.handoff) return base.join("\n\n")
  const from = input.handoff.from ?? "(none)"
  const description = input.handoff.targetDescription ?? ""
  const needs = input.handoff.targetContextNeeds ?? ""
  const environments = input.handoff.targetEnvironmentNames ?? []
  return [
    ...base,
    `The session is about to switch from faculty "${from}" to "${input.handoff.to}".${description ? ` ${description}` : ""} In addition to the standard summary, structure the output as a handoff briefing covering: objectives, key results and evidence, artifact file paths, open issues, and information the target faculty needs to continue: ${needs || "(none specified)"}.${environments.length > 0 ? ` The target faculty's declared environments are: ${environments.join(", ")}. The handoff briefing must include the line "目标 faculty 环境：" listing each environment name and its expected install status.` : ""}`,
  ].join("\n\n")
}

const SUMMARY_SECTIONS = [
  "## Objective",
  "## Work State",
  "### Completed",
  "### Active",
  "### Blocked",
  "## Next Move",
  "## Important Details",
  "## Relevant Files",
] as const

/** Structure validation detects missing/truncated state, not factual correctness. */
export const summaryProblems = (text: string) => {
  const lines = text.trim().split(/\r?\n/)
  const problems: string[] = []
  let previous = -1
  for (const heading of SUMMARY_SECTIONS) {
    const index = lines.indexOf(heading)
    if (index < 0) problems.push(`missing:${heading}`)
    else {
      if (index <= previous) problems.push(`order:${heading}`)
      // Work State is a container; every other heading needs actual content.
      if (
        heading !== "## Work State" &&
        !lines
          .slice(index + 1)
          .find((line) => line.trim())
          ?.match(/^(?:- |\d+\. )\S/)
      )
        problems.push(`empty:${heading}`)
      previous = index
    }
  }
  return problems
}

export const make = (dependencies: Dependencies) => {
  const config = settings(dependencies.config)
  const compactAfterOverflow = Effect.fn("SessionCompaction.compactAfterOverflow")(function* (input: Input) {
    const context = input.model.route.defaults.limits?.context
    if (context === undefined || context <= 0) return false
    const output = input.request.generation?.maxTokens ?? input.model.route.defaults.limits?.output ?? 0
    const lastAssistantSeq = input.entries.findLast((entry) => entry.message.type === "assistant")?.seq ?? -1
    const pendingHost = input.entries.find(
      (entry) => entry.seq > lastAssistantSeq && entry.message.type === "system" && entry.message.source === "host",
    )
    // A new host correction must reach a provider turn as a System message before
    // compaction can turn it into historical context. Preserve its entire suffix.
    const entries = pendingHost
      ? input.entries.filter((entry) => entry.message.type === "compaction" || entry.seq < pendingHost.seq)
      : input.entries
    const previousSummary = entries.find((entry) => entry.message.type === "compaction")?.message
    const userRequests = CompactionRequests.collect(
      entries.map((entry) => entry.message),
      Math.max(config.tokens, Math.min(32_000, Math.floor(context / 10))),
    )
    const summaryOutput = Math.min(
      output || SUMMARY_OUTPUT_TOKENS,
      SUMMARY_OUTPUT_TOKENS,
      Math.max(1_024, Math.floor(context / 10)),
    )
    // Preserve complete tool outputs whenever the request fits. Shorten only to make room for the summary.
    let prepared: { selected: { head: string; recent: string }; summaryPrompt: string } | undefined
    for (const toolLimit of [undefined, 16_000, 8_000, 2_000]) {
      const selected = select(
        entries
          .filter((entry) => entry.message.type !== "compaction")
          .map((entry) => serialize(entry.message, toolLimit))
          .filter(Boolean),
        config.tokens,
      )
      if (!selected || (selected.head.length === 0 && previousSummary?.type !== "compaction")) return false
      const summaryPrompt = buildPrompt({
        previousSummary: previousSummary?.type === "compaction" ? previousSummary.summary : undefined,
        context: [
          CompactionRequests.render(userRequests.filter((request) => !selected.head.includes(request.text))),
          previousSummary?.type === "compaction" ? previousSummary.recent : "",
          selected.head,
        ].filter(Boolean),
      })
      if (Token.estimate(summaryPrompt) <= context - summaryOutput) {
        prepared = { selected, summaryPrompt }
        break
      }
    }
    if (!prepared) return false
    const { selected, summaryPrompt } = prepared
    const messageID = SessionMessage.ID.create()
    yield* dependencies.events.publish(SessionEvent.Compaction.Started, {
      sessionID: input.sessionID,
      messageID,
      timestamp: yield* DateTime.now,
      reason: "auto",
    })

    let summary = ""
    const attempts: {
      attempt: number
      durationMS: number
      chars: number
      finishReason: string
      outputTokens?: number
      inputTokens?: number
      reasoningTokens?: number
      maxOutputTokens: number
      problems: string[]
    }[] = []
    // A single repair attempt is bounded. Invalid output never replaces existing memory.
    for (let attempt = 1; attempt <= 2; attempt++) {
      const started = performance.now()
      const chunks: string[] = []
      let failed = false
      let finishReason = "missing"
      let outputTokens: number | undefined
      let inputTokens: number | undefined
      let reasoningTokens: number | undefined
      const repair =
        attempt === 1
          ? ""
          : `\n\nThe previous attempt was rejected (${attempts[0].problems.join(", ")}). Recreate the full template concisely from the source above. Do not copy numeric tables. Finish every section within the output budget.`
      if (Token.estimate(summaryPrompt + repair) > context - summaryOutput) break
      const summarized = yield* dependencies.llm
        .stream(
          LLM.request({
            model: input.model,
            http: input.request.http,
            messages: [Message.user(summaryPrompt + repair)],
            tools: [],
            generation: { maxTokens: summaryOutput },
          }),
        )
        .pipe(
          Stream.runForEach((event) => {
            if (LLMEvent.is.providerError(event)) failed = true
            if (LLMEvent.is.textDelta(event)) chunks.push(event.text)
            if (LLMEvent.is.finish(event)) finishReason = event.reason
            if ("usage" in event && event.usage) {
              outputTokens = event.usage.outputTokens ?? outputTokens
              inputTokens = event.usage.inputTokens ?? inputTokens
              reasoningTokens = event.usage.reasoningTokens ?? reasoningTokens
            }
            return Effect.void
          }),
          Effect.as(true),
          Effect.catchTag("LLM.Error", () => Effect.succeed(false)),
        )
      const candidate = chunks.join("")
      const problems = summaryProblems(candidate)
      if (!summarized || failed) problems.push("provider_error")
      if (finishReason !== "stop") problems.push(`finish:${finishReason}`)
      attempts.push({
        attempt,
        durationMS: Math.round(performance.now() - started),
        chars: candidate.length,
        finishReason,
        outputTokens,
        inputTokens,
        reasoningTokens,
        maxOutputTokens: summaryOutput,
        problems,
      })
      // Log metadata only: no prompts, generated summaries, credentials or reasoning.
      yield* Effect.logInfo("compaction.attempt", { sessionID: input.sessionID, messageID, ...attempts.at(-1) })
      if (problems.length === 0) {
        summary = candidate
        break
      }
      if (!summarized || failed) break
    }
    if (!summary) {
      yield* Effect.logWarning("compaction.rejected_existing_context_preserved", {
        sessionID: input.sessionID,
        messageID,
        attempts: attempts.length,
      })
      return false
    }
    yield* dependencies.events.publish(
      SessionEvent.Compaction.Ended,
      {
        sessionID: input.sessionID,
        messageID,
        timestamp: yield* DateTime.now,
        reason: "auto",
        text: summary,
        diagnostics: { attempts },
        recent: selected.recent,
        ...(pendingHost ? { boundarySeq: pendingHost.seq - 1 } : {}),
      },
      { metadata: { userRequests } },
    )
    return true
  })
  const compactIfNeeded = Effect.fn("SessionCompaction.compactIfNeeded")(function* (input: Input) {
    if (!config.auto) return false
    const context = input.model.route.defaults.limits?.context
    if (context === undefined || context <= 0) return false
    const output = input.request.generation?.maxTokens ?? input.model.route.defaults.limits?.output ?? 0
    if (
      estimate({ system: input.request.system, messages: input.request.messages, tools: input.request.tools }) <=
      context - Math.max(output, config.buffer)
    )
      return false
    return yield* compactAfterOverflow(input)
  })
  return {
    compactIfNeeded,
    compactAfterOverflow,
  }
}

/** Share the normal tail budget and serializer without publishing an automatic compaction. */
export const prepareHandoff = (input: {
  readonly entries: readonly Entry[]
  readonly config: readonly Config.Entry[]
  readonly policy: "carry" | "summarize" | "isolate"
  readonly target: NonNullable<Parameters<typeof buildPrompt>[0]["handoff"]>
}) => {
  const prior = input.entries.find((entry) => entry.message.type === "compaction")?.message
  const selected = select(
    [
      prior?.type === "compaction" ? prior.recent : "",
      ...input.entries.filter((entry) => entry.message.type !== "compaction").map((entry) => serialize(entry.message)),
    ].filter(Boolean),
    input.policy === "isolate" ? 0 : settings(input.config).tokens,
  )
  return {
    prompt: buildPrompt({
      previousSummary: prior?.type === "compaction" ? prior.summary : undefined,
      context: [
        input.policy === "isolate"
          ? ""
          : CompactionRequests.render(
              CompactionRequests.collect(
                input.entries.map((entry) => entry.message),
                settings(input.config).tokens,
              ),
            ),
        selected?.head || selected?.recent || "",
      ].filter(Boolean),
      handoff: input.target,
    }),
    recent: selected?.recent ?? "",
  }
}
