export * as Trace from "./trace"

import fs from "fs"
import os from "os"
import path from "path"
import { Context, Effect, Layer } from "effect"
import { SessionEvent } from "@polymath-ai/schema/session-event"
import { SessionID } from "@polymath-ai/schema/session-id"
import { ConfigPhaseagent } from "./config/phaseagent"
import { makeLocationNode } from "./effect/app-node"
import { EventV2 } from "./event"
import { Location } from "./location"
import { Sandbox } from "./sandbox"
import { PermissionV2 } from "./permission"
import { SessionStore } from "./session/store"

export type RunStatus = "running" | "completed" | "failed" | "stopped"
export type TraceMode = "project" | "scratch"

export interface SessionNode {
  readonly id: string
  readonly parentID?: string
  readonly agent?: string
  readonly faculty?: string
  readonly title?: string
  readonly status?: string
  readonly startedAt?: number
  readonly completedAt?: number
}

export interface ReasoningRecord {
  readonly id: string
  readonly sessionID: string
  readonly messageID?: string
  readonly text: string
  readonly tokens?: number
  readonly timestamp: number
}

export interface ToolIORecord {
  readonly callID: string
  readonly sessionID: string
  readonly messageID?: string
  readonly tool: string
  readonly workdir?: string
  readonly env?: string
  readonly input: unknown
  readonly output?: unknown
  readonly error?: string
  readonly exitCode?: number
  readonly startedAt: number
  readonly completedAt?: number
}

export interface PermissionDecisionRecord {
  readonly requestID: string
  readonly sessionID: string
  readonly action: string
  readonly resources: ReadonlyArray<string>
  readonly effect: "allow" | "deny" | "ask"
  readonly reply?: "once" | "always" | "reject"
  readonly reason?: string
  readonly mode?: Sandbox.Mode
  readonly timestamp: number
}

export interface TraceEvent {
  readonly id?: string
  readonly type: string
  readonly sessionID: string
  readonly timestamp: number
  readonly seq?: number
  readonly data: Record<string, unknown>
}

export interface RunMetadata {
  readonly id: string
  readonly tag?: string
  readonly title?: string
  readonly status: RunStatus
  readonly mode: TraceMode
  readonly sandboxMode?: Sandbox.Mode
  readonly projectID?: string
  readonly projectRoot?: string
  readonly rootSessionID: string
  readonly initialFaculty?: string
  readonly model?: string
  readonly prompt?: string
  readonly startedAt: number
  readonly updatedAt: number
  readonly completedAt?: number
  readonly envLock?: Record<string, unknown>
  readonly facultyHashes?: Record<string, string>
  readonly skillPaths?: ReadonlyArray<string>
}

export interface TraceStats {
  readonly durableEvents: number
  readonly sessions: number
  readonly toolCalls: number
  readonly toolErrors: number
  readonly reasoningParts: number
  readonly reasoningTokens: number
  readonly inputTokens: number
  readonly outputTokens: number
  readonly cacheReadTokens?: number
  readonly cacheWriteTokens?: number
  readonly modelUsage?: ReadonlyArray<TraceModelUsage>
  readonly permissionAsks: number
  readonly permissionDenies: number
}

interface TraceModelUsage {
  readonly sessionID: string
  readonly faculty?: string
  readonly model?: string
  readonly steps: number
  readonly input: number
  readonly output: number
  readonly reasoning: number
  readonly cacheRead: number
  readonly cacheWrite: number
}

export interface RunSnapshot {
  readonly run: RunMetadata
  readonly updatedAt: number
  readonly sessions: ReadonlyArray<SessionNode>
  readonly reasoning: ReadonlyArray<ReasoningRecord>
  readonly toolCalls: ReadonlyArray<ToolIORecord>
  readonly permissions: ReadonlyArray<PermissionDecisionRecord>
  readonly stats: TraceStats
}

export interface OpenArchiveInput {
  readonly runID: string
  readonly rootSessionID: string
  readonly projectRoot?: string
  readonly projectID?: string
  readonly scratch?: boolean
  readonly phaseagentHome?: string
  readonly tag?: string
  readonly title?: string
  readonly initialFaculty?: string
  readonly model?: string
  readonly prompt?: string
  readonly sandboxMode?: Sandbox.Mode
  readonly envLock?: Record<string, unknown>
  readonly facultyHashes?: Record<string, string>
  readonly skillPaths?: ReadonlyArray<string>
}

export interface ArchiveHandle {
  readonly runID: string
  readonly directory: string
  readonly recordEvent: (event: TraceEvent) => void
  readonly recordReasoning: (entry: ReasoningRecord) => void
  readonly recordToolIO: (entry: ToolIORecord) => void
  readonly recordPermission: (entry: PermissionDecisionRecord) => void
  readonly upsertSession: (node: SessionNode) => void
  readonly addTokens: (sessionID: string, model: string | undefined, usage: {
    readonly input?: number
    readonly output?: number
    readonly reasoning?: number
    readonly cacheRead?: number
    readonly cacheWrite?: number
  }) => void
  readonly updateRunMeta: (patch: Partial<Pick<RunMetadata, "prompt" | "model" | "initialFaculty" | "title">>) => void
  readonly snapshot: () => RunSnapshot
  readonly flushEvents: () => Promise<void>
  readonly flushMeta: () => Promise<void>
  readonly flush: () => Promise<void>
  readonly complete: (status: Exclude<RunStatus, "running">) => Promise<void>
}

const defaultPhaseagentHome = () =>
  process.env.PHASEAGENT_HOME ?? path.join(os.homedir(), ".local", "share", "phaseagent")

export function resolveTraceDirectory(input: {
  readonly runID: string
  readonly projectRoot?: string
  readonly scratch?: boolean
  readonly phaseagentHome?: string
}): string {
  if (input.scratch || !input.projectRoot) {
    const home = path.resolve(input.phaseagentHome ?? defaultPhaseagentHome())
    return path.join(home, "scratch-runs", input.runID)
  }
  return path.join(path.resolve(input.projectRoot), ".phaseagent", "traces", input.runID)
}

async function writeJsonAtomic(filePath: string, value: unknown, pretty = false): Promise<void> {
  const tempPath = `${filePath}.tmp`
  const serialized = pretty ? JSON.stringify(value, null, 2) : JSON.stringify(value)
  await fs.promises.writeFile(tempPath, serialized + "\n", "utf8")
  await fs.promises.rename(tempPath, filePath)
}

export function openArchive(input: OpenArchiveInput): ArchiveHandle {
  const directory = resolveTraceDirectory(input)
  fs.mkdirSync(directory, { recursive: true })

  const now = Date.now()
  const mode: TraceMode = input.scratch || !input.projectRoot ? "scratch" : "project"
  let runMeta: RunMetadata = {
    id: input.runID,
    tag: input.tag,
    title: input.title,
    status: "running",
    mode,
    sandboxMode: input.sandboxMode,
    projectID: input.projectID,
    projectRoot: input.projectRoot ? path.resolve(input.projectRoot) : undefined,
    rootSessionID: input.rootSessionID,
    initialFaculty: input.initialFaculty,
    model: input.model,
    prompt: input.prompt,
    startedAt: now,
    updatedAt: now,
    envLock: input.envLock,
    facultyHashes: input.facultyHashes,
    skillPaths: input.skillPaths,
  }

  const sessions = new Map<string, SessionNode>([
    [
      input.rootSessionID,
      {
        id: input.rootSessionID,
        faculty: input.initialFaculty,
        status: "running",
        startedAt: now,
      },
    ],
  ])
  const reasoningMap = new Map<string, ReasoningRecord>()
  const toolCallsMap = new Map<string, ToolIORecord>()
  const permissions: PermissionDecisionRecord[] = []

  let durableEvents = 0
  let inputTokens = 0
  let outputTokens = 0
  let reasoningTokens = 0
  let cacheReadTokens = 0
  let cacheWriteTokens = 0
  const modelUsage = new Map<string, TraceModelUsage>()

  const eventsFile = path.join(directory, "events.jsonl")
  if (!fs.existsSync(eventsFile)) {
    fs.writeFileSync(eventsFile, "", "utf8")
  }

  const snapshotFile = path.join(directory, "snapshot.json")
  if (fs.existsSync(snapshotFile)) {
    const previous = JSON.parse(fs.readFileSync(snapshotFile, "utf8")) as RunSnapshot
    runMeta = previous.run
    for (const node of previous.sessions) sessions.set(node.id, node)
    for (const entry of previous.reasoning) reasoningMap.set(entry.id, entry)
    for (const entry of previous.toolCalls)
      toolCallsMap.set(JSON.stringify([entry.sessionID, entry.messageID, entry.callID]), entry)
    permissions.push(...previous.permissions)
    durableEvents = previous.stats.durableEvents
    inputTokens = previous.stats.inputTokens
    outputTokens = previous.stats.outputTokens
    reasoningTokens = previous.stats.reasoningTokens
    cacheReadTokens = previous.stats.cacheReadTokens ?? 0
    cacheWriteTokens = previous.stats.cacheWriteTokens ?? 0
    for (const usage of previous.stats.modelUsage ?? [])
      modelUsage.set(JSON.stringify([usage.sessionID, usage.faculty, usage.model]), usage)
  }

  const pendingLines: string[] = []
  let writer = Promise.resolve()
  const enqueue = (write: () => Promise<void>) => {
    const next = writer.then(write)
    // Report the failing write to its caller and keep later writes observable.
    writer = next.catch(() => {})
    return next
  }
  const flushEvents = () => {
    if (pendingLines.length === 0) return writer
    return enqueue(async () => {
      const count = pendingLines.length
      if (count === 0) return
      await fs.promises.appendFile(eventsFile, pendingLines.join(""), "utf8")
      pendingLines.splice(0, count)
    })
  }

  const appendEventLine = (event: TraceEvent) => {
    durableEvents += 1
    const seq = event.seq ?? durableEvents
    pendingLines.push(JSON.stringify({ ...event, seq }) + "\n")
  }

  const buildSnapshot = (): RunSnapshot => {
    const toolList = Array.from(toolCallsMap.values())
    const toolErrors = toolList.filter(
      (item) => Boolean(item.error) || (item.exitCode !== undefined && item.exitCode !== 0),
    ).length
    const permissionAsks = permissions.filter((item) => item.effect === "ask").length
    const permissionDenies = permissions.filter((item) => item.effect === "deny" || item.reply === "reject").length
    return {
      run: runMeta,
      updatedAt: runMeta.updatedAt,
      sessions: Array.from(sessions.values()),
      reasoning: Array.from(reasoningMap.values()),
      toolCalls: toolList,
      permissions: [...permissions],
      stats: {
        durableEvents,
        sessions: sessions.size,
        toolCalls: toolList.length,
        toolErrors,
        reasoningParts: reasoningMap.size,
        reasoningTokens,
        inputTokens,
        outputTokens,
        cacheReadTokens,
        cacheWriteTokens,
        modelUsage: [...modelUsage.values()],
        permissionAsks,
        permissionDenies,
      },
    }
  }

  const flushMeta = () => {
    const writingEvents = flushEvents()
    const currentRun = runMeta
    return enqueue(async () => {
      await writingEvents
      await writeJsonAtomic(path.join(directory, "run.json"), currentRun, true)
    })
  }

  const flush = () => {
    const writingEvents = flushEvents()
    const snapshot = buildSnapshot()
    return enqueue(async () => {
      await writingEvents
      await writeJsonAtomic(path.join(directory, "run.json"), snapshot.run, true)
      await writeJsonAtomic(snapshotFile, snapshot, false)
    })
  }

  const updateRunMeta = (patch: Partial<Pick<RunMetadata, "prompt" | "model" | "initialFaculty" | "title">>) => {
    runMeta = {
      ...runMeta,
      ...(patch.prompt !== undefined && !runMeta.prompt ? { prompt: patch.prompt } : {}),
      ...(patch.model !== undefined && !runMeta.model ? { model: patch.model } : {}),
      ...(patch.initialFaculty !== undefined && !runMeta.initialFaculty ? { initialFaculty: patch.initialFaculty } : {}),
      ...(patch.title !== undefined && !runMeta.title ? { title: patch.title } : {}),
    }
  }

  const recordEvent = (event: TraceEvent) => {
    runMeta = { ...runMeta, updatedAt: event.timestamp }
    if (
      event.sessionID === runMeta.rootSessionID &&
      (event.type === SessionEvent.PromptAdmitted.type || event.type === SessionEvent.Step.Started.type)
    ) {
      runMeta = { ...runMeta, status: "running", completedAt: undefined }
    }
    appendEventLine(event)
  }

  const recordReasoning = (entry: ReasoningRecord) => {
    const existing = reasoningMap.get(entry.id)
    reasoningMap.set(entry.id, existing ? { ...existing, ...entry } : entry)
    reasoningTokens += (entry.tokens ?? 0) - (existing?.tokens ?? 0)
  }

  const recordToolIO = (entry: ToolIORecord) => {
    const key = JSON.stringify([entry.sessionID, entry.messageID, entry.callID])
    const existing = toolCallsMap.get(key)
    toolCallsMap.set(key, existing ? { ...existing, ...entry } : entry)
  }

  const recordPermission = (entry: PermissionDecisionRecord) => {
    permissions.push(entry)
  }

  const upsertSession = (node: SessionNode) => {
    const existing = sessions.get(node.id)
    sessions.set(node.id, existing ? { ...existing, ...node } : node)
  }

  const addTokens: ArchiveHandle["addTokens"] = (sessionID, model, usage) => {
    inputTokens += usage.input ?? 0
    outputTokens += usage.output ?? 0
    reasoningTokens += usage.reasoning ?? 0
    cacheReadTokens += usage.cacheRead ?? 0
    cacheWriteTokens += usage.cacheWrite ?? 0
    const faculty = sessions.get(sessionID)?.faculty
    const key = JSON.stringify([sessionID, faculty, model])
    const previous = modelUsage.get(key)
    modelUsage.set(key, {
      sessionID, faculty, model,
      steps: (previous?.steps ?? 0) + 1,
      input: (previous?.input ?? 0) + (usage.input ?? 0),
      output: (previous?.output ?? 0) + (usage.output ?? 0),
      reasoning: (previous?.reasoning ?? 0) + (usage.reasoning ?? 0),
      cacheRead: (previous?.cacheRead ?? 0) + (usage.cacheRead ?? 0),
      cacheWrite: (previous?.cacheWrite ?? 0) + (usage.cacheWrite ?? 0),
    })
  }

  const complete = (status: Exclude<RunStatus, "running">) => {
    const completedAt = Date.now()
    runMeta = { ...runMeta, status, completedAt, updatedAt: completedAt }
    return flush()
  }

  return {
    runID: input.runID,
    directory,
    recordEvent,
    recordReasoning,
    recordToolIO,
    recordPermission,
    upsertSession,
    addTokens,
    updateRunMeta,
    snapshot: buildSnapshot,
    flushEvents,
    flushMeta,
    flush,
    complete,
  }
}

export interface Interface {
  readonly open: (
    input: Omit<OpenArchiveInput, "projectRoot" | "projectID"> & { readonly scratch?: boolean },
  ) => Effect.Effect<ArchiveHandle>
}

export class Service extends Context.Service<Service, Interface>()("@polymath/Trace") {}

function asRecord(value: unknown): Record<string, unknown> | undefined {
  if (typeof value !== "object" || value === null || Array.isArray(value)) return undefined
  return value as Record<string, unknown>
}

function readString(record: Record<string, unknown> | undefined, key: string): string | undefined {
  const value = record?.[key]
  return typeof value === "string" ? value : undefined
}

const layer = Layer.effect(
  Service,
  Effect.gen(function* () {
    const location = yield* Location.Service
    const events = yield* EventV2.Service
    const projectRoot = yield* Effect.promise(() => ConfigPhaseagent.findProjectRoot(location.directory))
    const projectMeta = projectRoot
      ? yield* Effect.promise(() => ConfigPhaseagent.readProjectConfig(projectRoot))
      : undefined
    const sessions = yield* SessionStore.Service
    const archives = new Map<string, ArchiveHandle>()
    const activeModels = new Map<string, string>()
    const requests = new Map<string, PermissionDecisionRecord>()
    const tools = new Map<string, ToolIORecord>()
    const partials = new Map<
      string,
      {
        readonly sessionID: string
        readonly assistantMessageID?: string
        readonly kind: "reasoning" | "text" | "tool.input"
        readonly itemID: string
        text: string
      }
    >()
    const matchesLocation = (ref: Location.Ref) =>
      ref.directory === location.directory && ref.workspaceID === location.workspaceID

    const partialKey = (
      sessionID: string,
      assistantMessageID: string | undefined,
      kind: "reasoning" | "text" | "tool.input",
      itemID: string,
    ) => JSON.stringify([sessionID, assistantMessageID ?? "", kind, itemID])

    const flushSessionPartials = (targetSessionID: string | undefined, timestamp: number) => {
      for (const [key, entry] of partials) {
        if (targetSessionID !== undefined && entry.sessionID !== targetSessionID) continue
        partials.delete(key)
        if (!entry.text) continue
        const archive = archives.get(entry.sessionID)
        if (!archive) continue
        const eventType =
          entry.kind === "reasoning"
            ? "session.next.reasoning.partial"
            : entry.kind === "text"
              ? "session.next.text.partial"
              : "session.next.tool.input.partial"
        const payload: Record<string, unknown> = {
          sessionID: entry.sessionID,
          ...(entry.assistantMessageID ? { assistantMessageID: entry.assistantMessageID } : {}),
          ...(entry.kind === "reasoning" ? { reasoningID: entry.itemID } : {}),
          ...(entry.kind === "text" ? { textID: entry.itemID } : {}),
          ...(entry.kind === "tool.input" ? { callID: entry.itemID } : {}),
          text: entry.text,
          partial: true,
        }
        archive.recordEvent({ type: eventType, sessionID: entry.sessionID, timestamp, data: payload })
        if (entry.kind === "reasoning") {
          archive.recordReasoning({
            id: JSON.stringify([entry.sessionID, entry.assistantMessageID, entry.itemID]),
            sessionID: entry.sessionID,
            messageID: entry.assistantMessageID,
            text: entry.text,
            timestamp,
          })
        }
      }
    }

    const getOrOpenArchive = (sessionID: string, parentID?: string) => {
      const rootID = parentID ?? sessionID
      const archive =
        archives.get(rootID) ??
        openArchive({
          runID: rootID,
          rootSessionID: rootID,
          projectRoot,
          projectID: projectMeta?.project_id ?? location.project.id,
          scratch: !projectRoot,
          tag: process.env.PHASEAGENT_RUN_TAG?.trim() || undefined,
        })
      archives.set(rootID, archive)
      archives.set(sessionID, archive)
      return archive
    }

    const persist = (write: () => Promise<void>) =>
      Effect.tryPromise(write).pipe(
        Effect.catch((error) => Effect.logError("Failed to write PhaSeAgent trace", { error })),
      )

    const unsubscribe = yield* events.listen((event) =>
      Effect.gen(function* () {
        if (event.location && !matchesLocation(event.location)) return
        const data = asRecord(event.data)
        if (!data) return
        const info = asRecord(data.info)
        const sessionID = readString(data, "sessionID") ?? readString(info, "id")
        if (!sessionID) return

        const previous = archives.get(sessionID)
        const session = previous ? undefined : yield* sessions.get(SessionID.make(sessionID))
        if (!previous && !(session ? matchesLocation(session.location) : event.location)) return
        const parentID = session?.parentID ?? readString(info, "parentID") ?? readString(data, "parentID")
        const archive = previous ?? getOrOpenArchive(sessionID, parentID)
        const timestamp = Date.now()
        const assistantMessageID = readString(data, "assistantMessageID")

        // Coalesce live-only token fragments in memory; persist full *.ended events or interrupted *.partial tails.
        if (
          event.type === SessionEvent.Reasoning.Delta.type ||
          event.type === SessionEvent.Text.Delta.type ||
          event.type === SessionEvent.Tool.Input.Delta.type
        ) {
          const delta = readString(data, "delta")
          if (!delta) return
          const kind =
            event.type === SessionEvent.Reasoning.Delta.type
              ? "reasoning"
              : event.type === SessionEvent.Text.Delta.type
                ? "text"
                : "tool.input"
          const itemID =
            (kind === "reasoning"
              ? readString(data, "reasoningID")
              : kind === "text"
                ? readString(data, "textID")
                : readString(data, "callID")) ?? "default"
          const key = partialKey(sessionID, assistantMessageID, kind, itemID)
          const current = partials.get(key)
          if (current) {
            current.text += delta
            return
          }
          partials.set(key, { sessionID, assistantMessageID, kind, itemID, text: delta })
          return
        }

        if (event.type === SessionEvent.Reasoning.Ended.type) {
          const reasoningID = readString(data, "reasoningID") ?? "default"
          partials.delete(partialKey(sessionID, assistantMessageID, "reasoning", reasoningID))
        }
        if (event.type === SessionEvent.Text.Ended.type) {
          const textID = readString(data, "textID") ?? "default"
          partials.delete(partialKey(sessionID, assistantMessageID, "text", textID))
        }
        if (event.type === SessionEvent.Tool.Input.Ended.type || event.type === SessionEvent.Tool.Called.type) {
          const cid = readString(data, "callID") ?? "default"
          partials.delete(partialKey(sessionID, assistantMessageID, "tool.input", cid))
        }

        archive.recordEvent({ id: event.id, type: event.type, sessionID, timestamp, data })

        if (event.type === "session.created" || event.type === "session.updated" || session) {
          const resolvedFaculty = session?.faculty ?? readString(info, "faculty")
          const resolvedTitle = session?.title ?? readString(info, "title")
          archive.upsertSession({
            id: sessionID,
            parentID,
            agent: session?.agent ?? readString(info, "agent"),
            faculty: resolvedFaculty,
            title: resolvedTitle,
          })
          if (sessionID === archive.runID) {
            archive.updateRunMeta({ initialFaculty: resolvedFaculty, title: resolvedTitle })
          }
        }

        if (event.type === SessionEvent.PromptAdmitted.type && sessionID === archive.runID) {
          const promptObj = asRecord(data.prompt)
          const modelObj = asRecord(promptObj?.model)
          const providerID = readString(modelObj, "providerID")
          const modelID = readString(modelObj, "id")
          archive.updateRunMeta({
            prompt: readString(promptObj, "text"),
            initialFaculty: readString(promptObj, "faculty"),
            model: providerID && modelID ? `${providerID}/${modelID}` : modelID,
          })
        }

        if (event.type === SessionEvent.Step.Started.type) {
          const modelObj = asRecord(data.model)
          const providerID = readString(modelObj, "providerID")
          const modelID = readString(modelObj, "id")
          const model = providerID && modelID ? `${providerID}/${modelID}` : modelID
          if (model) activeModels.set(sessionID, model)
          if (sessionID === archive.runID) archive.updateRunMeta({ model })
        }

        if (event.type === SessionEvent.Step.Ended.type) {
          const tokens = asRecord(data.tokens)
          if (tokens) {
            const cache = asRecord(tokens.cache)
            archive.addTokens(sessionID, activeModels.get(sessionID), {
              input: typeof tokens.input === "number" ? tokens.input : undefined,
              output: typeof tokens.output === "number" ? tokens.output : undefined,
              reasoning: typeof tokens.reasoning === "number" ? tokens.reasoning : undefined,
              cacheRead: typeof cache?.read === "number" ? cache.read : undefined,
              cacheWrite: typeof cache?.write === "number" ? cache.write : undefined,
            })
          }
        }

        if (event.type === SessionEvent.Reasoning.Ended.type) {
          const reasoningID = readString(data, "reasoningID")
          const text = readString(data, "text")
          if (reasoningID && text !== undefined)
            archive.recordReasoning({
              id: JSON.stringify([sessionID, data.assistantMessageID, reasoningID]),
              sessionID,
              messageID: readString(data, "assistantMessageID"),
              text,
              timestamp,
            })
        }

        const callID = readString(data, "callID")
        if (callID && event.type === SessionEvent.Tool.Called.type) {
          const input = asRecord(data.input)
          const record = {
            callID,
            sessionID,
            messageID: readString(data, "assistantMessageID"),
            tool: readString(data, "tool") ?? "unknown",
            input: data.input,
            workdir: readString(input, "workdir"),
            env: readString(input, "env"),
            startedAt: timestamp,
          }
          tools.set(JSON.stringify([sessionID, data.assistantMessageID, callID]), record)
          archive.recordToolIO(record)
        }
        if (callID && (event.type === SessionEvent.Tool.Success.type || event.type === SessionEvent.Tool.Failed.type)) {
          const key = JSON.stringify([sessionID, data.assistantMessageID, callID])
          const original = tools.get(key)
          if (original) {
            const structured = asRecord(data.structured)
            archive.recordToolIO({
              ...original,
              output: data.result ?? data.content,
              error: data.error ? JSON.stringify(data.error) : undefined,
              exitCode: typeof structured?.exit === "number" ? structured.exit : undefined,
              completedAt: timestamp,
            })
            tools.delete(key)
          }
        }

        if (event.type === PermissionV2.DecisionEvent.type || event.type === PermissionV2.Event.Asked.type) {
          const requestID = readString(data, "requestID") ?? readString(data, "id")
          const action = readString(data, "action")
          if (requestID && action && !requests.has(requestID)) {
            const effect = data.effect === "allow" || data.effect === "deny" ? data.effect : "ask"
            const entry: PermissionDecisionRecord = {
              requestID,
              sessionID,
              action,
              resources: Array.isArray(data.resources)
                ? data.resources.filter((value): value is string => typeof value === "string")
                : [],
              effect,
              reason: readString(data, "reason"),
              mode: data.mode as Sandbox.Mode | undefined,
              timestamp,
            }
            if (effect === "ask") requests.set(requestID, entry)
            archive.recordPermission(entry)
          }
        }
        if (event.type === PermissionV2.Event.Replied.type) {
          const requestID = readString(data, "requestID")
          const entry = requestID ? requests.get(requestID) : undefined
          const reply = data.reply
          if (entry && (reply === "once" || reply === "always" || reply === "reject")) {
            requests.delete(entry.requestID)
            archive.recordPermission({ ...entry, effect: reply === "reject" ? "deny" : "allow", reply, timestamp })
          }
        }

        if (event.type === SessionEvent.Step.Failed.type) {
          flushSessionPartials(sessionID, timestamp)
          yield* persist(archive.flush)
          return
        }

        if (event.type === "session.idle" || event.type === "session.deleted") {
          activeModels.delete(sessionID)
          flushSessionPartials(sessionID, timestamp)
          const status =
            event.metadata?.status === "failed" || event.metadata?.status === "stopped"
              ? event.metadata.status
              : "completed"
          archive.upsertSession({ id: sessionID, status, completedAt: timestamp })
          yield* persist(sessionID === archive.runID ? () => archive.complete(status) : archive.flush)
          return
        }
        if (event.type === "session.created") {
          yield* persist(archive.flush)
          return
        }
        if (
          event.type === SessionEvent.PromptAdmitted.type ||
          event.type === SessionEvent.Step.Ended.type ||
          event.type === SessionEvent.Tool.Called.type ||
          event.type === SessionEvent.Tool.Success.type ||
          event.type === SessionEvent.Tool.Failed.type ||
          event.type === PermissionV2.Event.Asked.type ||
          event.type === PermissionV2.Event.Replied.type ||
          (event.type === PermissionV2.DecisionEvent.type && data.effect === "deny")
        )
          yield* persist(archive.flushMeta)
      }),
    )

    const flushLogs = () =>
      Effect.forEach(new Set(archives.values()), (archive) => persist(archive.flushEvents), {
        discard: true,
        concurrency: "unbounded",
      })
    const finalizeArchives = () =>
      Effect.sync(() => flushSessionPartials(undefined, Date.now())).pipe(
        Effect.andThen(
          Effect.forEach(new Set(archives.values()), (archive) => persist(archive.flush), {
            discard: true,
            concurrency: "unbounded",
          }),
        ),
      )
    yield* Effect.addFinalizer(() => unsubscribe.pipe(Effect.andThen(finalizeArchives())))
    yield* Effect.forever(Effect.sleep("250 millis").pipe(Effect.andThen(Effect.suspend(flushLogs)))).pipe(
      Effect.forkScoped,
    )

    return Service.of({
      open: Effect.fn("Trace.open")(function* (input) {
        const archive = openArchive({
          ...input,
          projectRoot: input.scratch ? undefined : (projectRoot ?? location.project.directory),
          projectID: input.scratch ? undefined : (projectMeta?.project_id ?? location.project.id),
        })
        archives.set(input.rootSessionID, archive)
        yield* persist(archive.flush)
        return archive
      }),
    })
  }),
)

export const node = makeLocationNode({
  service: Service,
  layer,
  deps: [Location.node, EventV2.node, SessionStore.node],
})
