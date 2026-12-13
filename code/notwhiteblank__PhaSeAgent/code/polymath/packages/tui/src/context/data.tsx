import type {
  AgentV2Info,
  CommandV2Info,
  FacultyMetadata,
  IntegrationInfo,
  LocationRef,
  ModelV2Info,
  PermissionSavedInfo,
  PermissionV2Request,
  ProviderV2Info,
  QuestionV2Request,
  ReferenceInfo,
  SessionMessage,
  SessionMessageAssistant,
  SessionMessageAssistantReasoning,
  SessionMessageAssistantText,
  SessionMessageAssistantTool,
  SessionV2Info,
  SkillV2Info,
  V2Event,
} from "@polymath-ai/sdk/v2"
import { createStore, produce } from "solid-js/store"
import { createSimpleContext } from "./helper"
import { useSDK } from "./sdk"
import { useNativeEvent } from "./event"
import { createSignal, onCleanup, onMount, useContext } from "solid-js"
import { KVContext } from "./kv"
import { ProjectContext } from "./project"

type LocationData = {
  agent?: AgentV2Info[]
  faculty?: FacultyMetadata[]
  command?: CommandV2Info[]
  integration?: IntegrationInfo[]
  model?: ModelV2Info[]
  provider?: ProviderV2Info[]
  reference?: ReferenceInfo[]
  skill?: SkillV2Info[]
}

type InfoPatch = Partial<Pick<SessionV2Info, "title" | "faculty" | "agent" | "model" | "revert">>
type ContentEnd = Extract<
  V2Event,
  { type: "session.next.text.ended" | "session.next.reasoning.ended" | "session.next.tool.input.ended" }
>

type Data = {
  session: {
    info: Record<string, SessionV2Info>
    message: Record<string, SessionMessage[]>
    permission: Record<string, PermissionV2Request[]>
    question: Record<string, QuestionV2Request[]>
  }
  project: {
    permission: Record<string, PermissionSavedInfo[]>
  }
  location: Record<string, LocationData>
}

function locationKey(location: LocationRef) {
  return JSON.stringify([location.directory, location.workspaceID])
}

function locationQuery(ref?: LocationRef) {
  return ref ? { directory: ref.directory, workspace: ref.workspaceID } : undefined
}

export const { use: useData, provider: DataProvider } = createSimpleContext({
  name: "Data",
  init: () => {
    const [store, setStore] = createStore<Data>({
      session: {
        info: {},
        message: {},
        permission: {},
        question: {},
      },
      project: {
        permission: {},
      },
      location: {},
    })

    const sdk = useSDK()
    const events = useNativeEvent()
    const kv = useContext(KVContext)
    const project = useContext(ProjectContext)
    const lifecycle = { disposed: false }
    onCleanup(() => {
      lifecycle.disposed = true
    })
    const [defaultLocation, setDefaultLocation] = createSignal<LocationRef>({
      directory: sdk.directory ?? process.cwd(),
    })

    const infoChanges = new Map<
      string,
      { version: number; fields: Map<string, { version: number; patch: InfoPatch }> }
    >()
    const removed = new Set<string>()
    const generations = new Map<string, number>()
    const seen = new Set<string>()
    const ends = new Map<string, Map<string, ContentEnd>>()
    const closed = new Map<string, Set<string>>()
    const hydration = {
      message: new Map<string, { task: Promise<void>; touched: Set<string>; dirty: boolean }>(),
      permission: new Map<string, { task: Promise<void>; touched: Set<string> }>(),
      question: new Map<string, { task: Promise<void>; touched: Set<string> }>(),
    }

    function patchInfo(sessionID: string, patch: InfoPatch) {
      const entry = infoChanges.get(sessionID) ?? {
        version: 0,
        fields: new Map<string, { version: number; patch: InfoPatch }>(),
      }
      entry.version++
      for (const key of Object.keys(patch))
        entry.fields.set(key, { version: entry.version, patch: { [key]: patch[key as keyof InfoPatch] } })
      infoChanges.set(sessionID, entry)
      if (store.session.info[sessionID]) setStore("session", "info", sessionID, patch)
    }

    function contentKey(messageID: string, contentID: string, type: "text" | "reasoning" | "tool") {
      return JSON.stringify([messageID, contentID, type])
    }

    function closeContent(sessionID: string, key: string) {
      const values = closed.get(sessionID) ?? new Set<string>()
      values.add(key)
      closed.set(sessionID, values)
    }

    const message = {
      update(sessionID: string, fn: (messages: SessionMessage[]) => void) {
        setStore(
          "session",
          "message",
          produce((draft) => {
            fn((draft[sessionID] ??= []))
          }),
        )
      },
      prepend(messages: SessionMessage[], item: SessionMessage) {
        if (messages.some((existing) => existing.id === item.id)) return
        messages.unshift(item)
      },
      activeAssistant(messages: SessionMessage[]) {
        const item = messages.find((item) => item.type === "assistant" && item.time.completed === undefined)
        return item?.type === "assistant" ? item : undefined
      },
      assistant(messages: SessionMessage[], messageID: string) {
        const item = messages.find((item) => item.type === "assistant" && item.id === messageID)
        return item?.type === "assistant" ? item : undefined
      },
      activeShell(messages: SessionMessage[], callID: string) {
        const item = messages.find((item) => item.type === "shell" && item.callID === callID)
        return item?.type === "shell" ? item : undefined
      },
      latestTool(assistant: SessionMessageAssistant | undefined, callID?: string) {
        return assistant?.content.findLast(
          (item): item is SessionMessageAssistantTool =>
            item.type === "tool" && (callID === undefined || item.id === callID),
        )
      },
      latestText(assistant: SessionMessageAssistant | undefined, textID: string) {
        return assistant?.content.findLast(
          (item): item is SessionMessageAssistantText => item.type === "text" && item.id === textID,
        )
      },
      latestReasoning(assistant: SessionMessageAssistant | undefined, reasoningID: string) {
        return assistant?.content.findLast(
          (item): item is SessionMessageAssistantReasoning => item.type === "reasoning" && item.id === reasoningID,
        )
      },
    }

    function tracksEvent(event: V2Event) {
      if (!event.location || !("sessionID" in event.data) || typeof event.data.sessionID !== "string") return true
      const directory = project?.instance.directory() || defaultLocation().directory
      const workspaceID = project ? project.workspace.current() : defaultLocation().workspaceID
      if (event.location.directory === directory && event.location.workspaceID === workspaceID) return true
      const id = event.data.sessionID
      if (id in store.session.info || hydration.message.has(id)) return true
      const projectID = project?.project()
      return (
        projectID !== undefined &&
        kv?.get("session_directory_filter_enabled", true) === false &&
        event.location.workspaceID === workspaceID &&
        (event.type === "session.created" || event.type === "session.updated") &&
        event.data.info?.projectID === projectID
      )
    }

    function handleEvent(event: V2Event) {
      if (seen.has(event.id) || !tracksEvent(event)) return
      seen.add(event.id)
      if (seen.size > 4096) seen.delete(seen.values().next().value!)
      if ("sessionID" in event.data && typeof event.data.sessionID === "string") {
        const sessionID = event.data.sessionID
        const id =
          "assistantMessageID" in event.data
            ? event.data.assistantMessageID
            : "messageID" in event.data
              ? event.data.messageID
              : undefined
        if (typeof id === "string") hydration.message.get(sessionID)?.touched.add(id)
      }
      switch (event.type) {
        case "session.created":
        case "session.updated":
          removed.delete(event.data.sessionID)
          void result.session
            .refresh(event.data.sessionID)
            .catch((error: unknown) => console.error("Failed to refresh native session", error))
          break
        case "session.deleted":
          removed.add(event.data.sessionID)
          generations.set(event.data.sessionID, (generations.get(event.data.sessionID) ?? 0) + 1)
          infoChanges.delete(event.data.sessionID)
          ends.delete(event.data.sessionID)
          closed.delete(event.data.sessionID)
          setStore(
            "session",
            produce((draft) => {
              delete draft.info[event.data.sessionID]
              delete draft.message[event.data.sessionID]
              delete draft.permission[event.data.sessionID]
              delete draft.question[event.data.sessionID]
            }),
          )
          break
        case "permission.v2.asked":
          hydration.permission.get(event.data.sessionID)?.touched.add(event.data.id)
          setStore("session", "permission", event.data.sessionID, (rows = []) => [
            ...rows.filter((row) => row.id !== event.data.id),
            event.data,
          ])
          break
        case "permission.v2.replied":
          hydration.permission.get(event.data.sessionID)?.touched.add(event.data.requestID)
          setStore("session", "permission", event.data.sessionID, (rows = []) =>
            rows.filter((row) => row.id !== event.data.requestID),
          )
          break
        case "question.v2.asked":
          hydration.question.get(event.data.sessionID)?.touched.add(event.data.id)
          setStore("session", "question", event.data.sessionID, (rows = []) => [
            ...rows.filter((row) => row.id !== event.data.id),
            event.data,
          ])
          break
        case "question.v2.replied":
        case "question.v2.rejected":
          hydration.question.get(event.data.sessionID)?.touched.add(event.data.requestID)
          setStore("session", "question", event.data.sessionID, (rows = []) =>
            rows.filter((row) => row.id !== event.data.requestID),
          )
          break
        case "session.next.revert.staged":
        case "session.next.revert.cleared":
        case "session.next.revert.committed":
          patchInfo(event.data.sessionID, {
            revert: event.type === "session.next.revert.staged" ? event.data.revert : undefined,
          })
          if (event.type === "session.next.revert.committed")
            generations.set(event.data.sessionID, (generations.get(event.data.sessionID) ?? 0) + 1)
          void Promise.all([
            result.session.refresh(event.data.sessionID),
            result.session.message.refresh(event.data.sessionID),
          ])
          break
        case "catalog.updated":
          void Promise.all([
            result.location.model.refresh(event.location),
            result.location.provider.refresh(event.location),
          ]).catch((error: unknown) => console.error("Failed to refresh native integration metadata", error))
          break
        case "session.next.agent.switched":
          patchInfo(event.data.sessionID, { agent: event.data.agent })
          message.update(event.data.sessionID, (draft) => {
            message.prepend(draft, {
              id: event.data.messageID,
              type: "agent-switched",
              agent: event.data.agent,
              time: { created: event.data.timestamp },
            })
          })
          break
        case "session.next.model.switched":
          patchInfo(event.data.sessionID, { model: event.data.model })
          message.update(event.data.sessionID, (draft) => {
            message.prepend(draft, {
              id: event.data.messageID,
              type: "model-switched",
              model: event.data.model,
              time: { created: event.data.timestamp },
            })
          })
          break
        case "session.next.title.changed":
          patchInfo(event.data.sessionID, { title: event.data.title })
          break
        case "session.next.faculty.selected":
          patchInfo(event.data.sessionID, { faculty: event.data.faculty })
          break
        case "session.next.handoff.started":
          patchInfo(event.data.sessionID, { faculty: event.data.handoff.to })
          break
        case "session.next.handoff.completed":
          void result.session.message
            .refresh(event.data.sessionID)
            .catch((error: unknown) => console.error("Failed to refresh native history", error))
          break
        case "session.next.prompted": {
          if (event.data.prompt.faculty !== undefined)
            patchInfo(event.data.sessionID, { faculty: event.data.prompt.faculty })
          if (event.data.prompt.model !== undefined) patchInfo(event.data.sessionID, { model: event.data.prompt.model })
          message.update(event.data.sessionID, (draft) => {
            message.prepend(draft, {
              id: event.data.messageID,
              type: "user",
              text: event.data.prompt.text,
              files: event.data.prompt.files,
              agents: event.data.prompt.agents,
              faculty: event.data.prompt.faculty,
              model: event.data.prompt.model,
              time: { created: event.data.timestamp },
            })
          })
          break
        }
        case "session.next.prompt.admitted":
          break
        case "session.next.context.updated":
          message.update(event.data.sessionID, (draft) => {
            message.prepend(draft, {
              id: event.data.messageID,
              type: "system",
              text: event.data.text,
              time: { created: event.data.timestamp },
            })
          })
          break
        case "session.next.synthetic":
          message.update(event.data.sessionID, (draft) => {
            message.prepend(draft, {
              id: event.data.messageID,
              type: "synthetic",
              sessionID: event.data.sessionID,
              text: event.data.text,
              time: { created: event.data.timestamp },
            })
          })
          break
        case "session.next.shell.started":
          message.update(event.data.sessionID, (draft) => {
            message.prepend(draft, {
              id: event.data.messageID,
              type: "shell",
              callID: event.data.callID,
              command: event.data.command,
              output: "",
              time: { created: event.data.timestamp },
            })
          })
          break
        case "session.next.shell.ended":
          message.update(event.data.sessionID, (draft) => {
            const match = message.activeShell(draft, event.data.callID)
            if (!match) return
            match.output = event.data.output
            match.time.completed = event.data.timestamp
          })
          break
        case "session.next.step.started":
          message.update(event.data.sessionID, (draft) => {
            if (draft.some((message) => message.id === event.data.assistantMessageID)) return
            const currentAssistant = message.activeAssistant(draft)
            if (currentAssistant) currentAssistant.time.completed = event.data.timestamp
            message.prepend(draft, {
              id: event.data.assistantMessageID,
              type: "assistant",
              agent: event.data.agent,
              model: event.data.model,
              content: [],
              snapshot: event.data.snapshot ? { start: event.data.snapshot } : undefined,
              time: { created: event.data.timestamp },
            })
          })
          break
        case "session.next.step.ended":
          message.update(event.data.sessionID, (draft) => {
            const currentAssistant = message.assistant(draft, event.data.assistantMessageID)
            if (!currentAssistant) return
            currentAssistant.time.completed = event.data.timestamp
            currentAssistant.finish = event.data.finish
            currentAssistant.cost = event.data.cost
            currentAssistant.tokens = event.data.tokens
            if (event.data.snapshot || event.data.files)
              currentAssistant.snapshot = {
                ...currentAssistant.snapshot,
                end: event.data.snapshot,
                files: event.data.files,
              }
          })
          break
        case "session.next.step.failed":
          message.update(event.data.sessionID, (draft) => {
            const currentAssistant = message.assistant(draft, event.data.assistantMessageID)
            if (!currentAssistant) return
            currentAssistant.time.completed = event.data.timestamp
            currentAssistant.finish = "error"
            currentAssistant.error = event.data.error
          })
          break
        case "session.next.text.started":
          message.update(event.data.sessionID, (draft) => {
            const assistant = message.assistant(draft, event.data.assistantMessageID)
            if (message.latestText(assistant, event.data.textID)) return
            assistant?.content.push({
              type: "text",
              id: event.data.textID,
              text: "",
            })
          })
          break
        case "session.next.text.delta":
          if (
            closed.get(event.data.sessionID)?.has(contentKey(event.data.assistantMessageID, event.data.textID, "text"))
          )
            break
          message.update(event.data.sessionID, (draft) => {
            const match = message.latestText(message.assistant(draft, event.data.assistantMessageID), event.data.textID)
            if (match) match.text += event.data.delta
          })
          break
        case "session.next.text.ended": {
          const values = ends.get(event.data.sessionID) ?? new Map<string, ContentEnd>()
          values.set(contentKey(event.data.assistantMessageID, event.data.textID, "text"), event)
          ends.set(event.data.sessionID, values)
          closeContent(event.data.sessionID, contentKey(event.data.assistantMessageID, event.data.textID, "text"))
          message.update(event.data.sessionID, (draft) => {
            const match = message.latestText(message.assistant(draft, event.data.assistantMessageID), event.data.textID)
            if (match) match.text = event.data.text
          })
          break
        }
        case "session.next.tool.input.started":
          message.update(event.data.sessionID, (draft) => {
            const assistant = message.assistant(draft, event.data.assistantMessageID)
            if (message.latestTool(assistant, event.data.callID)) return
            assistant?.content.push({
              type: "tool",
              id: event.data.callID,
              name: event.data.name,
              time: { created: event.data.timestamp },
              state: { status: "pending", input: "" },
            })
          })
          break
        case "session.next.tool.input.delta":
          if (
            closed.get(event.data.sessionID)?.has(contentKey(event.data.assistantMessageID, event.data.callID, "tool"))
          )
            break
          message.update(event.data.sessionID, (draft) => {
            const match = message.latestTool(message.assistant(draft, event.data.assistantMessageID), event.data.callID)
            if (match?.state.status === "pending") match.state.input += event.data.delta
          })
          break
        case "session.next.tool.input.ended": {
          const values = ends.get(event.data.sessionID) ?? new Map<string, ContentEnd>()
          values.set(contentKey(event.data.assistantMessageID, event.data.callID, "tool"), event)
          ends.set(event.data.sessionID, values)
          closeContent(event.data.sessionID, contentKey(event.data.assistantMessageID, event.data.callID, "tool"))
          message.update(event.data.sessionID, (draft) => {
            const match = message.latestTool(message.assistant(draft, event.data.assistantMessageID), event.data.callID)
            if (match?.state.status === "pending") match.state.input = event.data.text
          })
          break
        }
        case "session.next.tool.called":
          message.update(event.data.sessionID, (draft) => {
            const match = message.latestTool(message.assistant(draft, event.data.assistantMessageID), event.data.callID)
            if (!match) return
            match.time.ran = event.data.timestamp
            match.provider = event.data.provider
            match.state = { status: "running", input: event.data.input, structured: {}, content: [] }
          })
          break
        case "session.next.tool.progress":
          message.update(event.data.sessionID, (draft) => {
            const match = message.latestTool(message.assistant(draft, event.data.assistantMessageID), event.data.callID)
            if (match?.state.status !== "running") return
            match.state.structured = event.data.structured
            match.state.content = [...event.data.content]
          })
          break
        case "session.next.tool.success":
          message.update(event.data.sessionID, (draft) => {
            const match = message.latestTool(message.assistant(draft, event.data.assistantMessageID), event.data.callID)
            if (match?.state.status !== "running") return
            match.state = {
              status: "completed",
              input: match.state.input,
              structured: event.data.structured,
              content: [...event.data.content],
              outputPaths: event.data.outputPaths,
              result: event.data.result,
            }
            match.provider = {
              executed: event.data.provider.executed || match.provider?.executed === true,
              metadata: match.provider?.metadata,
              resultMetadata: event.data.provider.metadata,
            }
            match.time.completed = event.data.timestamp
          })
          break
        case "session.next.tool.failed":
          message.update(event.data.sessionID, (draft) => {
            const match = message.latestTool(message.assistant(draft, event.data.assistantMessageID), event.data.callID)
            if (!match || (match.state.status !== "pending" && match.state.status !== "running")) return
            match.state = {
              status: "error",
              error: event.data.error,
              input: typeof match.state.input === "string" ? {} : match.state.input,
              structured: match.state.status === "running" ? match.state.structured : {},
              content: match.state.status === "running" ? match.state.content : [],
              result: event.data.result,
            }
            match.provider = {
              executed: event.data.provider.executed || match.provider?.executed === true,
              metadata: match.provider?.metadata,
              resultMetadata: event.data.provider.metadata,
            }
            match.time.completed = event.data.timestamp
          })
          break
        case "session.next.reasoning.started":
          message.update(event.data.sessionID, (draft) => {
            const assistant = message.assistant(draft, event.data.assistantMessageID)
            if (message.latestReasoning(assistant, event.data.reasoningID)) return
            assistant?.content.push({
              type: "reasoning",
              id: event.data.reasoningID,
              text: "",
              providerMetadata: event.data.providerMetadata,
              time: { created: event.data.timestamp },
            })
          })
          break
        case "session.next.reasoning.delta":
          if (
            closed
              .get(event.data.sessionID)
              ?.has(contentKey(event.data.assistantMessageID, event.data.reasoningID, "reasoning"))
          )
            break
          message.update(event.data.sessionID, (draft) => {
            const match = message.latestReasoning(
              message.assistant(draft, event.data.assistantMessageID),
              event.data.reasoningID,
            )
            if (match) match.text += event.data.delta
          })
          break
        case "session.next.reasoning.ended": {
          const values = ends.get(event.data.sessionID) ?? new Map<string, ContentEnd>()
          values.set(contentKey(event.data.assistantMessageID, event.data.reasoningID, "reasoning"), event)
          ends.set(event.data.sessionID, values)
          closeContent(
            event.data.sessionID,
            contentKey(event.data.assistantMessageID, event.data.reasoningID, "reasoning"),
          )
          message.update(event.data.sessionID, (draft) => {
            const match = message.latestReasoning(
              message.assistant(draft, event.data.assistantMessageID),
              event.data.reasoningID,
            )
            if (match) {
              match.text = event.data.text
              match.time = { created: match.time?.created ?? event.data.timestamp, completed: event.data.timestamp }
              if (event.data.providerMetadata !== undefined) match.providerMetadata = event.data.providerMetadata
            }
          })
          break
        }
        case "session.next.retried":
        case "session.next.compaction.started":
        case "session.next.compaction.delta":
          break
        case "session.next.compaction.ended":
          message.update(event.data.sessionID, (draft) => {
            message.prepend(draft, {
              id: event.data.messageID,
              type: "compaction",
              reason: event.data.reason,
              summary: event.data.text,
              recent: event.data.recent,
              time: { created: event.data.timestamp },
            })
          })
          break
        case "reference.updated":
          void result.location.reference
            .refresh()
            .catch((error: unknown) => console.error("Failed to refresh native references", error))
          break
        case "integration.updated":
          void Promise.all([
            result.location.integration.refresh(event.location),
            result.location.model.refresh(event.location),
            result.location.provider.refresh(event.location),
          ]).catch((error: unknown) => console.error("Failed to refresh native integration metadata", error))
          break
      }
    }

    onMount(() => {
      const unsub = events.subscribe(handleEvent)
      onCleanup(unsub)
    })

    const result = {
      data: store,
      session: {
        tracksEvent,
        list() {
          return Object.values(store.session.info)
        },
        versions() {
          return Object.fromEntries([...infoChanges].map(([id, entry]) => [id, entry.version]))
        },
        put(info: SessionV2Info, version = infoChanges.get(info.id)?.version ?? 0) {
          if (removed.has(info.id)) return
          const changes = [...(infoChanges.get(info.id)?.fields.values() ?? [])]
            .filter((entry) => entry.version > version)
            .reduce((patch, entry) => ({ ...patch, ...entry.patch }), {})
          setStore("session", "info", info.id, { ...info, ...changes })
        },
        get(sessionID: string) {
          return store.session.info[sessionID]
        },
        async refresh(sessionID: string) {
          const version = infoChanges.get(sessionID)?.version ?? 0
          const generation = generations.get(sessionID) ?? 0
          const response = await sdk.client.v2.session.get({ sessionID }, { throwOnError: true })
          if (generation !== (generations.get(sessionID) ?? 0)) return
          result.session.put(response.data.data, version)
        },
        message: {
          list(sessionID: string) {
            return store.session.message[sessionID]
          },
          refresh(sessionID: string): Promise<void> {
            const pending = hydration.message.get(sessionID)
            if (pending) {
              pending.dirty = true
              return pending.task
            }
            const entry = { touched: new Set<string>(), dirty: false, task: Promise.resolve() }
            entry.task = (async () => {
              do {
                entry.dirty = false
                entry.touched.clear()
                const generation = generations.get(sessionID) ?? 0
                const incoming: SessionMessage[] = []
                let cursor: string | undefined
                do {
                  const response = await sdk.client.v2.session.messages(
                    {
                      sessionID,
                      limit: 200,
                      ...(cursor ? { cursor } : { order: "desc" }),
                    },
                    { throwOnError: true },
                  )
                  incoming.push(...response.data.data)
                  cursor = response.data.data.length === 200 ? response.data.cursor.next : undefined
                } while (cursor)
                if (removed.has(sessionID)) return
                if (generation !== (generations.get(sessionID) ?? 0)) {
                  entry.dirty = true
                  continue
                }
                const live = store.session.message[sessionID] ?? []
                const values = incoming.map((snapshot) => {
                  const current = entry.touched.has(snapshot.id)
                    ? live.find((item) => item.id === snapshot.id)
                    : undefined
                  if (snapshot.type !== "assistant") return current ?? snapshot
                  const content = snapshot.content.map((item) => {
                    const key = contentKey(snapshot.id, item.id, item.type)
                    const end = ends.get(sessionID)?.get(key)
                    const active =
                      current?.type === "assistant"
                        ? current.content.find((part) => part.id === item.id && part.type === item.type)
                        : undefined
                    if (item.type === "text" || item.type === "reasoning") {
                      // Only full-value Ended boundaries are projected into SQLite; streamed fragments are live-only.
                      if (item.text || snapshot.time.completed !== undefined) closeContent(sessionID, key)
                      const text = end?.data.text ?? (item.text || (active?.type === item.type ? active.text : ""))
                      return {
                        ...item,
                        text,
                        ...(item.type === "reasoning" && end?.type === "session.next.reasoning.ended"
                          ? {
                              providerMetadata: end.data.providerMetadata ?? item.providerMetadata,
                              time: {
                                created:
                                  active?.type === "reasoning"
                                    ? (active.time?.created ?? item.time?.created ?? end.data.timestamp)
                                    : (item.time?.created ?? end.data.timestamp),
                                completed: end.data.timestamp,
                              },
                            }
                          : {}),
                      }
                    }
                    if (item.state.status === "completed" || item.state.status === "error") return item
                    if (active?.type === "tool" && active.state.status !== "pending") return active
                    if (item.state.status === "pending") {
                      if (item.state.input) closeContent(sessionID, key)
                      return {
                        ...item,
                        state: {
                          ...item.state,
                          input:
                            end?.data.text ??
                            (item.state.input ||
                              (active?.type === "tool" && active.state.status === "pending" ? active.state.input : "")),
                        },
                      }
                    }
                    return active ?? item
                  })
                  if (current?.type !== "assistant") return { ...snapshot, content }
                  return {
                    ...snapshot,
                    ...current,
                    time: {
                      ...snapshot.time,
                      ...current.time,
                      completed: current.time.completed ?? snapshot.time.completed,
                    },
                    content: [
                      ...content,
                      ...current.content.filter(
                        (part) => !content.some((item) => item.id === part.id && item.type === part.type),
                      ),
                    ],
                  }
                })
                setStore("session", "message", sessionID, [
                  ...live.filter(
                    (item) => entry.touched.has(item.id) && !incoming.some((snapshot) => snapshot.id === item.id),
                  ),
                  ...values,
                ])
              } while (entry.dirty)
            })().finally(() => hydration.message.delete(sessionID))
            hydration.message.set(sessionID, entry)
            return entry.task
          },
        },
        permission: {
          list(sessionID: string) {
            return store.session.permission[sessionID]
          },
          refresh(sessionID: string): Promise<void> {
            const pending = hydration.permission.get(sessionID)
            if (pending) return pending.task
            const touched = new Set<string>()
            const task = (async () => {
              const response = await sdk.client.v2.session.permission.list({ sessionID }, { throwOnError: true })
              if (removed.has(sessionID)) return
              setStore("session", "permission", sessionID, [
                ...response.data.data.filter((row) => !touched.has(row.id)),
                ...(store.session.permission[sessionID] ?? []).filter((row) => touched.has(row.id)),
              ])
            })().finally(() => hydration.permission.delete(sessionID))
            hydration.permission.set(sessionID, { task, touched })
            return task
          },
        },
        question: {
          list(sessionID: string) {
            return store.session.question[sessionID]
          },
          refresh(sessionID: string): Promise<void> {
            const pending = hydration.question.get(sessionID)
            if (pending) return pending.task
            const touched = new Set<string>()
            const task = (async () => {
              const response = await sdk.client.v2.session.question.list({ sessionID }, { throwOnError: true })
              if (removed.has(sessionID)) return
              setStore("session", "question", sessionID, [
                ...response.data.data.filter((row) => !touched.has(row.id)),
                ...(store.session.question[sessionID] ?? []).filter((row) => touched.has(row.id)),
              ])
            })().finally(() => hydration.question.delete(sessionID))
            hydration.question.set(sessionID, { task, touched })
            return task
          },
        },
      },
      project: {
        permission: {
          list(projectID: string) {
            return store.project.permission[projectID]
          },
          async refresh(projectID: string) {
            const result = await sdk.client.v2.permission.saved.list({ projectID }, { throwOnError: true })
            setStore("project", "permission", projectID, result.data.data)
          },
        },
      },
      location: {
        default() {
          return defaultLocation()
        },
        async refresh(ref?: LocationRef) {
          const response = await sdk.client.v2.location.get({ location: locationQuery(ref) }, { throwOnError: true })
          if (lifecycle.disposed) return
          const location = response.data
          const key = locationKey(location)
          if (!store.location[key]) setStore("location", key, {})
          if (!ref) setDefaultLocation({ directory: location.directory, workspaceID: location.workspaceID })
        },
        agent: {
          list(location?: LocationRef) {
            return store.location[locationKey(location ?? defaultLocation())]?.agent
          },
          async refresh(ref?: LocationRef) {
            const result = await sdk.client.v2.agent.list({ location: locationQuery(ref) }, { throwOnError: true })
            if (lifecycle.disposed) return
            const key = locationKey(result.data.location)
            setStore("location", key, "agent", result.data.data)
          },
        },
        faculty: {
          list(location?: LocationRef) {
            return store.location[locationKey(location ?? defaultLocation())]?.faculty
          },
          async refresh(ref?: LocationRef) {
            const result = await sdk.client.v2.faculty.list({ location: locationQuery(ref) }, { throwOnError: true })
            if (lifecycle.disposed) return
            const key = locationKey(result.data.location)
            setStore("location", key, "faculty", result.data.data)
          },
        },
        command: {
          list(location?: LocationRef) {
            return store.location[locationKey(location ?? defaultLocation())]?.command
          },
          async refresh(ref?: LocationRef) {
            const result = await sdk.client.v2.command.list({ location: locationQuery(ref) }, { throwOnError: true })
            if (lifecycle.disposed) return
            const key = locationKey(result.data.location)
            setStore("location", key, "command", result.data.data)
          },
        },
        integration: {
          list(location?: LocationRef) {
            return store.location[locationKey(location ?? defaultLocation())]?.integration
          },
          async refresh(ref?: LocationRef) {
            const result = await sdk.client.v2.integration.list(
              { location: locationQuery(ref) },
              { throwOnError: true },
            )
            if (lifecycle.disposed) return
            const key = locationKey(result.data.location)
            setStore("location", key, "integration", result.data.data)
          },
        },
        model: {
          list(location?: LocationRef) {
            return store.location[locationKey(location ?? defaultLocation())]?.model
          },
          async refresh(ref?: LocationRef) {
            const result = await sdk.client.v2.model.list({ location: locationQuery(ref) }, { throwOnError: true })
            if (lifecycle.disposed) return
            const key = locationKey(result.data.location)
            setStore("location", key, "model", result.data.data)
          },
        },
        provider: {
          list(location?: LocationRef) {
            return store.location[locationKey(location ?? defaultLocation())]?.provider
          },
          async refresh(ref?: LocationRef) {
            const result = await sdk.client.v2.provider.list({ location: locationQuery(ref) }, { throwOnError: true })
            if (lifecycle.disposed) return
            const key = locationKey(result.data.location)
            setStore("location", key, "provider", result.data.data)
          },
        },
        reference: {
          list(location?: LocationRef) {
            return store.location[locationKey(location ?? defaultLocation())]?.reference
          },
          async refresh(ref?: LocationRef) {
            const result = await sdk.client.v2.reference.list({ location: locationQuery(ref) }, { throwOnError: true })
            if (lifecycle.disposed) return
            const key = locationKey(result.data.location)
            setStore("location", key, "reference", result.data.data)
          },
        },
        skill: {
          list(location?: LocationRef) {
            return store.location[locationKey(location ?? defaultLocation())]?.skill
          },
          async refresh(ref?: LocationRef) {
            const result = await sdk.client.v2.skill.list({ location: locationQuery(ref) }, { throwOnError: true })
            if (lifecycle.disposed) return
            const key = locationKey(result.data.location)
            setStore("location", key, "skill", result.data.data)
          },
        },
      },
    }

    onMount(() => {
      void Promise.allSettled([
        result.location.refresh(),
        result.location.agent.refresh(),
        result.location.faculty.refresh(),
        result.location.integration.refresh(),
        result.location.model.refresh(),
        result.location.provider.refresh(),
        result.location.reference.refresh(),
        result.location.command.refresh(),
        result.location.skill.refresh(),
      ]).then((settled) => {
        for (const failure of settled.filter((item) => item.status === "rejected"))
          console.error("Failed to refresh default location data", failure.reason)
      })
    })

    return result
  },
})
