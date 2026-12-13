import { batch, createEffect, mapArray, onCleanup, onMount, Show, type ParentProps } from "solid-js"
import { createStore, produce, reconcile } from "solid-js/store"
import { SyncContext, type useSync } from "./sync"
import { useData } from "./data"
import { useSDK } from "./sdk"
import { useProject } from "./project"
import { useKV } from "./kv"
import { usePermission } from "./permission"
import { useExit } from "./exit"
import { useTuiStartup } from "./runtime"
import { useNativeEvent } from "./event"
import { useOptionalToast } from "../ui/toast"
import { errorMessage } from "../util/error"
import { NativeSession } from "../util/native-session"

/** Existing renderers consume presentation DTOs; production state and execution are native. */
export function NativeSyncProvider(props: ParentProps) {
  const data = useData()
  const sdk = useSDK()
  const project = useProject()
  const kv = useKV()
  const permission = usePermission()
  const exit = useExit()
  const toast = useOptionalToast()
  const startup = useTuiStartup()
  const events = useNativeEvent()
  const [store, setStore] = createStore<ReturnType<typeof useSync>["data"]>({
    status: "loading",
    provider: [],
    provider_default: {},
    provider_next: { all: [], default: {}, connected: [] },
    console_state: { consoleManagedProviders: [], switchableOrgCount: 0 },
    capabilities: { experimentalBackgroundSubagents: false },
    provider_auth: {},
    config: {},
    agent: [],
    faculty: [],
    faculty_env: {},
    command: [],
    session: [],
    session_status: {},
    session_diff: {},
    todo: {},
    message: {},
    part: {},
    permission: {},
    question: {},
    lsp: [],
    mcp: {},
    mcp_resource: {},
    formatter: [],
    vcs: undefined,
  })
  const syncing = new Map<string, Promise<void>>()
  const approving = new Set<string>()
  let activePollCount = 0
  const inScope = (info: NonNullable<ReturnType<typeof data.session.get>>) =>
    info.location.workspaceID === project.workspace.current() &&
    (kv.get("session_directory_filter_enabled", true)
      ? info.location.directory === project.instance.directory()
      : info.projectID === project.project())

  createEffect(() => {
    const ref = { directory: project.instance.directory(), workspaceID: project.workspace.current() }
    const providers = NativeSession.providers(
      data.location.provider.list(ref) ?? [],
      data.location.model.list(ref) ?? [],
    )
    batch(() => {
      setStore("provider", reconcile(providers))
      setStore("provider_next", reconcile({ all: providers, default: {}, connected: providers.map((item) => item.id) }))
      setStore("agent", reconcile((data.location.agent.list(ref) ?? []).map(NativeSession.agent)))
      setStore("faculty", reconcile((data.location.faculty.list(ref) ?? []).map(NativeSession.faculty)))
      setStore(
        "command",
        reconcile(
          (data.location.command.list(ref) ?? []).map((item) => ({
            ...item,
            hints: [],
            template: item.template,
            model: item.model ? `${item.model.providerID}/${item.model.id}` : undefined,
          })),
        ),
      )
    })
  })

  createEffect(() => {
    setStore(
      "session",
      reconcile(
        data.session
          .list()
          .filter(inScope)
          .map(NativeSession.info)
          .toSorted((a, b) => a.id.localeCompare(b.id)),
      ),
    )
  })

  // A streaming delta only invalidates the projection of its own transcript.
  const projectTimelines = mapArray(
    () => Object.keys(data.data.session.message),
    (sessionID) => {
      let partIDs: string[] = []
      createEffect(() => {
        const info = data.session.get(sessionID)
        const timeline = data.session.message.list(sessionID)
        if (!info || !timeline) return

        const projected = NativeSession.messages(info, timeline.toReversed())
        const removed = partIDs.filter((id) => !(id in projected.part))
        partIDs = Object.keys(projected.part)
        batch(() => {
          setStore("message", sessionID, reconcile(projected.message))
          for (const [id, parts] of Object.entries(projected.part)) setStore("part", id, reconcile(parts))
          if (removed.length > 0)
            setStore(
              "part",
              produce((draft) => removed.forEach((id) => delete draft[id])),
            )
        })
      })
      onCleanup(() => {
        setStore(
          produce((draft) => {
            delete draft.message[sessionID]
            for (const id of partIDs) delete draft.part[id]
          }),
        )
      })
      return sessionID
    },
  )
  createEffect(projectTimelines)

  createEffect(() => {
    const next = Object.fromEntries(
      Object.entries(data.data.session.permission).map(([id, rows]) => [id, rows.map(NativeSession.permission)]),
    )
    setStore("permission", reconcile(next))
  })

  createEffect(() => {
    const next = Object.fromEntries(
      Object.entries(data.data.session.question).map(([id, rows]) => [
        id,
        rows.map((row) => ({ ...row, questions: row.questions.map((q) => ({ ...q, options: [...q.options] })) })),
      ]),
    )
    setStore("question", reconcile(next))
  })

  createEffect(() => {
    if (permission.mode !== "full-access") return
    for (const [sessionID, rows] of Object.entries(data.data.session.permission)) {
      const info = data.session.get(sessionID)
      if (!info || !inScope(info)) continue
      for (const request of rows) {
        if (approving.has(request.id)) continue
        approving.add(request.id)
        void sdk.client.v2.session.permission
          .reply({ sessionID, requestID: request.id, reply: "once" }, { throwOnError: true })
          .catch((error: unknown) => console.error("Failed to approve native permission", error))
      }
    }
    for (const id of approving)
      if (!Object.values(data.data.session.permission).some((rows) => rows.some((row) => row.id === id)))
        approving.delete(id)
  })

  async function refreshActive() {
    const response = await sdk.client.v2.session.active({ throwOnError: true })
    const becameIdle: string[] = []
    // Plugin completion follows ownership, not individual provider-step endings.
    for (const [id, status] of Object.entries(store.session_status)) {
      if (status.type !== "busy" || id in response.data.data) continue
      if (id in data.data.session.message) becameIdle.push(id)
      const session = data.session.get(id)
      sdk.event.emit("event", {
        directory: session?.location.directory ?? sdk.directory ?? "global",
        workspace: session?.location.workspaceID,
        payload: {
          id: `compat-idle-${id}`,
          type: "session.status",
          properties: { sessionID: id, status: { type: "idle" } },
        },
      })
    }
    setStore(
      "session_status",
      reconcile(Object.fromEntries(Object.keys(response.data.data).map((id) => [id, { type: "busy" as const }]))),
    )
    for (const id of becameIdle) {
      void result.session.sync(id).catch((error: unknown) => console.error("Failed to sync idle session", error))
    }
    activePollCount += 1
    if (activePollCount % 2 !== 0) return
    const watchIDs = new Set<string>()
    for (const id of Object.keys(response.data.data)) {
      if (id in data.data.session.message) watchIDs.add(id)
    }
    for (const [id, rows] of Object.entries(store.question)) {
      if (rows.length > 0 && id in data.data.session.message) watchIDs.add(id)
    }
    for (const [id, rows] of Object.entries(store.permission)) {
      if (rows.length > 0 && id in data.data.session.message) watchIDs.add(id)
    }
    if (watchIDs.size === 0) return
    await Promise.allSettled(
      [...watchIDs].map(async (id) => {
        const previousQuestionIDs = new Set((store.question[id] ?? []).map((row) => row.id))
        await Promise.all([data.session.question.refresh(id), data.session.permission.refresh(id)])
        const hasNewQuestion = (data.data.session.question[id] ?? []).some((row) => !previousQuestionIDs.has(row.id))
        if (hasNewQuestion) await data.session.message.refresh(id)
      }),
    )
  }

  const result: ReturnType<typeof useSync> = {
    data: store,
    set: setStore,
    get status() {
      return store.status
    },
    get ready() {
      return startup.skipInitialLoading || store.status !== "loading"
    },
    get path() {
      return project.instance.path()
    },
    session: {
      get(id) {
        return store.session.find((item) => item.id === id)
      },
      query() {
        return kv.get("session_directory_filter_enabled", true)
          ? { directory: project.instance.directory(), workspace: project.workspace.current() }
          : { project: project.project(), workspace: project.workspace.current() }
      },
      async refresh() {
        const versions = data.session.versions()
        const list = await NativeSession.list(sdk.client, result.session.query())
        batch(() => list.forEach((info) => data.session.put(info, versions[info.id] ?? 0)))
      },
      status(id) {
        return store.session_status[id]?.type === "busy" ? "working" : "idle"
      },
      sync(id) {
        const pending = syncing.get(id)
        if (pending) return pending
        const task = Promise.all([
          data.session.refresh(id),
          data.session.message.refresh(id),
          data.session.permission.refresh(id),
          data.session.question.refresh(id),
          refreshActive(),
        ])
          .then(() => {})
          .finally(() => syncing.delete(id))
        syncing.set(id, task)
        return task
      },
    },
    async bootstrap(input = {}) {
      const task = async () => {
        await project.syncNative({ directory: project.instance.directory(), workspaceID: project.workspace.current() })
        const ref = { directory: project.instance.directory(), workspaceID: project.workspace.current() }
        await Promise.all([
          data.location.agent.refresh(ref),
          data.location.faculty.refresh(ref),
          data.location.model.refresh(ref),
          data.location.provider.refresh(ref),
          data.location.command.refresh(ref),
          result.session.refresh(),
          refreshActive(),
        ])
        setStore("status", "complete")
        void Promise.allSettled(
          (data.location.faculty.list(ref) ?? [])
            .filter((faculty) => faculty.environments.length > 0)
            .map((faculty) => result.refreshFacultyEnv(faculty.name, ref.workspaceID)),
        ).then((rows) =>
          rows.forEach((row) => {
            if (row.status === "rejected") console.error("Failed to refresh Faculty environment status", row.reason)
          }),
        )
      }
      await task()
        .catch(async () => {
          await new Promise<void>((resolve) => setTimeout(resolve, 250))
          await task()
        })
        .catch((error: unknown) => {
          if (input.fatal === false) throw error
          if (store.status !== "loading") {
            toast?.show({
              variant: "error",
              title: "Runtime refresh failed",
              message: errorMessage(error),
              duration: 6000,
            })
            return
          }
          exit(error)
        })
    },
    async refreshFacultyEnv(name, workspace) {
      const response = await sdk.client.v2.faculty.env(
        {
          name,
          location: {
            directory: project.instance.directory(),
            workspace,
          },
        },
        { throwOnError: true },
      )
      setStore("faculty_env", name, response.data.data)
    },
  }

  onMount(() => {
    void result.bootstrap()
    const unsubscribe = events.subscribe((event) => {
      if (!data.session.tracksEvent(event)) return
      if (event.type === "session.next.step.started") setStore("session_status", event.data.sessionID, { type: "busy" })
      if (event.type === "server.connected")
        void Promise.all([
          result.bootstrap({ fatal: false }),
          ...Object.keys(data.data.session.message).map((id) => result.session.sync(id)),
        ]).catch((error: unknown) => console.error("Failed to restore native TUI after reconnect", error))
      if (event.type === "todo.updated") setStore("todo", event.data.sessionID, reconcile(event.data.todos))
      if (event.type === "session.next.step.ended" || event.type === "session.next.step.failed")
        void data.session
          .refresh(event.data.sessionID)
          .catch((error: unknown) => console.error("Failed to refresh completed session", error))
    })
    // Active ownership is process-local; transcript completion does not tell us whether queued work remains.
    const polling = { pending: false }
    const timer = setInterval(() => {
      if (polling.pending) return
      polling.pending = true
      void refreshActive()
        .catch((error: unknown) => console.error("Failed to refresh native session ownership", error))
        .finally(() => {
          polling.pending = false
        })
    }, 1000)
    onCleanup(() => {
      clearInterval(timer)
      unsubscribe()
    })
  })

  return (
    <Show when={result.ready}>
      <SyncContext.Provider value={result}>{props.children}</SyncContext.Provider>
    </Show>
  )
}
