import { createStore } from "solid-js/store"
import { createSimpleContext } from "./helper"
import { batch, createEffect, createMemo, on } from "solid-js"
import { useSync } from "./sync"
import { useEvent } from "./event"
import path from "path"
import { useTuiPaths } from "./runtime"
import { useArgs } from "./args"
import { useSDK } from "./sdk"
import { RGBA } from "@opentui/core"
import { readJson, writeJsonAtomic } from "../util/persistence"
import { useTheme } from "./theme"
import { useToast } from "../ui/toast"
import { useRoute } from "./route"
import { usePermission } from "./permission"
import type { FacultyMetadata } from "@polymath-ai/sdk/v2"
import { useData } from "./data"
import type { ToastOptions } from "../ui/toast"

type ToastInput = Omit<ToastOptions, "duration"> & { duration?: number }

export type LocalTheme = {
  secondary: RGBA
  accent: RGBA
  success: RGBA
  warning: RGBA
  primary: RGBA
  error: RGBA
  info: RGBA
}

export function parseModel(model: string) {
  const [providerID, ...rest] = model.split("/")
  return {
    providerID: providerID,
    modelID: rest.join("/"),
  }
}

export function recentModels(
  model: { providerID: string; modelID: string },
  recent: { providerID: string; modelID: string }[],
) {
  const seen = new Set<string>()
  return [model, ...recent]
    .filter((item) => {
      const key = `${item.providerID}/${item.modelID}`
      if (seen.has(key)) return false
      seen.add(key)
      return true
    })
    .slice(0, 10)
    .map((item) => ({ providerID: item.providerID, modelID: item.modelID }))
}

export function createFacultyContext<T extends Pick<FacultyMetadata, "name" | "hidden">>(
  faculties: () => T[],
  toast: { show: (opts: ToastInput) => void },
) {
  const [facultyStore, setFacultyStore] = createStore<{
    current: string | null | undefined
  }>({
    current: undefined,
  })
  return {
    list() {
      return faculties().filter((f) => !f.hidden)
    },
    current() {
      const name = facultyStore.current
      if (!name) return undefined
      return faculties().find((f) => f.name === name) ?? undefined
    },
    selection() {
      return facultyStore.current
    },
    restore(name: string | null | undefined) {
      setFacultyStore("current", name)
    },
    set(name: string | null) {
      if (name === null) {
        setFacultyStore("current", null)
        return
      }
      if (!faculties().some((f) => f.name === name)) {
        toast.show({
          variant: "warning",
          message: `Faculty not found: ${name}`,
          duration: 3000,
        })
        return
      }
      setFacultyStore("current", name)
    },
    move(direction: 1 | -1) {
      const items = this.list()
      const current = facultyStore.current
      const currentIndex = current ? items.findIndex((f) => f.name === current) : -1
      let next: number
      if (currentIndex === -1) {
        next = direction === 1 ? 0 : items.length - 1
      } else {
        next = currentIndex + direction
        if (next < 0) next = items.length - 1
        if (next >= items.length) next = 0
      }
      if (next >= 0 && next < items.length) {
        setFacultyStore("current", items[next].name)
      }
    },
  }
}

export type FacultyContext = ReturnType<typeof createFacultyContext>

export const { use: useLocal, provider: LocalProvider } = createSimpleContext({
  name: "Local",
  init: () => {
    const sync = useSync()
    const data = useData()
    const sdk = useSDK()
    const toast = useToast()
    const theme = useTheme().theme
    const route = useRoute()
    const paths = useTuiPaths()
    const args = useArgs()
    const event = useEvent()
    const permission = usePermission()

    const currentSession = createMemo(() =>
      route.data.type === "session" ? data.session.get(route.data.sessionID) : undefined,
    )
    const currentLocation = createMemo(() => currentSession()?.location ?? data.location.default())

    createEffect(
      on(
        () => (route.data.type === "session" ? route.data.sessionID : undefined),
        (sessionID) => {
          if (!sessionID || data.session.get(sessionID)) return
          void data.session
            .refresh(sessionID)
            .catch((error) =>
              toast.show({ variant: "error", message: error instanceof Error ? error.message : String(error) }),
            )
        },
      ),
    )
    createEffect(
      on(
        () => JSON.stringify([currentLocation().directory, currentLocation().workspaceID]),
        () => {
          const ref = currentLocation()
          void Promise.allSettled([
            data.location.agent.refresh(ref),
            data.location.faculty.refresh(ref),
            data.location.model.refresh(ref),
            data.location.provider.refresh(ref),
          ]).then((results) => {
            for (const failure of results.filter((item) => item.status === "rejected"))
              console.error("Failed to refresh session location selections", failure.reason)
          })
        },
      ),
    )

    function isModelValid(model: { providerID: string; modelID: string }) {
      return (
        data.location.model
          .list(currentLocation())
          ?.some((item) => item.enabled && item.providerID === model.providerID && item.id === model.modelID) === true
      )
    }

    function getFirstValidModel(...modelFns: (() => { providerID: string; modelID: string } | undefined)[]) {
      for (const modelFn of modelFns) {
        const model = modelFn()
        if (!model) continue
        if (isModelValid(model)) return model
      }
    }

    function createAgent() {
      const allAgents = createMemo(() =>
        (data.location.agent.list(currentLocation()) ?? []).map((item) => ({
          name: item.id,
          description: item.description,
          mode: item.mode,
          native: undefined,
          hidden: item.hidden,
          color: item.color,
          model: item.model ? { providerID: item.model.providerID, modelID: item.model.id } : undefined,
          variant: item.model?.variant,
          options: item.request.body,
          steps: item.steps,
        })),
      )
      const agents = createMemo(() => allAgents().filter((agent) => agent.mode !== "subagent" && !agent.hidden))
      const visibleAgents = createMemo(() => allAgents().filter((agent) => !agent.hidden))
      const [agentStore, setAgentStore] = createStore({
        current: undefined as string | undefined,
      })
      const colors = createMemo(() => [
        theme.secondary,
        theme.accent,
        theme.success,
        theme.warning,
        theme.primary,
        theme.error,
        theme.info,
      ])
      return {
        list() {
          return agents()
        },
        current() {
          return agents().find((x) => x.name === agentStore.current) ?? agents().at(0)
        },
        set(name: string) {
          if (!agents().some((x) => x.name === name))
            return toast.show({
              variant: "warning",
              message: `Agent not found: ${name}`,
              duration: 3000,
            })
          setAgentStore("current", name)
        },
        move(direction: 1 | -1) {
          batch(() => {
            const current = this.current()
            if (!current) return
            let next = agents().findIndex((x) => x.name === current.name) + direction
            if (next < 0) next = agents().length - 1
            if (next >= agents().length) next = 0
            const value = agents()[next]
            setAgentStore("current", value.name)
          })
        },
        color(name: string) {
          const index = visibleAgents().findIndex((x) => x.name === name)
          if (index === -1) return colors()[0]
          const agent = visibleAgents()[index]

          if (agent?.color) {
            const color = agent.color
            if (color.startsWith("#")) return RGBA.fromHex(color)
            // already validated by config, just satisfying TS here
            return theme[color as keyof typeof theme] as RGBA
          }
          return colors()[index % colors().length]
        },
      }
    }

    const agent = createAgent()
    const restoredAgent = { key: "" }
    createEffect(() => {
      const value = currentSession()?.agent
      const key = JSON.stringify([currentSession()?.id, value])
      if (key === restoredAgent.key || !value || args.agent) return
      if (!agent.list().some((item) => item.name === value)) return
      agent.set(value)
      restoredAgent.key = key
    })

    const faculty = createFacultyContext(() => data.location.faculty.list(currentSession()?.location) ?? [], toast)
    createEffect(() => {
      // Restore persisted tri-state selection; metadata can arrive after the Session.
      faculty.restore(currentSession()?.faculty)
    })

    function createModel() {
      const [modelStore, setModelStore] = createStore<{
        ready: boolean
        model: Record<
          string,
          {
            providerID: string
            modelID: string
          }
        >
        recent: {
          providerID: string
          modelID: string
        }[]
        favorite: {
          providerID: string
          modelID: string
        }[]
        variant: Record<string, string | undefined>
      }>({
        ready: false,
        model: {},
        recent: [],
        favorite: [],
        variant: {},
      })

      const filePath = path.join(paths.state, "model.json")
      const state = {
        pending: false,
      }

      function save() {
        if (!modelStore.ready) {
          state.pending = true
          return
        }
        state.pending = false
        void writeJsonAtomic(filePath, {
          recent: modelStore.recent,
          favorite: modelStore.favorite,
          variant: modelStore.variant,
        })
      }

      readJson<unknown>(filePath)
        .then((x) => {
          if (!x || typeof x !== "object") return
          const value = x as Record<string, unknown>
          if (Array.isArray(value.recent)) setModelStore("recent", value.recent)
          if (Array.isArray(value.favorite)) setModelStore("favorite", value.favorite)
          if (typeof value.variant === "object" && value.variant !== null)
            setModelStore("variant", value.variant as Record<string, string | undefined>)
        })
        .catch(() => {})
        .finally(() => {
          setModelStore("ready", true)
          if (state.pending) save()
        })

      const fallbackModel = createMemo(() => {
        if (args.model) {
          const { providerID, modelID } = parseModel(args.model)
          if (isModelValid({ providerID, modelID })) {
            return {
              providerID,
              modelID,
            }
          }
        }

        for (const item of modelStore.recent) {
          if (isModelValid(item)) {
            return item
          }
        }

        const model = data.location.model.list(currentLocation())?.find((item) => item.enabled)
        return model ? { providerID: model.providerID, modelID: model.id } : undefined
      })

      function modelKey() {
        return JSON.stringify([route.data.type === "session" ? route.data.sessionID : "home", agent.current()?.name])
      }

      const explicitModel = createMemo(() =>
        getFirstValidModel(
          () => modelStore.model[modelKey()],
          () => (args.model ? parseModel(args.model) : undefined),
        ),
      )
      const currentModel = createMemo(() =>
        getFirstValidModel(
          explicitModel,
          () => agent.current()?.model,
          () => {
            const value = faculty.current()?.model
            return value ? { providerID: value.providerID, modelID: value.id } : undefined
          },
          () => {
            const value = currentSession()?.model
            return value ? { providerID: value.providerID, modelID: value.id } : undefined
          },
          fallbackModel,
        ),
      )

      return {
        current: currentModel,
        explicit: explicitModel,
        get ready() {
          return modelStore.ready
        },
        recent() {
          return modelStore.recent
        },
        favorite() {
          return modelStore.favorite
        },
        parsed: createMemo(() => {
          const value = currentModel()
          if (!value) {
            return {
              provider: "Connect a provider",
              model: "No provider selected",
              reasoning: false,
            }
          }
          const provider = data.location.provider.list(currentLocation())?.find((item) => item.id === value.providerID)
          const info = data.location.model
            .list(currentLocation())
            ?.find((item) => item.providerID === value.providerID && item.id === value.modelID)
          return {
            provider: provider?.name ?? value.providerID,
            model: info?.name ?? value.modelID,
            reasoning: info?.capabilities.output.includes("reasoning") ?? false,
          }
        }),
        cycle(direction: 1 | -1) {
          const current = currentModel()
          if (!current) return
          const recent = modelStore.recent
          const index = recent.findIndex((x) => x.providerID === current.providerID && x.modelID === current.modelID)
          if (index === -1) return
          let next = index + direction
          if (next < 0) next = recent.length - 1
          if (next >= recent.length) next = 0
          const val = recent[next]
          if (!val) return
          const a = agent.current()
          if (!a) return
          setModelStore("model", modelKey(), { ...val })
        },
        cycleFavorite(direction: 1 | -1) {
          const favorites = modelStore.favorite.filter((item) => isModelValid(item))
          if (!favorites.length) {
            toast.show({
              variant: "info",
              message: "Add a favorite model to use this shortcut",
              duration: 3000,
            })
            return
          }
          const current = currentModel()
          let index = -1
          if (current) {
            index = favorites.findIndex((x) => x.providerID === current.providerID && x.modelID === current.modelID)
          }
          if (index === -1) {
            index = direction === 1 ? 0 : favorites.length - 1
          } else {
            index += direction
            if (index < 0) index = favorites.length - 1
            if (index >= favorites.length) index = 0
          }
          const next = favorites[index]
          if (!next) return
          const a = agent.current()
          if (!a) return
          setModelStore("model", modelKey(), { ...next })
          setModelStore("recent", recentModels(next, modelStore.recent))
          save()
        },
        set(model: { providerID: string; modelID: string }, options?: { recent?: boolean }) {
          batch(() => {
            if (!isModelValid(model)) {
              toast.show({
                message: `Model ${model.providerID}/${model.modelID} is not valid`,
                variant: "warning",
                duration: 3000,
              })
              return
            }
            const a = agent.current()
            if (!a) return
            setModelStore("model", modelKey(), model)
            if (options?.recent) {
              setModelStore("recent", recentModels(model, modelStore.recent))
              save()
            }
          })
        },
        toggleFavorite(model: { providerID: string; modelID: string }) {
          batch(() => {
            if (!isModelValid(model)) {
              toast.show({
                message: `Model ${model.providerID}/${model.modelID} is not valid`,
                variant: "warning",
                duration: 3000,
              })
              return
            }
            const exists = modelStore.favorite.some(
              (x) => x.providerID === model.providerID && x.modelID === model.modelID,
            )
            const next = exists
              ? modelStore.favorite.filter((x) => x.providerID !== model.providerID || x.modelID !== model.modelID)
              : [model, ...modelStore.favorite]
            setModelStore(
              "favorite",
              next.map((x) => ({ providerID: x.providerID, modelID: x.modelID })),
            )
            save()
          })
        },
        variant: {
          selected() {
            const m = currentModel()
            if (!m) return undefined
            const key = `${m.providerID}/${m.modelID}`
            if (explicitModel()) return modelStore.variant[key]
            const configured = agent.current()
            if (configured?.model?.providerID === m.providerID && configured.model.modelID === m.modelID)
              return configured.variant
            const selected = faculty.current()?.model
            if (selected?.providerID === m.providerID && selected.id === m.modelID) return selected.variant
            const stored = currentSession()?.model
            return stored?.providerID === m.providerID && stored.id === m.modelID ? stored.variant : undefined
          },
          current() {
            const v = this.selected()
            if (!v) return undefined
            if (!this.list().includes(v)) return undefined
            return v
          },
          list() {
            const m = currentModel()
            if (!m) return []
            const info = data.location.model
              .list(currentLocation())
              ?.find((item) => item.providerID === m.providerID && item.id === m.modelID)
            return info?.variants.map((item) => item.id) ?? []
          },
          set(value: string | undefined) {
            const m = currentModel()
            if (!m) return
            const key = `${m.providerID}/${m.modelID}`
            setModelStore("model", modelKey(), m)
            setModelStore("variant", key, value ?? "default")
            save()
          },
          cycle() {
            const variants = this.list()
            if (variants.length === 0) return
            const current = this.current()
            if (!current) {
              this.set(variants[0])
              return
            }
            const index = variants.indexOf(current)
            if (index === -1 || index === variants.length - 1) {
              this.set(undefined)
              return
            }
            this.set(variants[index + 1])
          },
        },
      }
    }

    const model = createModel()

    function createSession() {
      const [sessionStore, setSessionStore] = createStore<{
        ready: boolean
        pinned: string[]
      }>({
        ready: false,
        pinned: [],
      })

      const filePath = path.join(paths.state, "session.json")
      const state = {
        pending: false,
      }

      function save() {
        if (!sessionStore.ready) {
          state.pending = true
          return
        }
        state.pending = false
        void writeJsonAtomic(filePath, {
          pinned: sessionStore.pinned,
        })
      }

      readJson<unknown>(filePath)
        .then((x) => {
          if (!x || typeof x !== "object") return
          const pinned = (x as Record<string, unknown>).pinned
          if (Array.isArray(pinned))
            setSessionStore(
              "pinned",
              pinned.filter((item): item is string => typeof item === "string"),
            )
        })
        .catch(() => {})
        .finally(() => {
          setSessionStore("ready", true)
          if (state.pending) save()
        })

      const slots = createMemo(() => {
        const existing = new Set(sync.data.session.filter((x) => x.parentID === undefined).map((x) => x.id))
        return sessionStore.pinned.filter((id) => existing.has(id)).slice(0, 9)
      })

      function prune(sessionID: string) {
        batch(() => {
          if (sessionStore.pinned.includes(sessionID)) {
            setSessionStore(
              "pinned",
              sessionStore.pinned.filter((x) => x !== sessionID),
            )
          }
          save()
        })
      }

      event.on("session.deleted", (evt) => {
        prune(evt.properties.info.id)
      })

      return {
        get ready() {
          return sessionStore.ready
        },
        pinned() {
          return sessionStore.pinned
        },
        slots,
        isPinned(sessionID: string) {
          return sessionStore.pinned.includes(sessionID)
        },
        togglePin(sessionID: string) {
          batch(() => {
            const exists = sessionStore.pinned.includes(sessionID)
            const next = exists
              ? sessionStore.pinned.filter((x) => x !== sessionID)
              : [...sessionStore.pinned, sessionID]
            setSessionStore("pinned", next)
            save()
          })
        },
        quickSwitch(slot: number) {
          const target = slots()[slot - 1]
          if (!target) return
          if (route.data.type === "session" && route.data.sessionID === target) return
          route.navigate({ type: "session", sessionID: target })
        },
      }
    }

    const session = createSession()

    const mcp = {
      isEnabled(name: string) {
        const status = sync.data.mcp[name]
        return status?.status === "connected"
      },
      async toggle(name: string) {
        const status = sync.data.mcp[name]
        if (status?.status === "connected") {
          // Disable: disconnect the MCP
          await sdk.client.mcp.disconnect({ name })
        } else {
          // Enable/Retry: connect the MCP (handles disabled, failed, and other states)
          await sdk.client.mcp.connect({ name })
        }
      },
    }

    createEffect(() => {
      const value = agent.current()
      if (!value?.model) return
      if (isModelValid(value.model)) return
      toast.show({
        variant: "warning",
        message: `Agent ${value.name}'s configured model ${value.model.providerID}/${value.model.modelID} is not valid`,
        duration: 3000,
      })
    })

    const result = {
      model,
      agent,
      faculty,
      mcp,
      session,
      permission,
    }
    return result
  },
})
