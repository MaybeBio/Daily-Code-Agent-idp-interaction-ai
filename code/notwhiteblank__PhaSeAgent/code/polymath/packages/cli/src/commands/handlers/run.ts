import { ConfigPhaseagent } from "@polymath-ai/core/config/phaseagent"
import { Global } from "@polymath-ai/core/global"
import { Sandbox } from "@polymath-ai/core/sandbox"
import { Effect, Option } from "effect"
import fs from "node:fs/promises"
import os from "node:os"
import path from "path"
import { Commands } from "../commands"
import { Runtime } from "../../framework/runtime"
import { createEmbeddedTransport, type EmbeddedTransport } from "../../services/embedded"

const SANDBOX_MODES = new Set<Sandbox.Mode>(["read-only", "default", "auto", "auto-full", "full-access"])

type ToolSummary = {
  readonly name: string
  readonly status: string
  readonly env?: string
  readonly exit?: number
  readonly error?: string
}

async function loadRecentModel(): Promise<{ providerID: string; id: string } | undefined> {
  try {
    const raw = await fs.readFile(path.join(Global.Path.state, "model.json"), "utf8")
    const parsed = JSON.parse(raw) as { recent?: Array<{ providerID?: unknown; modelID?: unknown }> }
    const first = Array.isArray(parsed?.recent) ? parsed.recent[0] : undefined
    if (typeof first?.providerID === "string" && first.providerID && typeof first?.modelID === "string" && first.modelID) {
      return { providerID: first.providerID, id: first.modelID }
    }
  } catch {
    // Ignore missing or unreadable model.json
  }
  return undefined
}

function parseModel(raw?: string) {
  if (!raw) return undefined
  const slash = raw.indexOf("/")
  if (slash <= 0 || slash >= raw.length - 1) {
    throw new Error(`Invalid --model format '${raw}', expected providerID/modelID`)
  }
  return {
    providerID: raw.slice(0, slash),
    id: raw.slice(slash + 1),
  }
}

async function apiJson<T>(
  transport: EmbeddedTransport,
  pathname: string,
  init: { method?: string; body?: unknown; directory?: string } = {},
): Promise<T> {
  const headers = new Headers(transport.headers)
  if (init.directory) {
    headers.set("x-polymath-directory", init.directory)
  }
  if (init.body !== undefined) {
    headers.set("content-type", "application/json")
  }
  const response = await transport.fetch(new URL(pathname, transport.url), {
    method: init.method ?? "GET",
    headers,
    body: init.body !== undefined ? JSON.stringify(init.body) : undefined,
  })
  const text = await response.text()
  if (!response.ok) {
    throw new Error(`${init.method ?? "GET"} ${pathname} failed (HTTP ${response.status}): ${text}`)
  }
  return text ? (JSON.parse(text) as T) : (undefined as T)
}

export default Runtime.handler(
  Commands.commands.run,
  Effect.fn("cli.run")(function* (input) {
    const tag = Option.getOrUndefined(input.tag)
    if (tag) process.env.PHASEAGENT_RUN_TAG = tag

    const rawSandbox = Option.getOrUndefined(input.sandbox)
    const sandboxMode = input["full-auto"] ? "auto-full" : input.auto ? "auto" : rawSandbox
    if (sandboxMode !== undefined && !SANDBOX_MODES.has(sandboxMode as Sandbox.Mode)) {
      return yield* Effect.fail(
        new Error(
          `Invalid --sandbox mode '${sandboxMode}'. Expected read-only | default | auto | auto-full | full-access`,
        ),
      )
    }

    const explicitModel = yield* Effect.try({
      try: () => parseModel(Option.getOrUndefined(input.model)),
      catch: (err) => (err instanceof Error ? err : new Error(String(err))),
    })
    const model = explicitModel ?? (yield* Effect.promise(() => loadRecentModel()))

    const faculty = Option.getOrUndefined(input.faculty)
    const promptText = input.prompt.join(" ")
    const directory = path.resolve(process.env.PHASEAGENT_CWD?.trim() || process.cwd())
    const foundProjectRoot = yield* Effect.promise(() => ConfigPhaseagent.findProjectRoot(directory))
    const projectRoot = foundProjectRoot ?? directory

    if (!process.env.POLYMATH_DB || !process.env.POLYMATH_LOG_FILE) {
      const runtimeRoot =
        !input.isolated && foundProjectRoot
          ? path.join(foundProjectRoot, ".phaseagent")
          : yield* Effect.promise(() => fs.mkdtemp(path.join(os.tmpdir(), "phaseagent-run-")))
      if (!process.env.POLYMATH_DB) {
        process.env.POLYMATH_DB = path.join(runtimeRoot, "state", "polymath.db")
      }
      if (!process.env.POLYMATH_LOG_FILE) {
        process.env.POLYMATH_LOG_FILE = path.join(runtimeRoot, "logs", "runtime.log")
      }
    }

    const executeWithTransport = (transport: EmbeddedTransport) =>
      Effect.tryPromise(async () => {
        await apiJson(transport, `/api/faculty?directory=${encodeURIComponent(directory)}`, { directory }).catch(
          () => undefined,
        )
        const created = await apiJson<{ data: { id: string } }>(transport, "/api/session", {
          method: "POST",
          directory,
          body: {
            ...(faculty ? { faculty } : {}),
            ...(model ? { model } : {}),
            location: { directory },
          },
        })
        const sessionID = created.data.id

        if (sandboxMode) {
          await apiJson(transport, "/api/sandbox-mode", {
            method: "POST",
            directory,
            body: {
              mode: sandboxMode,
              sessionID,
            },
          })
        }

        await apiJson(transport, `/api/session/${encodeURIComponent(sessionID)}/prompt`, {
          method: "POST",
          directory,
          body: {
            prompt: {
              text: promptText,
              ...(faculty ? { faculty } : {}),
              ...(model ? { model } : {}),
            },
          },
        })

        const deadline = Date.now() + Math.max(1, input.timeout) * 1000
        let timedOut = false
        while (true) {
          const sessions = await apiJson<{ data: Array<{ id: string; parentID?: string }> }>(
            transport,
            "/api/session",
            { directory },
          )
          const owned = new Set([
            sessionID,
            ...(sessions.data ?? []).filter((item) => item.parentID === sessionID).map((item) => item.id),
          ])
          const pendingPerms = await apiJson<{
            data: Array<{ id: string; sessionID: string; action: string; resources?: string[] }>
          }>(transport, `/api/permission/request?directory=${encodeURIComponent(directory)}`, { directory }).catch(
            () => ({ data: [] }),
          )
          for (const req of pendingPerms.data ?? []) {
            if (!owned.has(req.sessionID)) continue
            if (sandboxMode === "full-access") {
              await apiJson(
                transport,
                `/api/session/${encodeURIComponent(req.sessionID)}/permission/${encodeURIComponent(req.id)}/reply`,
                { method: "POST", directory, body: { reply: "once" } },
              ).catch(() => undefined)
            } else {
              const summary = (req.resources ?? []).join(", ")
              console.error(`[phaseagent run] Auto-rejecting interactive permission request (${req.action}: ${summary})`)
              await apiJson(
                transport,
                `/api/session/${encodeURIComponent(req.sessionID)}/permission/${encodeURIComponent(req.id)}/reply`,
                {
                  method: "POST",
                  directory,
                  body: {
                    reply: "reject",
                    message:
                      "Running in non-interactive phaseagent run mode. Stay within project workspace and authorized read-only environment pools without interactive prompts.",
                  },
                },
              ).catch(() => undefined)
            }
          }

          const pendingQuestions = await apiJson<{
            data: Array<{ id: string; sessionID: string }>
          }>(transport, `/api/question/request?directory=${encodeURIComponent(directory)}`, { directory }).catch(
            () => ({ data: [] }),
          )
          for (const q of pendingQuestions.data ?? []) {
            if (!owned.has(q.sessionID)) continue
            console.error(`[phaseagent run] Auto-rejecting interactive question request (${q.id})`)
            await apiJson(
              transport,
              `/api/session/${encodeURIComponent(q.sessionID)}/question/${encodeURIComponent(q.id)}/reject`,
              { method: "POST", directory },
            ).catch(() => undefined)
          }

          const active = await apiJson<{ data: Record<string, unknown> }>(transport, "/api/session/active", {
            directory,
          })
          const activeIds = new Set(Object.keys(active.data ?? {}))
          if (![...owned].some((id) => activeIds.has(id))) break

          if (Date.now() >= deadline) {
            timedOut = true
            await apiJson(transport, `/api/session/${encodeURIComponent(sessionID)}/interrupt`, {
              method: "POST",
              directory,
            }).catch(() => undefined)
            break
          }
          await new Promise((resolve) => setTimeout(resolve, 1000))
        }

        const msgResp = await apiJson<{
          data: Array<{
            id: string
            type: string
            content?: Array<{
              type: string
              text?: string
              name?: string
              state?: {
                status?: string
                input?: Record<string, unknown>
                structured?: Record<string, unknown>
                error?: { message?: string }
              }
            }>
            error?: { message?: string }
          }>
        }>(transport, `/api/session/${encodeURIComponent(sessionID)}/message?order=asc&limit=200`, { directory })

        const assistantTexts: string[] = []
        const toolCalls: ToolSummary[] = []
        const errors: string[] = []

        for (const msg of msgResp.data ?? []) {
          if (msg.type !== "assistant") continue
          if (msg.error?.message) {
            errors.push(msg.error.message)
          }
          for (const part of msg.content ?? []) {
            if (part.type === "text" && part.text) {
              assistantTexts.push(part.text)
            } else if (part.type === "tool") {
              const env = typeof part.state?.input?.env === "string" ? part.state.input.env : undefined
              const exit = typeof part.state?.structured?.exit === "number" ? part.state.structured.exit : undefined
              const errMsg = part.state?.error?.message
              toolCalls.push({
                name: part.name ?? "unknown",
                status: part.state?.status ?? "unknown",
                ...(env ? { env } : {}),
                ...(exit !== undefined ? { exit } : {}),
                ...(errMsg ? { error: errMsg } : {}),
              })
            }
          }
        }

        const toolErrors = toolCalls.filter((t) => t.status === "error" || (t.exit !== undefined && t.exit !== 0)).length
        const assistantText = assistantTexts.join("\n\n").trim()
        const status = timedOut ? "timeout" : errors.length > 0 ? "error" : "completed"

        if (input.json) {
          console.log(
            JSON.stringify(
              {
                sessionID,
                directory,
                projectRoot,
                status,
                assistantText,
                toolCalls,
                toolErrors,
                errors,
              },
              null,
              2,
            ),
          )
        } else {
          console.error(`[session: ${sessionID}]`)
          if (assistantText) console.log(assistantText)
          for (const err of errors) {
            console.error(`Error: ${err}`)
          }
        }

        if (timedOut) {
          throw new Error(`Session ${sessionID} timed out after ${input.timeout}s`)
        }
        if (errors.length > 0) {
          throw new Error(`Session ${sessionID} failed: ${errors.join("; ")}`)
        }
      })

    yield* Effect.scoped(
      Effect.gen(function* () {
        const transport = yield* createEmbeddedTransport()
        yield* executeWithTransport(transport)
      }),
    )
  }),
)
