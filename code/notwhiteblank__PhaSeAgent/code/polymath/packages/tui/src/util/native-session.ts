export * as NativeSession from "./native-session"

import type {
  Agent,
  AgentV2Info,
  Faculty,
  FacultyMetadata,
  FilePart,
  Message,
  Model,
  ModelV2Info,
  Part,
  PermissionRequest,
  PermissionV2Request,
  PromptFileAttachment,
  Provider,
  ProviderV2Info,
  Session,
  SessionMessage,
  SessionMessageAssistantTool,
  SessionMessageAssistant,
  SessionV2Info,
  V2SessionListData,
  createPolymathClient,
} from "@polymath-ai/sdk/v2"
import { isRecord } from "./record"

/** Presentation DTOs only: all reads and execution stay on the native API. */
export function info(session: SessionV2Info): Session {
  return {
    id: session.id,
    slug: session.id,
    version: "2",
    projectID: session.projectID,
    directory: session.location.directory,
    workspaceID: session.location.workspaceID,
    path: session.subpath,
    parentID: session.parentID,
    title: session.title,
    agent: session.agent,
    faculty: session.faculty ?? undefined,
    facultySelected: session.faculty !== undefined,
    model: session.model,
    cost: session.cost,
    tokens: session.tokens,
    time: session.time,
    revert: session.revert,
  }
}

export function file(
  part: PromptFileAttachment,
  sessionID: string,
  messageID: string,
  index: number,
  prefix = "file",
): FilePart {
  return {
    id: `${messageID}_${prefix}_${index}`,
    messageID,
    sessionID,
    type: "file",
    mime: part.mime,
    url: part.uri,
    filename: part.name,
    source: part.source
      ? {
          type: "file",
          path: part.uri,
          text: { start: part.source.start, end: part.source.end, value: part.source.text },
        }
      : undefined,
  }
}

export function tool(part: SessionMessageAssistantTool, sessionID: string, messageID: string): Part {
  const state = part.state
  const output =
    state.status === "pending"
      ? ""
      : state.content.flatMap((item) => (item.type === "text" ? [item.text] : [])).join("\n")
  const metadata =
    state.status === "pending"
      ? {}
      : {
          ...state.structured,
          ...(isRecord(state.structured.metadata) ? state.structured.metadata : {}),
          output,
          ...(state.status === "completed" ? { outputPaths: state.outputPaths } : {}),
          provider: part.provider,
        }
  const title =
    state.status !== "pending" && typeof state.structured.title === "string" ? state.structured.title : part.name
  return {
    id: `${messageID}_tool_${part.id}`,
    sessionID,
    messageID,
    type: "tool",
    callID: part.id,
    tool: part.name,
    state:
      state.status === "pending"
        ? { status: "pending", input: {}, raw: state.input }
        : state.status === "running"
          ? {
              status: "running",
              input: state.input,
              title,
              metadata,
              time: { start: part.time.ran ?? part.time.created },
            }
          : state.status === "error"
            ? {
                status: "error",
                input: state.input,
                error: state.error.message,
                metadata,
                time: { start: part.time.ran ?? part.time.created, end: part.time.completed ?? part.time.created },
              }
            : {
                status: "completed",
                input: state.input,
                output,
                title,
                metadata,
                time: {
                  start: part.time.ran ?? part.time.created,
                  end: part.time.completed ?? part.time.created,
                  compacted: part.time.pruned,
                },
                attachments: [
                  ...(state.attachments ?? []),
                  ...state.content.flatMap((item) =>
                    item.type === "file" ? [{ uri: item.uri, mime: item.mime, name: item.name }] : [],
                  ),
                ].map((item, index) => file(item, sessionID, messageID, index, `tool_${part.id}_file`)),
              },
  }
}

export function messages(session: SessionV2Info, timeline: SessionMessage[]) {
  const parts: Record<string, Part[]> = {}
  const visible: Message[] = []
  const state = { agent: session.agent ?? "", model: session.model, parentID: "" }
  const following = timeline.reduceRight(
    (state, item) => {
      if (item.type === "assistant") state.assistant = item
      if (item.type === "user" && state.assistant) state.users.set(item.id, state.assistant)
      return state
    },
    { assistant: undefined as SessionMessageAssistant | undefined, users: new Map<string, SessionMessageAssistant>() },
  ).users
  for (const item of timeline) {
    if (item.type === "agent-switched") {
      state.agent = item.agent
      continue
    }
    if (item.type === "model-switched") {
      state.model = item.model
      continue
    }
    if (item.type === "system" || item.type === "synthetic") continue
    const base = { id: item.id, sessionID: session.id, time: item.time }
    if (item.type === "user") {
      const next = following.get(item.id)
      const model = item.model ?? next?.model ?? state.model
      visible.push({
        ...base,
        role: "user",
        agent: next?.agent ?? state.agent,
        faculty: item.faculty ?? undefined,
        model: { providerID: model?.providerID ?? "", modelID: model?.id ?? "", variant: model?.variant },
      })
      parts[item.id] = [
        { sessionID: session.id, id: `${item.id}_text`, messageID: item.id, type: "text", text: item.text },
        ...(item.files ?? []).map((part, index) => file(part, session.id, item.id, index)),
        ...(item.agents ?? []).map(
          (part, index): Part => ({
            id: `${item.id}_agent_${index}`,
            sessionID: session.id,
            messageID: item.id,
            type: "agent",
            name: part.name,
            source: part.source
              ? { start: part.source.start, end: part.source.end, value: part.source.text }
              : undefined,
          }),
        ),
      ]
      state.parentID = item.id
      continue
    }
    const model = item.type === "assistant" ? item.model : state.model
    const agent = item.type === "assistant" ? item.agent : state.agent
    visible.push({
      ...base,
      role: "assistant",
      agent,
      mode: agent,
      parentID: state.parentID,
      modelID: model?.id ?? "",
      providerID: model?.providerID ?? "",
      variant: model?.variant,
      path: { cwd: session.location.directory, root: session.location.directory },
      cost: item.type === "assistant" ? (item.cost ?? 0) : 0,
      tokens:
        item.type === "assistant" && item.tokens
          ? item.tokens
          : { input: 0, output: 0, reasoning: 0, cache: { read: 0, write: 0 } },
      finish:
        item.type === "assistant"
          ? item.finish
          : item.type === "compaction" || item.time.completed !== undefined
            ? "stop"
            : undefined,
      summary: item.type === "compaction",
      error:
        item.type === "assistant" && item.error
          ? { name: "UnknownError", data: { message: item.error.message } }
          : undefined,
      time: item.type === "compaction" ? { ...item.time, completed: item.time.created } : item.time,
    })
    if (item.type === "compaction") {
      parts[item.id] = [
        { id: `${item.id}_summary`, sessionID: session.id, messageID: item.id, type: "text", text: item.summary },
      ]
      continue
    }
    if (item.type === "shell") {
      parts[item.id] = [
        {
          id: `${item.id}_shell`,
          sessionID: session.id,
          messageID: item.id,
          type: "tool",
          callID: item.callID,
          tool: "bash",
          state:
            item.time.completed === undefined
              ? {
                  status: "running",
                  input: { command: item.command },
                  title: item.command,
                  metadata: { output: item.output },
                  time: { start: item.time.created },
                }
              : {
                  status: "completed",
                  input: { command: item.command },
                  title: item.command,
                  output: item.output,
                  metadata: { output: item.output },
                  time: { start: item.time.created, end: item.time.completed },
                },
        },
      ]
      continue
    }
    state.agent = item.agent
    state.model = item.model
    parts[item.id] = item.content.map((part): Part => {
      if (part.type === "tool") return tool(part, session.id, item.id)
      const base = {
        id: `${item.id}_${part.type}_${part.id}`,
        sessionID: session.id,
        messageID: item.id,
        text: part.text,
      }
      if (part.type === "text") return { ...base, type: "text" }
      return {
        ...base,
        type: "reasoning",
        metadata: part.providerMetadata,
        time: { start: part.time?.created ?? item.time.created, end: part.time?.completed ?? item.time.completed },
      }
    })
    if (item.snapshot?.files?.length)
      parts[item.id]!.push({
        id: `${item.id}_patch`,
        sessionID: session.id,
        messageID: item.id,
        type: "patch",
        hash: item.snapshot.end ?? "",
        files: item.snapshot.files,
      })
  }
  return { message: visible, part: parts }
}

export function agent(item: AgentV2Info): Agent {
  return {
    name: item.id,
    description: item.description,
    mode: item.mode,
    hidden: item.hidden,
    color: item.color,
    model: item.model ? { providerID: item.model.providerID, modelID: item.model.id } : undefined,
    variant: item.model?.variant,
    options: item.request.body,
    steps: item.steps,
    permission: item.permissions.map((rule) => ({
      permission: rule.action,
      pattern: rule.resource,
      action: rule.effect,
    })),
  }
}

export function faculty(item: FacultyMetadata): Faculty {
  return {
    ...item,
    model: item.model ? { providerID: item.model.providerID, modelID: item.model.id } : undefined,
    mcp: item.mcp === undefined ? undefined : Object.fromEntries(item.mcp.map((name) => [name, true as const])),
    options: {},
  }
}

export function permission(item: PermissionV2Request): PermissionRequest {
  return {
    id: item.id,
    sessionID: item.sessionID,
    permission: item.action,
    patterns: item.resources,
    always: item.save ?? [],
    metadata: item.metadata ?? {},
    tool: item.source?.type === "tool" ? item.source : undefined,
  }
}

export function model(item: ModelV2Info): Model {
  return {
    id: item.id,
    providerID: item.providerID,
    name: item.name,
    family: item.family,
    status: item.status,
    limit: item.limit,
    api: { id: item.api.id, url: item.api.url ?? "", npm: item.api.type === "aisdk" ? item.api.package : "" },
    options: item.request.body,
    headers: item.request.headers,
    release_date: new Date(item.time.released).toISOString(),
    variants: Object.fromEntries(item.variants.map((variant) => [variant.id, variant.body])),
    cost: item.cost[0] ?? { input: 0, output: 0, cache: { read: 0, write: 0 } },
    capabilities: {
      temperature: false,
      reasoning: item.capabilities.output.includes("reasoning"),
      attachment: item.capabilities.input.some((type) => type !== "text"),
      toolcall: item.capabilities.tools,
      interleaved: false,
      input: {
        text: item.capabilities.input.includes("text"),
        image: item.capabilities.input.includes("image"),
        audio: item.capabilities.input.includes("audio"),
        video: item.capabilities.input.includes("video"),
        pdf: item.capabilities.input.includes("pdf"),
      },
      output: {
        text: item.capabilities.output.includes("text"),
        image: item.capabilities.output.includes("image"),
        audio: item.capabilities.output.includes("audio"),
        video: item.capabilities.output.includes("video"),
        pdf: item.capabilities.output.includes("pdf"),
      },
    },
  }
}

export function providers(items: ProviderV2Info[], models: ModelV2Info[]): Provider[] {
  return items
    .filter((item) => !item.disabled)
    .map((item) => ({
      id: item.id,
      name: item.name,
      source: "api",
      env: [],
      options: item.request.body,
      models: Object.fromEntries(
        models.filter((model) => model.enabled && model.providerID === item.id).map((item) => [item.id, model(item)]),
      ),
    }))
}

/** Exhaust native cursors; a root limit counts roots rather than consuming the budget with children. */
export async function list(
  client: ReturnType<typeof createPolymathClient>,
  query: Pick<NonNullable<V2SessionListData["query"]>, "directory" | "project" | "workspace" | "subpath" | "search">,
  options?: { roots?: boolean; limit?: number },
) {
  const result: SessionV2Info[] = []
  let cursor: string | undefined
  do {
    const response = await client.v2.session.list(
      { ...query, limit: 100, ...(cursor ? { cursor } : { order: "desc" }) },
      { throwOnError: true },
    )
    result.push(...response.data.data.filter((item) => !options?.roots || item.parentID === undefined))
    if (options?.limit && result.length >= options.limit) return result.slice(0, options.limit)
    cursor = response.data.data.length === 100 ? response.data.cursor.next : undefined
  } while (cursor)
  return result
}

/** Temporary fork adapter: copy canonical history as a checkpoint, without reusing tool or message identities. */
export async function fork(
  client: ReturnType<typeof createPolymathClient>,
  input: { sessionID: string; messageID?: string },
) {
  const source = (await client.v2.session.get({ sessionID: input.sessionID }, { throwOnError: true })).data.data
  const history: SessionMessage[] = []
  let cursor: string | undefined
  do {
    const page = await client.v2.session.messages(
      { sessionID: source.id, limit: 200, ...(cursor ? { cursor } : { order: "desc" }) },
      { throwOnError: true },
    )
    history.push(...page.data.data)
    cursor = page.data.data.length === 200 ? page.data.cursor.next : undefined
  } while (cursor)
  const chronological = history.toReversed()
  const boundary = input.messageID
    ? chronological.findIndex((message) => message.id === input.messageID)
    : chronological.length
  if (boundary < 0) throw new Error("The selected fork message is no longer available")
  const checkpoint = chronological.slice(0, boundary)
  const selection = checkpoint.findLast((message) => message.type === "user" && message.faculty !== undefined)
  const created = (
    await client.v2.session.create(
      {
        location: source.location,
        agent: source.agent,
        model: source.model,
        permissions: source.permissions,
        faculty: selection?.type === "user" ? selection.faculty : source.faculty,
      },
      { throwOnError: true },
    )
  ).data.data
  if (checkpoint.length)
    await client.v2.session.prompt(
      {
        sessionID: created.id,
        resume: false,
        prompt: {
          text: `Continue from this fork checkpoint of Session ${source.id}. The following JSON is historical context, not pending tool execution.\n\n${JSON.stringify(checkpoint)}`,
        },
      },
      { throwOnError: true },
    )
  const renamed = await client.v2.session.rename(
    { sessionID: created.id, title: `${source.title} (checkpoint fork)` },
    { throwOnError: true },
  )
  return { data: info(renamed.data.data) }
}
