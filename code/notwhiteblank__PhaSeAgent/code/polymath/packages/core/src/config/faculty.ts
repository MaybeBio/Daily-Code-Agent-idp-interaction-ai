export * as ConfigFaculty from "./faculty"

import { Schema } from "effect"
import { Permission } from "@polymath-ai/schema/permission"
import { Faculty } from "@polymath-ai/schema/faculty"
import { ConfigMCP } from "./mcp"

export const Name = Faculty.Name

const PermissionValue = Schema.Union([Permission.Effect, Schema.Record(Schema.String, Permission.Effect)])

export class Info extends Schema.Class<Info>("Config.Faculty")({
  description: Schema.String.pipe(Schema.optional),
  prompt: Schema.String.pipe(Schema.optional),
  base: Schema.Literals(["overlay", "replace"]).pipe(Schema.optional),
  model: Schema.String.pipe(Schema.optional),
  max_output_tokens: Schema.Int.check(Schema.isGreaterThan(0)).pipe(Schema.optional),
  instructions: Schema.Array(Schema.String).pipe(Schema.optional),
  skills: Schema.Array(Schema.String).pipe(Schema.optional),
  add_skills: Schema.Array(Schema.String).pipe(Schema.optional),
  remove_skills: Schema.Array(Schema.String).pipe(Schema.optional),
  mcp: Schema.Record(Schema.String, Schema.Union([Schema.Literal(true), ConfigMCP.Server])).pipe(Schema.optional),
  permission: Schema.Union([Permission.Ruleset, Permission.Effect, Schema.Record(Schema.String, PermissionValue)]).pipe(
    Schema.optional,
  ),
  workdir: Schema.Struct({
    policy: Schema.Literals(["inherit", "scratch", "path"]),
    path: Schema.String.pipe(Schema.optional),
  }).pipe(Schema.optional),
  context: Faculty.ContextPolicy.pipe(Schema.optional),
  context_needs: Schema.String.pipe(Schema.optional),
  environments: Schema.Array(Schema.String).pipe(Schema.optional),
  default_environment: Schema.String.pipe(Schema.optional),
  add_environments: Schema.Array(Schema.String).pipe(Schema.optional),
  remove_environments: Schema.Array(Schema.String).pipe(Schema.optional),
  exports: Schema.Array(Schema.String).pipe(Schema.optional),
  hidden: Schema.Boolean.pipe(Schema.optional),
  disable: Schema.Boolean.pipe(Schema.optional),
  source_base: Schema.String.pipe(Schema.optional),
  options: Schema.Record(Schema.String, Schema.Unknown).pipe(Schema.optional),
}) {}

export function permissions(input: Info["permission"]): Permission.Ruleset {
  if (input === undefined) return []
  if (typeof input === "string") return [{ action: "*", resource: "*", effect: input }]
  if (Schema.is(Permission.Ruleset)(input)) return input
  return Object.entries(input).flatMap(([action, value]) =>
    typeof value === "string"
      ? [{ action, resource: "*", effect: value }]
      : Object.entries(value).map(([resource, effect]) => ({ action, resource, effect })),
  )
}

/** Faculty keeps its JSONC spelling across configuration generations. */
export function normalize(input: unknown): unknown {
  if (!isRecord(input)) return input
  const mcp = isRecord(input.mcp)
    ? Object.fromEntries(
        Object.entries(input.mcp).map(([name, server]) => {
          if (!isRecord(server)) return [name, server]
          const oauth = isRecord(server.oauth)
            ? {
                ...server.oauth,
                client_id: server.oauth.client_id ?? server.oauth.clientId,
                client_secret: server.oauth.client_secret ?? server.oauth.clientSecret,
                callback_port: server.oauth.callback_port ?? server.oauth.callbackPort,
                redirect_uri: server.oauth.redirect_uri ?? server.oauth.redirectUri,
              }
            : server.oauth
          return [
            name,
            {
              ...server,
              disabled: server.disabled ?? (typeof server.enabled === "boolean" ? !server.enabled : undefined),
              timeout: typeof server.timeout === "number" ? { request: server.timeout } : server.timeout,
              oauth,
            },
          ]
        }),
      )
    : input.mcp
  const keys = new Set(Object.keys(Info.fields))
  return {
    ...input,
    mcp,
    permission: isRecord(input.permission)
      ? Object.fromEntries(Object.entries(input.permission).filter(([, value]) => value !== undefined))
      : input.permission,
    options: {
      ...(isRecord(input.options) ? input.options : {}),
      ...Object.fromEntries(Object.entries(input).filter(([key]) => !keys.has(key) && key !== "name")),
    },
  }
}

function isRecord(input: unknown): input is Record<string, unknown> {
  return typeof input === "object" && input !== null && !Array.isArray(input)
}
