export * as Faculty from "./faculty"

import { Schema } from "effect"
import { Model } from "./model"
import { optional } from "./schema"

export const Name = Schema.String.check(Schema.isPattern(/^[a-z0-9][a-z0-9-]*$/)).annotate({
  identifier: "Faculty.Name",
})

export const ContextPolicy = Schema.Literals(["carry", "summarize", "isolate"]).annotate({
  identifier: "Faculty.ContextPolicy",
})

export const EnvironmentStatus = Schema.Struct({
  env: Schema.String,
  path: Schema.String,
  exists: Schema.Boolean,
  manifest: Schema.String.pipe(optional),
}).annotate({ identifier: "Faculty.EnvironmentStatus" })

/** Discovery metadata deliberately excludes inline MCP credentials and prompt bodies. */
export interface Metadata extends Schema.Schema.Type<typeof Metadata> {}
export const Metadata = Schema.Struct({
  name: Name,
  description: Schema.String.pipe(optional),
  hidden: Schema.Boolean.pipe(optional),
  model: Model.Ref.pipe(optional),
  base: Schema.Literals(["overlay", "replace"]),
  context: ContextPolicy,
  context_needs: Schema.String.pipe(optional),
  skills: Schema.Array(Schema.String).pipe(optional),
  mcp: Schema.Array(Schema.String).pipe(optional),
  environments: Schema.Array(Schema.String),
  workdir: Schema.Struct({
    policy: Schema.Literals(["inherit", "scratch", "path"]),
    path: Schema.String.pipe(optional),
  }),
}).annotate({ identifier: "Faculty.Metadata" })
