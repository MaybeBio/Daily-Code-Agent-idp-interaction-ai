export * as ConfigFacultyV1 from "./faculty"

import { Schema } from "effect"
import { ConfigMCPV1 } from "./mcp"
import { ConfigPermissionV1 } from "./permission"

export const Info = Schema.StructWithRest(
  Schema.Struct({
    description: Schema.optional(Schema.String).annotate({
      description: "Description of the faculty, shown in listings and handoff templates",
    }),
    prompt: Schema.optional(Schema.String).annotate({ description: "Primary harness system prompt" }),
    base: Schema.optional(Schema.Literals(["overlay", "replace"])).annotate({
      description:
        "How the faculty prompt combines with the agent/provider default prompt: overlay appends, replace substitutes (default: overlay)",
    }),
    model: Schema.optional(Schema.String).annotate({
      description: "Preferred model in the format of provider/model, lowest priority in the model chain",
    }),
    instructions: Schema.optional(Schema.mutable(Schema.Array(Schema.String))).annotate({
      description: "Additional instruction files, globs, or URLs, same semantics as config.instructions",
    }),
    skills: Schema.optional(Schema.mutable(Schema.Array(Schema.String))).annotate({
      description: "Skill whitelist; omit for unrestricted, empty array disables all skills",
    }),
    mcp: Schema.optional(
      Schema.Record(Schema.String, Schema.Union([Schema.Literal(true), ConfigMCPV1.Local, ConfigMCPV1.Remote])),
    ).annotate({
      description:
        "MCP server whitelist; true references an instance-configured server, an object defines an inline server",
    }),
    permission: Schema.optional(ConfigPermissionV1.Info),
    workdir: Schema.optional(
      Schema.Struct({
        policy: Schema.Literals(["inherit", "scratch", "path"]).annotate({
          description: "Tool working directory policy",
        }),
        path: Schema.optional(Schema.String).annotate({
          description: "Working directory for the path policy (absolute path or ~ expansion)",
        }),
      }),
    ).annotate({ description: "Working directory policy (default: inherit)" }),
    context: Schema.optional(Schema.Literals(["carry", "summarize", "isolate"])).annotate({
      description: "Context handling strategy when entering this faculty (default: summarize)",
    }),
    context_needs: Schema.optional(Schema.String).annotate({
      description: "What the target faculty needs to know, injected into the handoff summary template",
    }),
    environments: Schema.optional(Schema.mutable(Schema.Array(Schema.String))).annotate({
      description: "Environment names referenced by this faculty",
    }),
    exports: Schema.optional(Schema.mutable(Schema.Array(Schema.String))).annotate({
      description: "Globs declaring artifacts produced by this faculty",
    }),
    hidden: Schema.optional(Schema.Boolean).annotate({ description: "Hide this faculty from listings" }),
    disable: Schema.optional(Schema.Boolean),
    options: Schema.optional(Schema.Record(Schema.String, Schema.Any)),
  }),
  [Schema.Record(Schema.String, Schema.Any)],
).annotate({ identifier: "FacultyConfig" })
export type Info = Schema.Schema.Type<typeof Info>
