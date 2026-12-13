export * as FacultyContext from "./context"

import { Context, Duration, Effect, Layer, Schema } from "effect"
import { HttpClient, HttpClientRequest } from "effect/unstable/http"
import { Environment } from "../environment"
import { FSUtil } from "../fs-util"
import { makeLocationNode } from "../effect/app-node"
import { httpClient } from "../effect/app-node-platform"
import { SessionPolicy } from "../session/policy"
import { SystemContext } from "../system-context/index"

export interface Interface {
  readonly load: (selection: SessionPolicy.Selection) => Effect.Effect<SystemContext.SystemContext>
}

export class Service extends Context.Service<Service, Interface>()("@polymath/FacultyContext") {}

const layer = Layer.effect(
  Service,
  Effect.gen(function* () {
    const fs = yield* FSUtil.Service
    const client = yield* HttpClient.HttpClient
    const environments = yield* Environment.Service
    return Service.of({
      load: Effect.fn("FacultyContext.load")(function* (selection) {
        const faculty = selection.faculty
        if (!faculty) return SystemContext.empty
        const instructions = SystemContext.make({
          key: SystemContext.Key.make("core/faculty-instructions"),
          codec: Schema.toCodecJson(Schema.Array(Schema.String)),
          load: Effect.forEach(
            faculty.instructions ?? [],
            (pattern) => {
              if (/^https?:\/\//.test(pattern))
                return client.execute(HttpClientRequest.get(pattern)).pipe(
                  Effect.flatMap((response) =>
                    response.status >= 200 && response.status < 300
                      ? response.text
                      : Effect.fail(new Error(`Instruction request failed: ${response.status}`)),
                  ),
                  Effect.timeout(Duration.seconds(10)),
                  Effect.map((text) => [`Instructions from: ${pattern}\n${text}`]),
                )
              return fs
                .glob(pattern, { cwd: faculty.source_base, absolute: true, include: "file", dot: true })
                .pipe(
                  Effect.flatMap((files) =>
                    Effect.forEach(files.toSorted(), (file) =>
                      fs
                        .readFileStringSafe(file)
                        .pipe(
                          Effect.flatMap((content) =>
                            content === undefined
                              ? Effect.fail(new Error(`Instruction unavailable: ${file}`))
                              : Effect.succeed(`Instructions from: ${file}\n${content}`),
                          ),
                        ),
                    ),
                  ),
                )
            },
            { concurrency: "unbounded" },
          ).pipe(
            Effect.map((parts) => parts.flat()),
            Effect.catch(() => Effect.succeed(SystemContext.unavailable)),
          ),
          baseline: (parts) => (parts.length ? parts.join("\n\n") : "No Faculty-specific instructions are configured."),
          update: (_previous, parts) =>
            `These Faculty instructions replace the previous Faculty instructions.\n\n${parts.join("\n\n") || "No Faculty-specific instructions are configured."}`,
          removed: () => "Previous Faculty-specific instructions no longer apply.",
        })
        const environment = SystemContext.make({
          key: SystemContext.Key.make("core/faculty-environments"),
          codec: Schema.toCodecJson(Schema.String),
          load: environments.status(faculty.environments ?? []).pipe(
            Effect.map((statuses) =>
              [
                `<environment faculty="${faculty.name}">`,
                `Miniforge root: ${environments.manager ?? "not configured"}`,
                ...statuses.map(
                  (status) =>
                    `- ${status.name}: ${status.path} (${status.exists ? "available" : "missing"}; inventory: ${(
                      status.manifest ?? "none"
                    )
                      .trim()
                      .split("\n")
                      .filter((line) => line && !line.startsWith("#"))
                      .slice(0, 8)
                      .join("; ")})`,
                ),
                'Execute commands inside a shared environment using bash(..., env="<pool-name>") (which auto-injects tool data env vars); see the phaseagent-environments skill. Never run conda/mamba activate or invoke raw env paths directly when env="<pool-name>" is available.',
                "</environment>",
              ].join("\n"),
            ),
            Effect.catch(() => Effect.succeed(SystemContext.unavailable)),
          ),
          baseline: String,
          update: (_previous, current) => `The shared environment inventory is now:\n${current}`,
          removed: () => "Previous Faculty environment references no longer apply.",
        })
        return SystemContext.combine([
          SystemContext.make({
            key: SystemContext.Key.make("core/faculty"),
            codec: Schema.toCodecJson(Schema.String),
            load: Effect.succeed(
              [
                `Active Faculty: ${faculty.name}`,
                `Default shell working directory: ${selection.workdir}`,
                ...(faculty.context_needs ? [`Context needed: ${faculty.context_needs}`] : []),
                ...(faculty.exports?.length ? [`Expected deliverables: ${faculty.exports.join(", ")}`] : []),
              ].join("\n"),
            ),
            baseline: String,
            update: (_previous, current) => `The Faculty configuration has changed.\n${current}`,
            removed: () => "No Faculty is active. Previous Faculty instructions and capability lists no longer apply.",
          }),
          ...(faculty.instructions?.length ? [instructions] : []),
          ...(faculty.environments?.length ? [environment] : []),
        ])
      }),
    })
  }),
)

export const node = makeLocationNode({
  service: Service,
  layer,
  deps: [FSUtil.node, httpClient, Environment.node],
})
