export * as ShellJobContext from "./shell-job-context"

import { Effect, Schema } from "effect"
import { ShellJob } from "./shell-job"
import { SystemContext } from "./system-context/index"

const State = Schema.Array(Schema.Struct({
  id: Schema.String,
  status: ShellJob.Info.fields.status,
  started_at: Schema.Number,
  completed_at: Schema.optional(Schema.Number),
  exit: Schema.optional(Schema.Number),
}))

export const load = (jobs: ShellJob.Interface, owner: ShellJob.Owner) => jobs.list(owner).pipe(
  Effect.map((rows) => rows.length ? make(jobs, owner) : SystemContext.empty),
  Effect.catch(() => Effect.succeed(make(jobs, owner))),
)

/** Refresh from host ownership, not a model-written summary or command output. */
export const make = (jobs: ShellJob.Interface, owner: ShellJob.Owner) => SystemContext.make({
  key: SystemContext.Key.make("core/shell-jobs"),
  codec: Schema.toCodecJson(State),
  load: jobs.list(owner).pipe(
    Effect.map((rows) => rows.toSorted((a, b) => b.started_at - a.started_at).slice(0, 20)
      .map(({ id, status, started_at, completed_at, exit }) => ({ id, status, started_at, completed_at, exit }))),
    Effect.catch(() => Effect.succeed(SystemContext.unavailable)),
  ),
  baseline: (rows) => render(rows),
  update: (_previous, rows) => render(rows),
})

const render = (rows: typeof State.Type) => [
  "<managed-shell-state>",
  "Host-observed jobs for this session and Location (latest 20). These survive context compaction.",
  JSON.stringify(rows),
  "Wait for the actual computation handle using bash_job wait; a wait limit does not stop it.",
  "Do not substitute sleep/tail jobs for completion. A failed/timed_out/interrupted job needs diagnosis and checkpoint-based recovery, not more waiting.",
  "Process success does not prove scientific coverage. Inspect outputs before claiming completion.",
  "</managed-shell-state>",
].join("\n")
