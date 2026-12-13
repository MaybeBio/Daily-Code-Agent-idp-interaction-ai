export * as SessionRunner from "./index"

import type { LLMError } from "@polymath-ai/llm"
import { Context, Effect } from "effect"
import { SessionSchema } from "../schema"
import type { ContextSnapshotDecodeError, MessageDecodeError, NotFoundError } from "../error"
import { SessionRunnerModel } from "./model"
import type { SystemContext } from "../../system-context/index"
import type { ToolOutputStore } from "../../tool-output-store"
import type { SessionPolicy } from "../policy"
import type { Tool } from "../../tool/tool"
import type { SessionHandoff } from "../handoff"

export type RunError =
  | NotFoundError
  | LLMError
  | SessionRunnerModel.Error
  | MessageDecodeError
  | ContextSnapshotDecodeError
  | SystemContext.InitializationBlocked
  | ToolOutputStore.Error
  | SessionPolicy.Error
  | Tool.RegistrationError
  | SessionHandoff.ConflictError
  | SessionHandoff.FailedError

/** Runs one local continuation from already-recorded Session history. */
export interface Interface {
  /** Drains eligible durable work. Explicit runs perform one provider attempt even when no work is eligible. */
  readonly run: (input: {
    readonly sessionID: SessionSchema.ID
    readonly force: boolean
  }) => Effect.Effect<void, RunError>
}

export class Service extends Context.Service<Service, Interface>()("@polymath/v2/SessionRunner") {}
