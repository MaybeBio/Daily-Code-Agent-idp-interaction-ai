export * as SessionHandoff from "./session-handoff"

import { Schema } from "effect"
import { Faculty } from "./faculty"
import { Model } from "./model"
import { DateTimeUtcFromMillis, NonNegativeInt, optional } from "./schema"
import { SessionMessage } from "./session-message"

export interface Prepared extends Schema.Schema.Type<typeof Prepared> {}
export const Prepared = Schema.Struct({
  summary: Schema.String,
  recent: Schema.String,
  notePath: Schema.String,
}).annotate({ identifier: "Session.Handoff.Prepared" })

export interface State extends Schema.Schema.Type<typeof State> {}
export const State = Schema.Struct({
  id: SessionMessage.ID,
  from: Schema.NullOr(Faculty.Name),
  to: Schema.NullOr(Faculty.Name),
  policy: Faculty.ContextPolicy,
  ceremony: Schema.Boolean,
  boundarySeq: NonNegativeInt,
  inputs: Schema.Array(SessionMessage.ID),
  model: Model.Ref.pipe(optional),
  description: Schema.String.pipe(optional),
  contextNeeds: Schema.String.pipe(optional),
  environments: Schema.Array(Schema.String),
  time: DateTimeUtcFromMillis,
  prepared: Prepared.pipe(optional),
  error: Schema.String.pipe(optional),
}).annotate({ identifier: "Session.Handoff.State" })
