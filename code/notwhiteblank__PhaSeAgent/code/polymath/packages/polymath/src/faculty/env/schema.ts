export * as EnvSchema from "./schema"

import { Schema } from "effect"

export const EnvName = Schema.String.check(Schema.isPattern(/^[a-z0-9][a-z0-9-]*$/)).annotate({
  identifier: "FacultyEnvName",
})
export type EnvName = Schema.Schema.Type<typeof EnvName>
