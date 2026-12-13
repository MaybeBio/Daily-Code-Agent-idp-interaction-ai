export * as File from "./file"

import { Revert } from "@polymath-ai/schema/revert"

export const Diff = Revert.FileDiff
export type Diff = typeof Diff.Type
