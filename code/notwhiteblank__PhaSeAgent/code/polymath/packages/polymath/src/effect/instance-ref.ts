import { Context } from "effect"
import type { InstanceContext } from "@/project/instance-context"
import type { WorkspaceV2 } from "@polymath-ai/core/workspace"

export const InstanceRef = Context.Reference<InstanceContext | undefined>("~polymath/InstanceRef", {
  defaultValue: () => undefined,
})

export const WorkspaceRef = Context.Reference<WorkspaceV2.ID | undefined>("~polymath/WorkspaceRef", {
  defaultValue: () => undefined,
})
