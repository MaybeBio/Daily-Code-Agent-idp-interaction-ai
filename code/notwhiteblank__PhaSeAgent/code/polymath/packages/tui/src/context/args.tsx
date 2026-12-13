import { createSimpleContext } from "./helper"

export interface Args {
  model?: string
  agent?: string
  faculty?: string
  prompt?: string
  continue?: boolean
  sessionID?: string
  fork?: boolean
  auto?: boolean
  fullAuto?: boolean
  sandbox?: "read-only" | "default" | "auto" | "auto-full" | "full-access"
}

export const { use: useArgs, provider: ArgsProvider } = createSimpleContext({
  name: "Args",
  init: (props: Args) => props,
})
