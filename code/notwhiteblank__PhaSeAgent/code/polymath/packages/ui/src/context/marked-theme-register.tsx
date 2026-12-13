import { registerCustomTheme } from "@pierre/diffs"
import { PolymathTheme } from "./marked-theme"

let registered = false

export function registerPolymathTheme() {
  if (registered) return
  registered = true
  registerCustomTheme("Polymath", () => Promise.resolve(PolymathTheme))
}
