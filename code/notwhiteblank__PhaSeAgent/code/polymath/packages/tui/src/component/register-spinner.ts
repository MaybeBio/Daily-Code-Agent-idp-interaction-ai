import { getComponentCatalogue } from "@opentui/solid/components"
import { registerSpinner } from "opentui-spinner/solid"

export function registerPolymathSpinner() {
  if (!getComponentCatalogue().spinner) registerSpinner()
}
