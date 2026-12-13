import { $ } from "bun"
import { downloadCliToResources } from "./utils"

await $`bun run install-electron`

await $`bun ./scripts/copy-icons.ts ${process.env.POLYMATH_CHANNEL ?? "dev"}`

await $`cd ../polymath && bun script/build-node.ts`
await downloadCliToResources()
