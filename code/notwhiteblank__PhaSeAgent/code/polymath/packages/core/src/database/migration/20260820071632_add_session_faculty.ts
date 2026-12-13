import { Effect } from "effect"
import type { DatabaseMigration } from "../migration"

export default {
  id: "20260820071632_add_session_faculty",
  up(tx) {
    return Effect.gen(function* () {
      yield* tx.run(`ALTER TABLE \`session\` ADD \`faculty\` text;`)
      yield* tx.run(`ALTER TABLE \`session\` ADD \`name\` text;`)
    })
  },
} satisfies DatabaseMigration.Migration
