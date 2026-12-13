import { Effect } from "effect"
import type { DatabaseMigration } from "../migration"

export default {
  id: "20261008160545_faculty-selection",
  up(tx) {
    return Effect.gen(function* () {
      yield* tx.run(`ALTER TABLE \`session\` ADD \`faculty_selected\` integer DEFAULT false NOT NULL;`)
    })
  },
} satisfies DatabaseMigration.Migration
