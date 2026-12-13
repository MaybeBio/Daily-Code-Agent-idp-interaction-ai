import { Effect } from "effect"
import type { DatabaseMigration } from "../migration"

export default {
  id: "20261009021958_faculty-context-owner",
  up(tx) {
    return Effect.gen(function* () {
      yield* tx.run(`ALTER TABLE \`session_context_epoch\` ADD \`faculty\` text;`)
      yield* tx.run(`ALTER TABLE \`session_context_epoch\` ADD \`faculty_selected\` integer DEFAULT false NOT NULL;`)
    })
  },
} satisfies DatabaseMigration.Migration
