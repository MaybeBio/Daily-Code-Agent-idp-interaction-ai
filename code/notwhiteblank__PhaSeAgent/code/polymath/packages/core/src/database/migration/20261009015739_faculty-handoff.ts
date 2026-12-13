import { Effect } from "effect"
import type { DatabaseMigration } from "../migration"

export default {
  id: "20261009015739_faculty-handoff",
  up(tx) {
    return Effect.gen(function* () {
      yield* tx.run(`ALTER TABLE \`session\` ADD \`faculty_applied\` text;`)
      yield* tx.run(`ALTER TABLE \`session\` ADD \`faculty_applied_selected\` integer DEFAULT false NOT NULL;`)
      yield* tx.run(`ALTER TABLE \`session\` ADD \`faculty_applied_seq\` integer DEFAULT -1 NOT NULL;`)
      yield* tx.run(`ALTER TABLE \`session\` ADD \`faculty_handoff\` text;`)
      yield* tx.run(`ALTER TABLE \`session\` ADD \`faculty_completed_handoff\` text;`)
      yield* tx.run(
        `UPDATE \`session\` SET \`faculty_applied\` = \`faculty\`, \`faculty_applied_selected\` = \`faculty_selected\` OR \`faculty\` IS NOT NULL;`,
      )
    })
  },
} satisfies DatabaseMigration.Migration
