/// <reference path="../markdown.d.ts" />

export * as SkillPlugin from "./skill"

import { define } from "./internal"
import { Effect } from "effect"
import { AbsolutePath } from "../schema"
import { SkillV2 } from "../skill"
import customizePolymathContent from "./skill/customize-polymath.md" with { type: "text" }

export const CustomizePolymathContent = customizePolymathContent

export const Plugin = define({
  id: "skill",
  effect: Effect.fn(function* (ctx) {
    yield* ctx.skill.transform((draft) => {
      draft.source(
        SkillV2.EmbeddedSource.make({
          type: "embedded",
          skill: SkillV2.Info.make({
            name: "customize-polymath",
            description:
              "Use ONLY when the user is editing or creating polymath's own configuration: polymath.json, polymath.jsonc, files under .polymath/, or files under ~/.config/polymath/. Also use when creating or fixing polymath agents, subagents, commands, skills, plugins, MCP servers, or permission rules. Do not use for the user's own application code, or for any project that is not configuring polymath itself.",
            location: AbsolutePath.make("/builtin/customize-polymath.md"),
            content: CustomizePolymathContent,
          }),
        }),
      )
    })
  }),
})
