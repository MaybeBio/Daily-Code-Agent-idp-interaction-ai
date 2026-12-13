export * as ConfigFaculty from "./faculty"

import path from "path"
import { Glob } from "@polymath-ai/core/util/glob"
import { ConfigFacultyV1 } from "@polymath-ai/core/v1/config/faculty"
import { configEntryNameFromPath } from "./entry-name"
import * as ConfigMarkdown from "./markdown"
import { ConfigParse } from "./parse"

export async function load(dir: string) {
  const result: Record<string, ConfigFacultyV1.Info> = {}
  for (const item of await Glob.scan("{faculty,faculties}/**/*.md", {
    cwd: dir,
    absolute: true,
    dot: true,
    symlink: true,
  })) {
    const md = await ConfigMarkdown.parse(item).catch(() => undefined)
    if (!md) continue

    const name = configEntryNameFromPath(path.relative(dir, item), ["faculty/", "faculties/"])

    const config = {
      name,
      ...md.data,
      source_base: path.dirname(item),
      prompt: md.content.trim(),
    }
    result[config.name] = ConfigParse.schema(ConfigFacultyV1.Info, config, item)
  }
  return result
}
