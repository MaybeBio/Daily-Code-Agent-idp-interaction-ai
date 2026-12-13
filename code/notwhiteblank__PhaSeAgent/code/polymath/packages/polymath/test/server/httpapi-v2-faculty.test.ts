import path from "path"
import { afterEach, describe, expect } from "bun:test"
import { Effect, Schema } from "effect"
import { Faculty } from "@polymath-ai/schema/faculty"
import { Location } from "@polymath-ai/schema/location"
import { disposeAllInstances, tmpdirScoped } from "../fixture/fixture"
import { resetDatabase } from "../fixture/db"
import { testEffect } from "../lib/effect"
import { httpApiLayer, requestInDirectory } from "./httpapi-layer"

const it = testEffect(httpApiLayer)
const Response = Location.response(Schema.Array(Faculty.Metadata))

afterEach(async () => {
  await disposeAllInstances()
  await resetDatabase()
})

describe("native Faculty discovery HttpApi", () => {
  it.live("inspects only declared shared environments and rejects unknown Faculties", () =>
    Effect.gen(function* () {
      const directory = yield* tmpdirScoped({
        git: true,
        config: {
          faculty: {
            selected: { environments: ["native-faculty-env-fixture"] },
            empty: {},
          },
        },
      })
      const response = yield* requestInDirectory("/api/faculty/selected/env", directory)
      expect(response.status).toBe(200)
      const body = Schema.decodeUnknownSync(Location.response(Schema.Array(Faculty.EnvironmentStatus)))(
        yield* response.json,
      )
      expect(String(body.location.directory)).toBe(directory)
      expect(body.data).toEqual([expect.objectContaining({ env: "native-faculty-env-fixture", exists: false })])
      expect(body.data[0]?.path.endsWith("faculty-envs/envs/native-faculty-env-fixture")).toBe(true)
      const empty = yield* requestInDirectory("/api/faculty/empty/env", directory)
      expect(empty.status).toBe(200)
      expect(yield* empty.json).toMatchObject({ data: [] })
      const missing = yield* requestInDirectory("/api/faculty/missing/env", directory)
      expect(missing.status).toBe(400)
      expect(yield* missing.json).toMatchObject({ _tag: "InvalidRequestError", field: "name" })
    }),
  )

  it.live("lists native definitions at the requested Location without inline server secrets", () =>
    Effect.gen(function* () {
      const directory = yield* tmpdirScoped({
        git: true,
        config: {
          faculty: {
            review: {
              description: "Review evidence",
              model: "fixture/review",
              skills: [],
              mcp: {
                papers: { type: "remote", url: "https://example.test/mcp", headers: { Authorization: "super-secret" } },
              },
              context: "isolate",
              environments: ["analysis"],
            },
            hidden: { hidden: true },
            disabled: { disable: true },
          },
        },
      })
      yield* Effect.promise(() =>
        Bun.write(
          path.join(directory, ".polymath", "faculty", "markdown.md"),
          "---\nname: markdown\ndescription: Markdown Faculty\n---\nPrivate instruction body",
        ),
      )
      const response = yield* requestInDirectory("/api/faculty", directory)
      expect(response.status).toBe(200)
      const raw = yield* response.json
      const body = Schema.decodeUnknownSync(Response)(raw)
      expect(String(body.location.directory)).toBe(directory)
      expect(body.data.map((item) => item.name)).toEqual(["hidden", "markdown", "review"])
      expect(body.data.find((item) => item.name === "review")).toMatchObject({
        model: { providerID: "fixture", id: "review" },
        skills: [],
        mcp: ["papers"],
        context: "isolate",
        environments: ["analysis"],
        workdir: { policy: "inherit" },
      })
      expect(body.data.find((item) => item.name === "hidden")?.hidden).toBe(true)
      expect(body.data.find((item) => item.name === "markdown")?.skills).toBeUndefined()
      expect(JSON.stringify(raw)).not.toContain("super-secret")
      expect(JSON.stringify(raw)).not.toContain("example.test")
      expect(JSON.stringify(raw)).not.toContain("Private instruction body")
    }),
  )
})
