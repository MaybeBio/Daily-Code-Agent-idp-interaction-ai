import { describe, expect, beforeAll, afterAll } from "bun:test"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { Effect } from "effect"
import { FacultyDiscovery } from "../../src/faculty/discovery"
import { Global } from "@polymath-ai/core/global"
import { Filesystem } from "@/util/filesystem"
import { rm } from "fs/promises"
import path from "path"
import { testEffect } from "../lib/effect"

let server: ReturnType<typeof Bun.serve>
let downloadCount = 0
let facultyVersion = "1"
let facultyContent = "# Faculty v1"
let facultyDownloadCount = 0
let facultyFiles = ["faculty.md"]

const cacheDir = path.join(Global.Path.cache, "faculties")
const it = testEffect(LayerNode.compile(LayerNode.group([FacultyDiscovery.node, FSUtil.node])))

beforeAll(async () => {
  await rm(cacheDir, { recursive: true, force: true })

  server = Bun.serve({
    port: 0,
    async fetch(req) {
      const url = new URL(req.url)

      if (url.pathname === "/mutable/index.json") {
        return Response.json({ faculties: [{ name: "mutable", version: facultyVersion, files: facultyFiles }] })
      }
      if (url.pathname === "/mutable/mutable/faculty.md") {
        facultyDownloadCount++
        return new Response(facultyContent)
      }
      if (url.pathname === "/mutable/mutable/old.md") return new Response("old reference")

      if (url.pathname === "/.well-known/faculties/index.json") {
        return Response.json({
          faculties: [
            { name: "test-faculty", files: ["faculty.md"], version: "1.0.0" },
            { name: "test-faculty-no-md", files: ["prompt.md"], version: "1.0.0" },
          ],
        })
      }
      if (url.pathname === "/.well-known/faculties/test-faculty/faculty.md") {
        downloadCount++
        return new Response("---\nname: test-faculty\n---\nYou are a test faculty remote.")
      }
      if (url.pathname === "/.well-known/faculties/test-faculty-no-md/faculty.md") {
        downloadCount++
        return new Response("Not Found", { status: 404 })
      }

      return new Response("Not Found", { status: 404 })
    },
  })
})

afterAll(async () => {
  void server?.stop()
  await rm(cacheDir, { recursive: true, force: true })
})

describe("FacultyDiscovery.pull", () => {
  it.live("downloads faculties from remote url", () =>
    Effect.gen(function* () {
      const fsys = yield* FSUtil.Service
      const discovery = yield* FacultyDiscovery.Service
      const url = `http://localhost:${server.port}/.well-known/faculties/`
      const dirs = yield* discovery.pull(url)
      expect(dirs.length).toBeGreaterThan(0)
      for (const dir of dirs) {
        expect(dir).toStartWith(cacheDir)
        const md = path.join(dir, "faculty.md")
        expect(yield* fsys.existsSafe(md)).toBe(true)
      }
    }),
  )

  it.live("returns empty array for invalid url", () =>
    Effect.gen(function* () {
      const discovery = yield* FacultyDiscovery.Service
      const dirs = yield* discovery.pull(`http://localhost:${server.port}/invalid-url/`)
      expect(dirs).toEqual([])
    }),
  )

  it.live("returns empty array for non-json response", () =>
    Effect.gen(function* () {
      const discovery = yield* FacultyDiscovery.Service
      const dirs = yield* discovery.pull(`http://localhost:${server.port}/some-other-path/`)
      expect(dirs).toEqual([])
    }),
  )

  it.live("caches downloaded files on second pull", () =>
    Effect.gen(function* () {
      yield* Effect.promise(() => rm(cacheDir, { recursive: true, force: true }))
      downloadCount = 0
      const discovery = yield* FacultyDiscovery.Service
      const url = `http://localhost:${server.port}/.well-known/faculties/`

      const first = yield* discovery.pull(url)
      expect(first.length).toBeGreaterThan(0)
      const firstCount = downloadCount
      expect(firstCount).toBeGreaterThan(0)

      const second = yield* discovery.pull(url)
      expect(second.length).toBe(first.length)
      expect(second.sort()).toEqual(first.sort())

      expect(downloadCount).toBe(firstCount)
    }),
  )

  it.live("refreshes a remote faculty when its version changes", () =>
    Effect.gen(function* () {
      yield* Effect.promise(() => rm(cacheDir, { recursive: true, force: true }))
      facultyVersion = "1"
      facultyContent = "# Faculty v1"
      facultyDownloadCount = 0
      facultyFiles = ["faculty.md", "old.md"]
      const discovery = yield* FacultyDiscovery.Service
      const url = `http://localhost:${server.port}/mutable/`

      const first = yield* discovery.pull(url)
      expect(first.length).toBe(1)
      expect(yield* Effect.promise(() => Bun.file(path.join(first[0], "faculty.md")).text())).toBe("# Faculty v1")

      facultyVersion = "2"
      facultyContent = "# Faculty v2"
      facultyFiles = ["faculty.md"]
      yield* discovery.pull(url)
      expect(yield* Effect.promise(() => Bun.file(path.join(first[0], "faculty.md")).text())).toBe("# Faculty v2")
      expect(facultyDownloadCount).toBe(2)

      yield* discovery.pull(url)
      expect(facultyDownloadCount).toBe(2)
    }),
  )

  it.live("skips faculties without faculty.md in index", () =>
    Effect.gen(function* () {
      yield* Effect.promise(() => rm(cacheDir, { recursive: true, force: true }))
      const discovery = yield* FacultyDiscovery.Service
      const url = `http://localhost:${server.port}/.well-known/faculties/`
      const dirs = yield* discovery.pull(url)
      // test-faculty-no-md should be skipped (no faculty.md)
      const names = dirs.map((d) => d.split(path.sep).pop())
      expect(names).toContain("test-faculty")
      expect(names).not.toContain("test-faculty-no-md")
    }),
  )
})