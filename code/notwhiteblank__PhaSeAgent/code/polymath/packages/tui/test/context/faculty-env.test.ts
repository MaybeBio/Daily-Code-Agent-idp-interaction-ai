import { describe, expect, test } from "bun:test"
import type { FacultyEnvStatus } from "@polymath-ai/sdk/v2"
import { facultyEnvBadge, type FacultyEnvMap } from "../../src/context/faculty-env"

const installed = (env: string): FacultyEnvStatus => ({ env, path: `/envs/${env}`, manifest: "# env" })
const missing = (env: string): FacultyEnvStatus => ({ env, path: `/envs/${env}`, manifest: undefined })

describe("facultyEnvBadge", () => {
  test("no faculty or unknown faculty yields no badge", () => {
    expect(facultyEnvBadge({}, undefined)).toBeUndefined()
    expect(facultyEnvBadge({}, "cell")).toBeUndefined()
    expect(facultyEnvBadge({ cell: [] }, "cell")).toBeUndefined()
  })

  test("all installed yields no badge", () => {
    const map: FacultyEnvMap = { cell: [installed("py"), installed("r")] }
    expect(facultyEnvBadge(map, "cell")).toBeUndefined()
  })

  test("any missing env shows degraded", () => {
    expect(facultyEnvBadge({ cell: [missing("py")] }, "cell")).toBe("degraded")
    expect(facultyEnvBadge({ cell: [installed("py"), missing("r")] }, "cell")).toBe("degraded")
  })

  test("other faculties do not affect the badge", () => {
    expect(facultyEnvBadge({ other: [missing("x")] }, "cell")).toBeUndefined()
  })
})
