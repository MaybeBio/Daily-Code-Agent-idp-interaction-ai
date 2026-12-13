import type { FacultyEnvStatus } from "@polymath-ai/sdk/v2"

export type FacultyEnvMap = Record<string, FacultyEnvStatus[]>

export type FacultyEnvBadge = "degraded"

export function facultyEnvBadge(map: FacultyEnvMap, faculty: string | undefined): FacultyEnvBadge | undefined {
  if (!faculty) return undefined
  const statuses = map[faculty]
  if (!statuses || statuses.length === 0) return undefined
  return statuses.some((status) => status.manifest === undefined) ? "degraded" : undefined
}
