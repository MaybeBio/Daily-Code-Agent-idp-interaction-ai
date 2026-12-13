import { Faculty } from "@polymath-ai/core/faculty"
import { Environment } from "@polymath-ai/core/environment"
import { InvalidRequestError } from "@polymath-ai/protocol/errors"
import { Effect } from "effect"
import { HttpApiBuilder } from "effect/unstable/httpapi"
import { Api } from "../api"
import { response } from "../location"

export const FacultyHandler = HttpApiBuilder.group(Api, "server.faculty", (handlers) =>
  handlers
    .handle("faculty.list", () =>
      response(
        Effect.gen(function* () {
          const faculty = yield* Faculty.Service
          return (yield* faculty.all()).map(Faculty.metadata)
        }),
      ),
    )
    .handle("faculty.env", ({ params }) =>
      response(
        Effect.gen(function* () {
          const faculties = yield* Faculty.Service
          const environments = yield* Environment.Service
          const faculty = yield* faculties.get(params.name)
          if (!faculty)
            return yield* new InvalidRequestError({ message: `Faculty not found: ${params.name}`, field: "name" })
          const statuses = yield* environments
            .status(faculty.environments ?? [])
            .pipe(
              Effect.mapError(
                (error) =>
                  new InvalidRequestError({ message: `Invalid environment: ${error.name}`, field: "environments" }),
              ),
            )
          return statuses.map((item) => ({
            env: item.name,
            path: item.path,
            exists: item.exists,
            manifest: item.manifest,
          }))
        }),
      ),
    ),
)
