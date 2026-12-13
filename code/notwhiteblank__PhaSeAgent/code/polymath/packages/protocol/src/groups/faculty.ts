import { Faculty } from "@polymath-ai/schema/faculty"
import { Location } from "@polymath-ai/schema/location"
import { Schema } from "effect"
import { HttpApiEndpoint, HttpApiGroup, OpenApi } from "effect/unstable/httpapi"
import { LocationQuery, locationQueryOpenApi } from "./location"
import { InvalidRequestError } from "../errors"

export const FacultyGroup = HttpApiGroup.make("server.faculty")
  .add(
    HttpApiEndpoint.get("faculty.list", "/api/faculty", {
      query: LocationQuery,
      success: Location.response(Schema.Array(Faculty.Metadata)),
    })
      .annotateMerge(locationQueryOpenApi)
      .annotateMerge(
        OpenApi.annotations({
          identifier: "v2.faculty.list",
          summary: "List faculties",
          description:
            "Retrieve Faculty selection metadata for a Location. Omitted capability lists are unrestricted; empty lists disable all. Inline server credentials and instruction bodies are excluded.",
        }),
      ),
  )
  .add(
    HttpApiEndpoint.get("faculty.env", "/api/faculty/:name/env", {
      params: Schema.Struct({ name: Faculty.Name }),
      query: LocationQuery,
      success: Location.response(Schema.Array(Faculty.EnvironmentStatus)),
      error: InvalidRequestError,
    })
      .annotateMerge(locationQueryOpenApi)
      .annotateMerge(
        OpenApi.annotations({
          identifier: "v2.faculty.env",
          summary: "Get shared Faculty environment status",
          description:
            "Inspect environments declared by a Faculty at this Location. Does not install or modify environments.",
        }),
      ),
  )
