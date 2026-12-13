export * as JsonSchemaCodec from "./json-schema"

import { Effect, JsonSchema, Schema } from "effect"

const projections = new WeakMap<Schema.Top, JsonSchema.JsonSchema>()

export class InvalidSchemaError extends Schema.TaggedErrorClass<InvalidSchemaError>()("Tool.InvalidSchemaError", {
  message: Schema.String,
}) {}

/** Load the dialect-aware compiler only when an external JSON Schema is used. */
export const compiler = Effect.gen(function* () {
  const modules = yield* Effect.promise(() =>
    Promise.all([import("ajv"), import("ajv/dist/2020.js"), import("ajv-formats")]),
  )
  return (source: JsonSchema.JsonSchema) => {
    const engine =
      typeof source.$schema === "string" && source.$schema.includes("draft-07")
        ? new modules[0].Ajv({ strict: false, allErrors: true })
        : new modules[1].Ajv2020({ strict: false, allErrors: true })
    modules[2].default(engine)
    return engine.compile(source)
  }
})

/** Preserve the remote schema exactly while validating with its JSON Schema dialect. */
export const make = Effect.fn("JsonSchemaCodec.make")(function* (schema: JsonSchema.JsonSchema) {
  const compile = yield* compiler
  const source = structuredClone(schema)
  const validate = yield* Effect.try({
    try: () => compile(source),
    catch: (error) => new InvalidSchemaError({ message: error instanceof Error ? error.message : String(error) }),
  })
  const codec = Schema.Json.check(
    Schema.makeFilter(
      (value) =>
        validate(value) ||
        validate.errors?.map((error) => `${error.instancePath || "/"} ${error.message}`).join("; ") ||
        "Invalid JSON Schema input",
    ),
  )
  projections.set(codec, source)
  return codec
})

export const projection = (schema: Schema.Top) => projections.get(schema)
