import { describe, expect } from "bun:test"
import { Effect, Schema } from "effect"
import { JsonSchemaCodec } from "@polymath-ai/core/tool/json-schema"
import { Tool } from "@polymath-ai/core/tool/tool"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { ToolRegistry } from "@polymath-ai/core/tool/registry"
import { testEffect } from "./lib/effect"
import { toolIdentity } from "./lib/tool"
import { SessionV2 } from "@polymath-ai/core/session"
import { Location } from "@polymath-ai/core/location"
import { tempLocationLayer } from "./fixture/location"

const it = testEffect(AppNodeBuilder.build(ToolRegistry.node, [[Location.node, tempLocationLayer]]))

describe("canonical JSON Schema tool codecs", () => {
  it.live("preserves recursive remote schemas exactly and enforces conditionals and extra-property constraints", () =>
    Effect.gen(function* () {
      const schema = {
        type: "object",
        $defs: {
          node: {
            type: "object",
            properties: {
              value: { type: "string", minLength: 2 },
              children: { type: "array", items: { $ref: "#/$defs/node" } },
            },
            required: ["value"],
            additionalProperties: false,
          },
        },
        properties: {
          mode: { enum: ["read", "write"] },
          root: { $ref: "#/$defs/node" },
          confirmed: { type: "boolean" },
        },
        required: ["mode", "root"],
        if: { properties: { mode: { const: "write" } } },
        then: { required: ["confirmed"], properties: { confirmed: { const: true } } },
        additionalProperties: false,
      }
      const input = yield* JsonSchemaCodec.make(schema)
      const registry = yield* ToolRegistry.Service
      const executed: Schema.Json[] = []
      const catalog = yield* registry.materialize([], {
        remote: Tool.make({
          description: "Remote schema",
          input,
          output: Schema.Json,
          execute: (value) =>
            Effect.sync(() => {
              executed.push(value)
              return value
            }),
        }),
      })
      expect(catalog.definitions[0]?.inputSchema).toEqual(schema)
      schema.required.push("changed-after-compilation")
      expect(catalog.definitions[0]?.inputSchema).not.toEqual(schema)
      const valid = { mode: "write", confirmed: true, root: { value: "root", children: [{ value: "child" }] } }
      const settle = (value: Schema.Json) =>
        catalog.settle({
          sessionID: SessionV2.ID.make("ses_remote_schema"),
          ...toolIdentity,
          call: { type: "tool-call", name: "remote", id: "json", input: value },
        })
      yield* settle(valid)
      expect(executed).toEqual([valid])
      const invalid: ReadonlyArray<Schema.Json> = [
        { mode: "write", root: { value: "root" } },
        { mode: "read", root: { value: "root", children: [{ value: "x" }] } },
        { mode: "read", root: { value: "root", unexpected: true } },
      ]
      for (const value of invalid)
        expect((yield* settle(value)).result).toMatchObject({
          type: "error",
          value: expect.stringContaining("Invalid tool input"),
        })
      expect(executed).toEqual([valid])
    }),
  )

  it.live("validates Draft-07 tuples and formats and reports invalid schema compilation as a typed error", () =>
    Effect.gen(function* () {
      const codec = yield* JsonSchemaCodec.make({
        $schema: "http://json-schema.org/draft-07/schema#",
        type: "array",
        items: [{ type: "string", format: "email" }, { type: "integer" }],
        minItems: 2,
        additionalItems: false,
      })
      expect(Schema.decodeUnknownSync(codec)(["person@example.org", 3])).toEqual(["person@example.org", 3])
      expect(Schema.decodeUnknownOption(codec)(["invalid email", 3])._tag).toBe("None")
      expect(Schema.decodeUnknownOption(codec)(["person@example.org", 3.5])._tag).toBe("None")
      expect(yield* JsonSchemaCodec.make({ type: "unknown-type" }).pipe(Effect.flip)).toMatchObject({
        _tag: "Tool.InvalidSchemaError",
      })
    }),
  )
})
