export * as ReadTool from "./read"

import { ToolFailure } from "@polymath-ai/llm"
import { Effect, Layer, Schema } from "effect"
import { makeLocationNode } from "../effect/app-node"
import { FileSystem } from "../filesystem"
import { Image } from "../image"
import { LocationMutation } from "../location-mutation"
import { PermissionV2 } from "../permission"
import { AbsolutePath } from "../schema"
import { ReadToolFileSystem } from "./read-filesystem"
import { ToolRegistry } from "./registry"
import { Tool } from "./tool"
import { Tools } from "./tools"

export const name = "read"
const SUPPORTED_IMAGE_MIMES = new Set(["image/jpeg", "image/png", "image/gif", "image/webp"])
const LocationInput = Schema.Struct({
  path: Schema.String,
  offset: ReadToolFileSystem.PageInput.fields.offset.annotate({
    description: "The 1-based directory entry or text line offset to start reading from",
  }),
  limit: ReadToolFileSystem.PageInput.fields.limit.annotate({
    description: "The maximum number of directory entries or text lines to read",
  }),
})
const Input = LocationInput
const Output = Schema.Union([FileSystem.Content, ReadToolFileSystem.TextPage, ReadToolFileSystem.ListPage])

const layer = Layer.effectDiscard(
  Effect.gen(function* () {
    const tools = yield* Tools.Service
    const reader = yield* ReadToolFileSystem.Service
    const mutation = yield* LocationMutation.Service
    const image = yield* Image.Service
    const permission = yield* PermissionV2.Service

    yield* tools
      .register({
        [name]: Tool.make({
          description:
            "Read a text file, supported image, or PDF; page through a large UTF-8 text file by line offset; or list a directory page. Images and PDFs are returned as native attachments and require a model and provider that support their input format. Offset and limit apply only to text lines or directory entries, not PDF pages. Relative paths resolve from the current location; absolute paths inside it are accepted, and shared reference resources can be read by absolute path. The active sandbox policy controls other external paths.",
          input: Input,
          output: Output,
          toModelOutput: ({ input, output }) => {
            if (
              !("encoding" in output) ||
              output.encoding !== "base64" ||
              (!SUPPORTED_IMAGE_MIMES.has(output.mime) && output.mime !== "application/pdf")
            )
              return []
            return [
              {
                type: "text",
                text: output.mime === "application/pdf" ? "PDF read successfully" : "Image read successfully",
              },
              { type: "file", data: output.content, mime: output.mime, name: input.path },
            ]
          },
          execute: (input, context) => {
            return Effect.gen(function* () {
              const source = {
                type: "tool" as const,
                messageID: context.assistantMessageID,
                callID: context.toolCallID,
              }
              const target = yield* mutation.resolve({ path: input.path, kind: "directory" })
              const external = target.externalDirectory
              if (external)
                yield* permission.assert({
                  ...LocationMutation.externalDirectoryPermission(external),
                  metadata: { access: "read", filepath: target.canonical },
                  sessionID: context.sessionID,
                  agent: context.agent,
                  policy: context.policy,
                  source,
                })
              const resource = target.resource
              const absolute = AbsolutePath.make(target.canonical)
              yield* permission.assert({
                action: name,
                resources: [resource],
                save: ["*"],
                metadata: { filepath: target.canonical },
                sessionID: context.sessionID,
                agent: context.agent,
                policy: context.policy,
                source,
              })
              const type = yield* reader.inspect(absolute)
              if (type === "directory")
                return yield* reader.list(absolute, { offset: input.offset, limit: input.limit })
              const content = yield* reader.read(absolute, resource, {
                offset: input.offset,
                limit: input.limit,
              })
              if ("encoding" in content && content.encoding === "base64" && SUPPORTED_IMAGE_MIMES.has(content.mime)) {
                return yield* image
                  .normalize(resource, { ...content, encoding: "base64" })
                  .pipe(Effect.catchTag("Image.ResizerUnavailableError", () => Effect.succeed(content)))
              }
              if ("encoding" in content && content.encoding === "base64" && content.mime !== "application/pdf")
                return yield* Effect.fail(new ReadToolFileSystem.BinaryFileError({ resource }))
              return content
            }).pipe(
              Effect.mapError((error) => {
                const message =
                  error instanceof PermissionV2.CorrectedError
                    ? error.feedback
                    : error instanceof ReadToolFileSystem.BinaryFileError ||
                  error instanceof ReadToolFileSystem.MediaIngestLimitError ||
                  error instanceof Image.DecodeError ||
                  error instanceof Image.SizeError
                    ? error.message
                    : `Unable to read ${input.path}`
                return new ToolFailure({ message })
              }),
            )
          },
        }),
      })
      .pipe(Effect.orDie)
  }),
)

export const node = makeLocationNode({
  name: "tool/read",
  layer,
  deps: [ToolRegistry.node, ReadToolFileSystem.node, LocationMutation.node, Image.node, PermissionV2.node],
})
