import { describe, expect } from "bun:test"
import { Effect } from "effect"
import { LLM, Message, ToolCallPart } from "../../src"
import { LLMClient } from "../../src/route"
import { AmazonBedrock, Anthropic, Google, OpenAI } from "../../src/providers"
import { BedrockMedia } from "../../src/protocols/utils/bedrock-media"
import { it } from "../lib/effect"

const pdf = Buffer.from("%PDF-1.4\n%%EOF\n").toString("base64")
const uri = `data:application/pdf;base64,${pdf}`
const file = { type: "file" as const, uri, mime: "application/pdf", name: "paper.pdf" }
const text = "PDF read successfully"
const openai = OpenAI.configure({ apiKey: "test" })
const document = { type: "document", source: { type: "base64", media_type: "application/pdf", data: pdf } }
const inline = { inlineData: { mimeType: "application/pdf", data: pdf } }
const bedrock = { document: { format: "pdf", name: "paper pdf", source: { bytes: pdf } } }
const input = { type: "input_file", filename: "paper.pdf", file_data: uri }

it.effect("normalizes PDF paths into valid Bedrock document names", () =>
  Effect.gen(function* () {
    for (const [filename, name] of [
      ["/workspace/paper.pdf", "paper pdf"],
      ["C:\\workspace\\a___paper (1).pdf", "a paper (1) pdf"],
      ["文档", "document"],
      ["x".repeat(220), "x".repeat(200)],
    ]) {
      const block = yield* BedrockMedia.lower({ type: "media", mediaType: "application/pdf", data: uri, filename })
      expect(block).toEqual({ document: { format: "pdf", name, source: { bytes: pdf } } })
    }
  }),
)

const cases = [
  {
    name: "OpenAI Responses",
    model: openai.responses("gpt-4.1"),
    user: { input: [{ role: "user", content: [input] }] },
    tool: {
      input: [
        { type: "function_call", call_id: "call_pdf", name: "read", arguments: '{"path":"paper.pdf"}' },
        { type: "function_call_output", call_id: "call_pdf", output: [{ type: "input_text", text }, input] },
      ],
    },
  },
  {
    name: "OpenAI Chat",
    model: openai.chat("gpt-4.1"),
    user: {
      messages: [{ role: "user", content: [{ type: "file", file: { filename: "paper.pdf", file_data: uri } }] }],
    },
    tool: {
      messages: [
        { role: "assistant" },
        { role: "tool", tool_call_id: "call_pdf", content: text },
        { role: "user", content: [{ type: "file", file: { filename: "paper.pdf", file_data: uri } }] },
      ],
    },
  },
  {
    name: "Anthropic Messages",
    model: Anthropic.configure({ apiKey: "test" }).model("claude-sonnet-4-6"),
    user: { messages: [{ role: "user", content: [document] }] },
    tool: {
      messages: [
        { role: "assistant" },
        {
          role: "user",
          content: [{ type: "tool_result", tool_use_id: "call_pdf", content: [{ type: "text", text }, document] }],
        },
      ],
    },
  },
  {
    name: "Gemini",
    model: Google.configure({ apiKey: "test" }).model("gemini-2.5-pro"),
    user: { contents: [{ role: "user", parts: [inline] }] },
    tool: {
      contents: [
        { role: "model" },
        {
          role: "user",
          parts: [{ functionResponse: { name: "read", response: { name: "read", content: text } } }, inline],
        },
      ],
    },
  },
  {
    name: "Bedrock Converse",
    model: AmazonBedrock.configure({ baseURL: "https://bedrock.test", apiKey: "test" }).model("claude"),
    user: { messages: [{ role: "user", content: [bedrock] }] },
    tool: {
      messages: [
        { role: "assistant" },
        { role: "user", content: [{ toolResult: { toolUseId: "call_pdf", content: [{ text }, bedrock] } }] },
      ],
    },
  },
]

for (const entry of cases) {
  describe(`${entry.name} PDF attachments`, () => {
    it.effect("prepares raw base64, data URL, and byte PDF inputs as native documents", () =>
      Effect.gen(function* () {
        for (const data of [pdf, uri, Buffer.from(pdf, "base64")]) {
          const prepared = yield* LLMClient.prepare(
            LLM.request({
              model: entry.model,
              cache: "none",
              messages: [Message.user({ type: "media", mediaType: "application/pdf", data, filename: "paper.pdf" })],
            }),
          )
          expect(prepared.body).toMatchObject(entry.user)
        }
      }),
    )

    it.effect("continues read tool results with native PDF content", () =>
      Effect.gen(function* () {
        const prepared = yield* LLMClient.prepare(
          LLM.request({
            model: entry.model,
            cache: "none",
            messages: [
              Message.assistant([ToolCallPart.make({ id: "call_pdf", name: "read", input: { path: "paper.pdf" } })]),
              Message.tool({
                id: "call_pdf",
                name: "read",
                result: { type: "content", value: [{ type: "text", text }, file] },
              }),
            ],
          }),
        )
        expect(prepared.body).toMatchObject(entry.tool)
      }),
    )

    it.effect("rejects malformed PDF base64 and mismatched data URL MIME types", () =>
      Effect.gen(function* () {
        for (const data of ["not-base64", `data:image/png;base64,${pdf}`]) {
          const error = yield* LLMClient.prepare(
            LLM.request({
              model: entry.model,
              messages: [Message.user({ type: "media", mediaType: "application/pdf", data })],
            }),
          ).pipe(Effect.flip)
          expect(error.reason._tag).toBe("InvalidRequest")
        }
      }),
    )
  })
}
