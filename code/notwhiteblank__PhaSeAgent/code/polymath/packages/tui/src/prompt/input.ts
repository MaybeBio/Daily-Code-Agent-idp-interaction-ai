import type { ModelRef, PromptInput } from "@polymath-ai/sdk/v2"
import type { PromptInfo } from "./history"

/** Translate editor attachments at the native admission boundary. MIME is resolved by the server. */
export function promptInput(input: {
  text: string
  parts: PromptInfo["parts"]
  faculty: string | null | undefined
  model?: ModelRef
}): PromptInput {
  return {
    text: input.text,
    ...(input.faculty === undefined ? {} : { faculty: input.faculty }),
    ...(input.model === undefined ? {} : { model: input.model }),
    files: input.parts.flatMap((part) =>
      part.type === "file"
        ? [
            {
              uri: part.url,
              name: part.filename,
              source: part.source
                ? {
                    start: part.source.text.start,
                    end: part.source.text.end,
                    text: part.source.text.value,
                  }
                : undefined,
            },
          ]
        : [],
    ),
    agents: input.parts.flatMap((part) =>
      part.type === "agent"
        ? [
            {
              name: part.name,
              source: part.source
                ? {
                    start: part.source.start,
                    end: part.source.end,
                    text: part.source.value,
                  }
                : undefined,
            },
          ]
        : [],
    ),
  }
}
