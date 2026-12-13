// @ts-nocheck

import { Polymath } from "@polymath-ai/core"
import { ReadTool } from "@polymath-ai/core/tools"

const polymath = Polymath.make({})

polymath.tool.add(ReadTool)

polymath.tool.add({
  name: "bash",
  schema: {
    type: "object",
    properties: {
      command: {
        type: "string",
        description: "The command to run.",
      },
    },
    required: ["command"],
  },
  execute(input, ctx) {},
})

polymath.auth.add({
  provider: "openai",
  type: "api",
  value: process.env.OPENAI_API_KEY,
})

polymath.agent.add({
  name: "build",
  permissions: [],
  model: {
    id: "gpt-5-5",
    provider: "openai",
    variant: "xhigh",
  },
})

const sessionID = await polymath.session.create({
  agent: "build",
})

polymath.subscribe((event) => {
  console.log(event)
})

await polymath.session.prompt({
  sessionID,
  text: "hey what is up",
})

await polymath.session.prompt({
  sessionID,
  text: "what is up with this",
  files: [
    {
      mime: "image/png",
      uri: "data:image/png;base64,xxxx",
    },
  ],
})

await polymath.session.wait()

console.log(await polymath.session.messages(sessionID))
