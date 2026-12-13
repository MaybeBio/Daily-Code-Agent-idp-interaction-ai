import { Server } from "@modelcontextprotocol/sdk/server/index.js"
import { StdioServerTransport } from "@modelcontextprotocol/sdk/server/stdio.js"
import { CallToolRequestSchema, ListToolsRequestSchema } from "@modelcontextprotocol/sdk/types.js"

await Bun.write(process.env.MCP_PID_FILE!, String(process.pid))
const server = new Server(
  { name: "fixture", version: "1" },
  { capabilities: { tools: {} }, instructions: "Local MCP rules" },
)
server.setRequestHandler(ListToolsRequestSchema, async () => ({
  tools: [
    {
      name: "inspect",
      description: "Inspect the local MCP environment",
      inputSchema: { type: "object", properties: {}, additionalProperties: false },
    },
  ],
}))
server.setRequestHandler(CallToolRequestSchema, async () => ({
  content: [{
    type: "text",
    text: process.env.MCP_RETURN_PID === "1" ? String(process.pid) : `${process.cwd()}\n${process.env.MCP_LABEL}`,
  }],
}))
await server.connect(new StdioServerTransport())
