import { Argument, Flag } from "effect/unstable/cli"
import { Spec } from "../framework/spec"

declare const POLYMATH_CLI_NAME: string | undefined

export const Commands = Spec.make(typeof POLYMATH_CLI_NAME === "string" ? POLYMATH_CLI_NAME : "polymath", {
  description: "Polymath 2.0 preview command line interface",
  params: {
    faculty: Flag.string("faculty").pipe(Flag.withDescription("Target faculty to start directly with"), Flag.optional),
    scratch: Flag.boolean("scratch").pipe(
      Flag.withDescription("Run in an isolated scratch sandbox"),
      Flag.withDefault(false),
    ),
    tag: Flag.string("tag").pipe(Flag.withDescription("Tag for run trace comparison"), Flag.optional),
    session: Flag.string("session").pipe(
      Flag.withAlias("s"),
      Flag.withDescription("Resume an existing session by ID"),
      Flag.optional,
    ),
    sandbox: Flag.string("sandbox").pipe(
      Flag.withDescription("Sandbox mode: read-only | default | auto | auto-full | full-access"),
      Flag.optional,
    ),
    auto: Flag.boolean("auto").pipe(
      Flag.withDescription("Shorthand for --sandbox auto (guided auto)"),
      Flag.withDefault(false),
    ),
    "full-auto": Flag.boolean("full-auto").pipe(
      Flag.withDescription("Shorthand for --sandbox auto-full (unattended auto, never prompts)"),
      Flag.withDefault(false),
    ),
  },
  commands: [
    Spec.make("api", {
      description: "Make a request to the running server",
      params: {
        request: Argument.string("operation | method path").pipe(
          Argument.withDescription("OpenAPI operation ID, or an HTTP method followed by a path"),
          Argument.variadic({ min: 1, max: 2 }),
        ),
        data: Flag.string("data").pipe(Flag.withAlias("d"), Flag.withDescription("Request body"), Flag.optional),
        header: Flag.string("header").pipe(
          Flag.withAlias("H"),
          Flag.withDescription("Request header in name:value form"),
          Flag.atMost(100),
        ),
        param: Flag.keyValuePair("param").pipe(Flag.withDescription("OpenAPI path or query parameter"), Flag.optional),
      },
    }),
    Spec.make("debug", {
      description: "Debugging and troubleshooting tools",
      commands: [
        Spec.make("agents", { description: "List all agents" }),
        Spec.make("isolation", {
          description: "Verify isolated round native and sandbox file boundaries",
          params: {
            "project-root": Flag.string("project-root").pipe(Flag.withDescription("Isolated round project root")),
            visible: Flag.string("visible").pipe(Flag.withDescription("Path expected to be readable")),
            hidden: Flag.string("hidden").pipe(Flag.withDescription("Parent project path expected to be hidden")),
            "app-private": Flag.string("app-private").pipe(Flag.withDescription("App internal path expected to be hidden")),
            command: Flag.string("command").pipe(Flag.withDescription("Sandbox probe shell expression")),
          },
        }),
      ],
    }),
    Spec.make("migrate", { description: "Migrate v1 data to v2" }),
    Spec.make("run", {
      description: "Run a non-interactive task locally in-process",
      params: {
        prompt: Argument.string("prompt").pipe(
          Argument.withDescription("Prompt text to execute"),
          Argument.variadic({ min: 1 }),
        ),
        faculty: Flag.string("faculty").pipe(Flag.withDescription("Target faculty for the session"), Flag.optional),
        model: Flag.string("model").pipe(
          Flag.withDescription("Model in providerID/modelID format"),
          Flag.optional,
        ),
        sandbox: Flag.string("sandbox").pipe(
          Flag.withDescription("Sandbox mode: read-only | default | auto | auto-full | full-access"),
          Flag.optional,
        ),
        auto: Flag.boolean("auto").pipe(
          Flag.withDescription("Shorthand for --sandbox auto (guided auto)"),
          Flag.withDefault(false),
        ),
        "full-auto": Flag.boolean("full-auto").pipe(
          Flag.withDescription("Shorthand for --sandbox auto-full (unattended auto, never prompts)"),
          Flag.withDefault(false),
        ),
        isolated: Flag.boolean("isolated").pipe(
          Flag.withDescription("Run with an ephemeral temporary state directory"),
          Flag.withDefault(false),
        ),
        tag: Flag.string("tag").pipe(Flag.withDescription("Tag for run trace comparison"), Flag.optional),
        timeout: Flag.integer("timeout").pipe(
          Flag.withDescription("Timeout in seconds"),
          Flag.withDefault(600),
        ),
        json: Flag.boolean("json").pipe(
          Flag.withDescription("Output structured JSON summary"),
          Flag.withDefault(false),
        ),
      },
    }),
  ],
})
