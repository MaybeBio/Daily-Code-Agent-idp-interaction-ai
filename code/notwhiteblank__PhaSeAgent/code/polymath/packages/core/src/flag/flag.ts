import { Config } from "effect"

export function truthy(key: string) {
  const value = process.env[key]?.toLowerCase()
  return value === "true" || value === "1"
}

const copy = process.env["POLYMATH_EXPERIMENTAL_DISABLE_COPY_ON_SELECT"]
const fff = process.env["POLYMATH_DISABLE_FFF"]

function enabledByExperimental(key: string) {
  return process.env[key] === undefined ? truthy("POLYMATH_EXPERIMENTAL") : truthy(key)
}

export const Flag = {
  OTEL_EXPORTER_OTLP_ENDPOINT: process.env["OTEL_EXPORTER_OTLP_ENDPOINT"],
  OTEL_EXPORTER_OTLP_HEADERS: process.env["OTEL_EXPORTER_OTLP_HEADERS"],

  POLYMATH_AUTO_HEAP_SNAPSHOT: truthy("POLYMATH_AUTO_HEAP_SNAPSHOT"),
  POLYMATH_GIT_BASH_PATH: process.env["POLYMATH_GIT_BASH_PATH"],
  POLYMATH_CONFIG: process.env["POLYMATH_CONFIG"],
  POLYMATH_CONFIG_CONTENT: process.env["POLYMATH_CONFIG_CONTENT"],
  POLYMATH_DISABLE_AUTOUPDATE: truthy("POLYMATH_DISABLE_AUTOUPDATE"),
  POLYMATH_ALWAYS_NOTIFY_UPDATE: truthy("POLYMATH_ALWAYS_NOTIFY_UPDATE"),
  POLYMATH_DISABLE_PRUNE: truthy("POLYMATH_DISABLE_PRUNE"),
  POLYMATH_DISABLE_TERMINAL_TITLE: truthy("POLYMATH_DISABLE_TERMINAL_TITLE"),
  POLYMATH_SHOW_TTFD: truthy("POLYMATH_SHOW_TTFD"),
  POLYMATH_DISABLE_AUTOCOMPACT: truthy("POLYMATH_DISABLE_AUTOCOMPACT"),
  POLYMATH_DISABLE_MODELS_FETCH: truthy("POLYMATH_DISABLE_MODELS_FETCH"),
  POLYMATH_DISABLE_MOUSE: truthy("POLYMATH_DISABLE_MOUSE"),
  POLYMATH_FAKE_VCS: process.env["POLYMATH_FAKE_VCS"],
  POLYMATH_SERVER_PASSWORD: process.env["POLYMATH_SERVER_PASSWORD"],
  POLYMATH_SERVER_USERNAME: process.env["POLYMATH_SERVER_USERNAME"],
  POLYMATH_DISABLE_FFF: fff === undefined ? process.platform === "win32" : truthy("POLYMATH_DISABLE_FFF"),

  // Experimental
  POLYMATH_EXPERIMENTAL_FILEWATCHER: Config.boolean("POLYMATH_EXPERIMENTAL_FILEWATCHER").pipe(
    Config.withDefault(false),
  ),
  POLYMATH_EXPERIMENTAL_DISABLE_FILEWATCHER: Config.boolean("POLYMATH_EXPERIMENTAL_DISABLE_FILEWATCHER").pipe(
    Config.withDefault(false),
  ),
  POLYMATH_EXPERIMENTAL_DISABLE_COPY_ON_SELECT:
    copy === undefined ? process.platform === "win32" : truthy("POLYMATH_EXPERIMENTAL_DISABLE_COPY_ON_SELECT"),
  POLYMATH_MODELS_URL: process.env["POLYMATH_MODELS_URL"],
  POLYMATH_MODELS_PATH: process.env["POLYMATH_MODELS_PATH"],

  get POLYMATH_DB() {
    return process.env["POLYMATH_DB"]
  },

  POLYMATH_WORKSPACE_ID: process.env["POLYMATH_WORKSPACE_ID"],
  POLYMATH_EXPERIMENTAL_WORKSPACES: enabledByExperimental("POLYMATH_EXPERIMENTAL_WORKSPACES"),

  // Evaluated at access time (not module load) because tests, the CLI, and
  // external tooling set these env vars at runtime.
  get POLYMATH_DISABLE_PROJECT_CONFIG() {
    return truthy("POLYMATH_DISABLE_PROJECT_CONFIG") || truthy("POLYMATH_CONFIG_ONLY")
  },
  get POLYMATH_CONFIG_ONLY() {
    return truthy("POLYMATH_CONFIG_ONLY")
  },
  get POLYMATH_EXPERIMENTAL_REFERENCES() {
    return enabledByExperimental("POLYMATH_EXPERIMENTAL_REFERENCES")
  },
  get POLYMATH_TUI_CONFIG() {
    return process.env["POLYMATH_TUI_CONFIG"]
  },
  get POLYMATH_CONFIG_DIR() {
    return process.env["POLYMATH_CONFIG_DIR"]
  },
  get POLYMATH_PURE() {
    return truthy("POLYMATH_PURE")
  },
  get POLYMATH_PERMISSION() {
    return process.env["POLYMATH_PERMISSION"]
  },
  get POLYMATH_PLUGIN_META_FILE() {
    return process.env["POLYMATH_PLUGIN_META_FILE"]
  },
  get POLYMATH_CLIENT() {
    return process.env["POLYMATH_CLIENT"] ?? "cli"
  },
}
