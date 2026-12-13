import { TextAttributes } from "@opentui/core"
import { For, Match, Show, Switch, createMemo } from "solid-js"
import { useLocal } from "../context/local"
import { useSync } from "../context/sync"
import { useTheme } from "../context/theme"
import { useDialog } from "../ui/dialog"

export function DialogFacultyEnv() {
  const local = useLocal()
  const sync = useSync()
  const { theme } = useTheme()
  const dialog = useDialog()

  const faculty = createMemo(() => local.faculty.current())
  const statuses = createMemo(() => {
    const name = faculty()?.name
    return name ? (sync.data.faculty_env[name] ?? []) : []
  })

  return (
    <box paddingLeft={2} paddingRight={2} gap={1} paddingBottom={1}>
      <box flexDirection="row" justifyContent="space-between">
        <text fg={theme.text} attributes={TextAttributes.BOLD}>
          Environments{faculty() ? ` — ${faculty()!.name}` : ""}
        </text>
        <text fg={theme.textMuted} onMouseUp={() => dialog.clear()}>
          esc
        </text>
      </box>
      <Switch>
        <Match when={!faculty()}>
          <text fg={theme.textMuted}>No faculty selected</text>
        </Match>
        <Match when={!(faculty()!.environments?.length)}>
          <text fg={theme.textMuted}>Current faculty declares no environments</text>
        </Match>
        <Match when={true}>
          <For each={statuses()}>
            {(status) => (
              <box>
                <box flexDirection="row" gap={1}>
                  <text flexShrink={0} style={{ fg: status.manifest === undefined ? theme.warning : theme.success }}>
                    •
                  </text>
                  <text fg={theme.text}>
                    <b>{status.env}</b>
                  </text>
                  <Show when={status.manifest === undefined}>
                    <text fg={theme.warning} flexShrink={0}>
                      [missing]
                    </text>
                  </Show>
                </box>
                <text fg={theme.textMuted} wrapMode="word">
                  {status.path}
                </text>
              </box>
            )}
          </For>
        </Match>
      </Switch>
    </box>
  )
}
