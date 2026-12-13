import { useLocal } from "../context/local"
import type { PermissionMode } from "../context/permission"
import { DialogSelect, type DialogSelectOption } from "../ui/dialog-select"
import { useDialog } from "../ui/dialog"

const OPTIONS: DialogSelectOption<PermissionMode>[] = [
  {
    value: "read-only",
    title: "○ Read-Only",
    description: "Read-only workspace; mutating commands are blocked.",
  },
  {
    value: "default",
    title: "◇ Default",
    footer: "Default",
    description: "Sandbox-isolated writes; ask before sensitive operations.",
  },
  {
    value: "auto",
    title: "◈ Auto",
    description: "Automatically reviews uncertain operations. Cross-project access is blocked.",
  },
  {
    value: "auto-full",
    title: "✦ Full Auto",
    description: "Unattended sandbox auto mode; never pause for permissions or questions.",
  },
  {
    value: "full-access",
    title: "△ Full Access",
    description: "Run all commands without OS sandbox restrictions.",
  },
]

export function DialogPermissionMode(props: { sessionID?: string }) {
  const local = useLocal()
  const dialog = useDialog()

  return (
    <DialogSelect
      title="This Conversation"
      current={local.permission.mode}
      options={OPTIONS}
      onSelect={(option) => {
        local.permission.set(option.value, props.sessionID)
        dialog.clear()
      }}
    />
  )
}
