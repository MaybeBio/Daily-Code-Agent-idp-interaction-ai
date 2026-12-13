import { DialogPrompt } from "../ui/dialog-prompt"
import { useDialog } from "../ui/dialog"
import { useSync } from "../context/sync"
import { createMemo, createSignal, onCleanup } from "solid-js"
import { useSDK } from "../context/sdk"
import { useData } from "../context/data"
import { useToast } from "../ui/toast"
import { errorMessage } from "../util/error"

interface DialogSessionRenameProps {
  session: string
}

export function DialogSessionRename(props: DialogSessionRenameProps) {
  const dialog = useDialog()
  const sync = useSync()
  const sdk = useSDK()
  const data = useData()
  const toast = useToast()
  const session = createMemo(() => sync.session.get(props.session))
  const [busy, setBusy] = createSignal(false)
  let active = true
  onCleanup(() => {
    active = false
  })

  return (
    <DialogPrompt
      title="Rename Session"
      value={session()?.title}
      busy={busy()}
      busyText="Saving title…"
      onConfirm={async (value) => {
        setBusy(true)
        const version = data.session.versions()[props.session] ?? 0
        const renamed = await sdk.client.v2.session
          .rename({ sessionID: props.session, title: value }, { throwOnError: true })
          .catch((error: unknown) => {
            toast.show({ variant: "error", title: "Failed to rename session", message: errorMessage(error) })
          })
        setBusy(false)
        if (!renamed) return
        data.session.put(renamed.data.data, version)
        if (active) dialog.clear()
      }}
      onCancel={() => dialog.clear()}
    />
  )
}
