import { createMemo } from "solid-js"
import { useLocal } from "../context/local"
import { DialogSelect } from "../ui/dialog-select"
import { useDialog } from "../ui/dialog"

export function DialogFaculty() {
  const local = useLocal()
  const dialog = useDialog()

  const options = createMemo(() => {
    const items = local.faculty.list().map((item) => ({
      value: item.name,
      title: item.name,
      description: item.description,
      details: item.context ? [`context: ${item.context}`] : undefined,
    }))
    return [
      { value: null as string | null, title: "(no faculty)" },
      ...items,
    ]
  })

  return (
    <DialogSelect<string | null>
      title="Switch faculty"
      current={local.faculty.current()?.name ?? null}
      options={options()}
      onSelect={(option) => {
        local.faculty.set(option.value)
        dialog.clear()
      }}
    />
  )
}
