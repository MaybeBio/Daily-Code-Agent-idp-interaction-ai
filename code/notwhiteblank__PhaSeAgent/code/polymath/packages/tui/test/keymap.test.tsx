/** @jsxImportSource @opentui/solid */
import { createDefaultOpenTuiKeymap } from "@opentui/keymap/opentui"
import { createBindingLookup } from "@opentui/keymap/extras"
import { testRender, useRenderer } from "@opentui/solid"
import { expect, test } from "bun:test"
import { onCleanup } from "solid-js"
import { TuiConfig } from "../src/config"
import { TuiKeybind } from "../src/config/keybind"
import { getPolymathModeStack, POLYMATH_BASE_MODE, PolymathKeymapProvider, registerPolymathKeymap } from "../src/keymap"

function createResolvedKeymapConfig(input: TuiKeybind.KeybindOverrides = {}) {
  const keybinds = TuiKeybind.parse(input)
  return {
    keybinds: createBindingLookup(TuiKeybind.toBindingConfig(keybinds), {
      commandMap: TuiKeybind.CommandMap,
      bindingDefaults: TuiKeybind.bindingDefaults(),
    }),
    leader_timeout: 2000,
  }
}

test("legacy page key aliases compile as page keys", async () => {
  const sequences: Record<string, string[][]> = {}

  function Harness() {
    const renderer = useRenderer()
    const keymap = createDefaultOpenTuiKeymap(renderer)
    const config = createResolvedKeymapConfig({
      messages_page_up: "pgup",
      messages_page_down: "pgdown",
    })
    const offKeymap = registerPolymathKeymap(keymap, renderer, config)
    const offLayer = keymap.registerLayer({
      bindings: config.keybinds.gather("session", ["session.page.up", "session.page.down"]),
    })
    const bindings = keymap.getCommandBindings({
      visibility: "registered",
      commands: ["session.page.up", "session.page.down"],
    })
    sequences.up =
      bindings.get("session.page.up")?.map((binding) => binding.sequence.map((part) => part.stroke.name)) ?? []
    sequences.down =
      bindings.get("session.page.down")?.map((binding) => binding.sequence.map((part) => part.stroke.name)) ?? []
    onCleanup(() => {
      offLayer()
      offKeymap()
    })

    return (
      <PolymathKeymapProvider keymap={keymap}>
        <box />
      </PolymathKeymapProvider>
    )
  }

  const app = await testRender(() => <Harness />)
  try {
    expect(sequences).toEqual({
      up: [["pageup"]],
      down: [["pagedown"]],
    })
  } finally {
    app.renderer.destroy()
  }
})

test("mode-less bindings stay active when polymath mode changes", async () => {
  const counts: Record<string, Record<string, number>> = {}

  function Harness() {
    const renderer = useRenderer()
    const keymap = createDefaultOpenTuiKeymap(renderer)
    const config = createResolvedKeymapConfig()
    const offKeymap = registerPolymathKeymap(keymap, renderer, config)
    const offGlobal = keymap.registerLayer({
      commands: [
        { name: "session.list", run() {} },
        { name: "session.new", run() {} },
        { name: "session.page.up", run() {} },
        { name: "session.first", run() {} },
      ],
      bindings: config.keybinds.gather("test.global", [
        "session.list",
        "session.new",
        "session.page.up",
        "session.first",
      ]),
    })
    const offBase = keymap.registerLayer({
      mode: POLYMATH_BASE_MODE,
      commands: [{ name: "model.list", run() {} }],
      bindings: config.keybinds.gather("test.base", ["model.list"]),
    })
    const activeCounts = () =>
      Object.fromEntries(
        Array.from(
          keymap.getCommandBindings({
            visibility: "active",
            commands: ["session.list", "session.new", "session.page.up", "session.first", "model.list"],
          }),
          ([command, bindings]) => [command, bindings.length],
        ),
      )

    counts.base = activeCounts()
    const popQuestion = getPolymathModeStack(keymap).push("question")
    counts.question = activeCounts()
    popQuestion()
    const popAutocomplete = getPolymathModeStack(keymap).push("autocomplete")
    counts.autocomplete = activeCounts()
    popAutocomplete()

    onCleanup(() => {
      offBase()
      offGlobal()
      offKeymap()
    })

    return (
      <PolymathKeymapProvider keymap={keymap}>
        <box />
      </PolymathKeymapProvider>
    )
  }

  const app = await testRender(() => <Harness />)
  try {
    expect(counts).toEqual({
      base: { "session.list": 1, "session.new": 1, "session.page.up": 2, "session.first": 2, "model.list": 1 },
      question: { "session.list": 1, "session.new": 1, "session.page.up": 2, "session.first": 2, "model.list": 0 },
      autocomplete: {
        "session.list": 1,
        "session.new": 1,
        "session.page.up": 2,
        "session.first": 2,
        "model.list": 0,
      },
    })
  } finally {
    app.renderer.destroy()
  }
})

test("every enabled default binding dispatches through the PhaSeAgent terminal keymap", async () => {
  const app = await testRender(() => <box />)
  const keymap = createDefaultOpenTuiKeymap(app.renderer)
  const config = TuiConfig.resolve({}, { terminalSuspend: false })
  const unregister = registerPolymathKeymap(keymap, app.renderer, config)
  const commands = new Set(
    config.keybinds.bindings.flatMap((binding) =>
      typeof binding.cmd === "string" && binding.cmd !== "leader" ? [binding.cmd] : [],
    ),
  )
  let count = 0
  try {
    for (const name of commands) {
      let activations = 0
      const off = keymap.registerLayer({
        commands: [
          {
            name,
            run: () => {
              activations++
            },
          },
        ],
        bindings: config.keybinds.get(name),
      })
      try {
        const bindings = keymap.getCommandBindings({ visibility: "active", commands: [name] }).get(name)
        expect(bindings?.length, name).toBeGreaterThan(0)
        for (const binding of bindings ?? []) {
          keymap.clearPendingSequence()
          const before = activations
          for (const { stroke } of binding.sequence) {
            app.renderer.keyInput.processParsedKey({
              ...stroke,
              option: false,
              eventType: binding.event,
              source: "kitty",
              sequence: "",
              raw: "",
              number: /^\d$/.test(stroke.name),
            })
          }
          expect(activations, `${name} via ${binding.sequence.map((part) => part.display).join(" ")}`).toBe(before + 1)
          count++
        }
      } finally {
        off()
      }
    }
    expect(commands.size).toBeGreaterThan(80)
    expect(count).toBeGreaterThan(120)
  } finally {
    unregister()
    app.renderer.destroy()
  }
})
