import { describe, expect, test } from "bun:test"
import { createFacultyContext } from "../../src/context/local"
import { TuiKeybind } from "../../src/config/keybind"

function stubToast() {
  return {
    show: (_opts: { variant?: "error" | "info" | "success" | "warning"; message: string; duration?: number }) => {},
  }
}

function makeFaculties(names: string[]) {
  return names.map((name) => ({
    name,
    description: `Faculty ${name}`,
    hidden: false,
    prompt: undefined,
    base: undefined as "overlay" | "replace" | undefined,
    model: undefined,
    instructions: undefined,
    skills: undefined,
    mcp: undefined,
    permission: undefined,
    workdir: undefined,
    context: undefined,
    context_needs: undefined,
    exports: undefined,
    options: {},
  }))
}

describe("createFaculty store", () => {
  test("set selects a valid faculty by name", () => {
    const f = createFacultyContext(() => makeFaculties(["faculty-a", "faculty-b"]), stubToast())
    f.set("faculty-a")
    expect(f.current()?.name).toBe("faculty-a")
  })

  test("set with null clears current faculty", () => {
    const f = createFacultyContext(() => makeFaculties(["faculty-a", "faculty-b"]), stubToast())
    f.set("faculty-a")
    f.set(null)
    expect(f.current()).toBeUndefined()
  })

  test("set with unknown name does not change current", () => {
    const f = createFacultyContext(() => makeFaculties(["faculty-a", "faculty-b"]), stubToast())
    f.set("faculty-a")
    f.set("nonexistent")
    expect(f.current()?.name).toBe("faculty-a")
  })

  test("list filters out hidden faculties", () => {
    const faculties = makeFaculties(["faculty-a", "faculty-b", "faculty-c"])
    faculties[1].hidden = true
    const f = createFacultyContext(() => faculties, stubToast())
    expect(f.list().map((x) => x.name)).toEqual(["faculty-a", "faculty-c"])
  })

  test("move cycles forward through faculties", () => {
    const f = createFacultyContext(() => makeFaculties(["a", "b", "c"]), stubToast())
    f.set("a")
    f.move(1)
    expect(f.current()?.name).toBe("b")
  })

  test("move cycles backward through faculties", () => {
    const f = createFacultyContext(() => makeFaculties(["a", "b", "c"]), stubToast())
    f.set("b")
    f.move(-1)
    expect(f.current()?.name).toBe("a")
  })

  test("move wraps around at the end", () => {
    const f = createFacultyContext(() => makeFaculties(["a", "b", "c", "d"]), stubToast())
    f.set("d")
    f.move(1)
    expect(f.current()?.name).toBe("a")
  })

  test("move wraps around at the start", () => {
    const f = createFacultyContext(() => makeFaculties(["a", "b", "c", "d"]), stubToast())
    f.set("a")
    f.move(-1)
    expect(f.current()?.name).toBe("d")
  })

  test("move from null state goes to first", () => {
    const f = createFacultyContext(() => makeFaculties(["a", "b", "c", "d"]), stubToast())
    f.move(1)
    expect(f.current()?.name).toBe("a")
  })

  test("move reverse from null state goes to last", () => {
    const f = createFacultyContext(() => makeFaculties(["a", "b", "c", "d"]), stubToast())
    f.move(-1)
    expect(f.current()?.name).toBe("d")
  })
})

describe("dialog options", () => {
  test("dialog select includes null option for no state", () => {
    const f = createFacultyContext(() => makeFaculties(["a", "b"]), stubToast())
    const options = [
      { value: null as string | null, title: "(no state)" },
      ...f.list().map((item) => ({ value: item.name, title: item.name })),
    ]
    expect(options[0].value).toBeNull()
    expect(options[0].title).toBe("(no state)")
    expect(options[1].value).toBe("a")
    expect(options[2].value).toBe("b")
  })
})

describe("keybind definitions", () => {
  test("faculty_list has default leader-f binding", () => {
    expect(TuiKeybind.Definitions.faculty_list.default).toBe("<leader>f")
  })

  test("faculty_cycle defaults to none", () => {
    expect(TuiKeybind.Definitions.faculty_cycle.default).toBe("none")
  })

  test("faculty_cycle_reverse defaults to none", () => {
    expect(TuiKeybind.Definitions.faculty_cycle_reverse.default).toBe("none")
  })

  test("CommandMap maps faculty commands", () => {
    expect(TuiKeybind.CommandMap.faculty_list).toBe("faculty.list")
    expect(TuiKeybind.CommandMap.faculty_cycle).toBe("faculty.cycle")
    expect(TuiKeybind.CommandMap.faculty_cycle_reverse).toBe("faculty.cycle.reverse")
  })
})

describe("prompt payload", () => {
  test("untouched selection stays omitted, distinct from explicit clear", () => {
    const f = createFacultyContext(() => makeFaculties(["a"]), stubToast())
    expect(f.selection()).toBeUndefined()
    f.set(null)
    expect(f.selection()).toBeNull()
    f.restore(undefined)
    expect(f.selection()).toBeUndefined()
  })

  test("restoring durable selection before metadata arrives does not clear it", () => {
    const rows = makeFaculties(["a"])
    const f = createFacultyContext(() => rows, stubToast())
    f.restore("later")
    expect(f.selection()).toBe("later")
    expect(f.current()).toBeUndefined()
    rows.push(...makeFaculties(["later"]))
    expect(f.current()?.name).toBe("later")
    expect(f.selection()).toBe("later")
    f.restore(null)
    expect(f.selection()).toBeNull()
  })

  test("faculty name is sent when set", () => {
    const f = createFacultyContext(() => makeFaculties(["a"]), stubToast())
    f.set("a")
    const payload = { faculty: f.selection() }
    expect(payload.faculty).toBe("a")
  })

  test("faculty is null when bare (explicit clear)", () => {
    const f = createFacultyContext(() => makeFaculties(["a"]), stubToast())
    f.set(null)
    const payload = { faculty: f.selection() }
    expect(payload.faculty).toBeNull()
  })
})

describe("faculty.switched event", () => {
  test("handles faculty switch event with valid name", () => {
    const f = createFacultyContext(() => makeFaculties(["a", "b"]), stubToast())
    f.set("a")
    f.set("b")
    expect(f.current()?.name).toBe("b")
  })

  test("handles faculty switch event clearing to null", () => {
    const f = createFacultyContext(() => makeFaculties(["a", "b"]), stubToast())
    f.set("a")
    f.set(null)
    expect(f.current()).toBeUndefined()
  })
})
