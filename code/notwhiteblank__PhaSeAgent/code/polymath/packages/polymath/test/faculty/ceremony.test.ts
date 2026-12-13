import { describe, expect, test } from "bun:test"
import { Exit, Schema } from "effect"
import { SessionV1 } from "@polymath-ai/core/v1/session"
import { buildPrompt } from "@polymath-ai/core/session/compaction"
import type { HandoffMeta } from "../../src/session/compaction"
import { PartID, MessageID, SessionID } from "../../src/session/schema"

const decodeCP = Schema.decodeUnknownExit(SessionV1.CompactionPart)
const partID = PartID.make("prt-1")
const msgID = MessageID.make("msg-1")
const sessID = SessionID.make("sess-1")

describe("CompactionPart handoff schema", () => {
  test("decodes compaction part without handoff", () => {
    const result = decodeCP({
      id: partID,
      messageID: msgID,
      sessionID: sessID,
      type: "compaction",
      auto: true,
    })
    expect(Exit.isSuccess(result)).toBe(true)
    if (Exit.isSuccess(result)) {
      expect(result.value.handoff).toBeUndefined()
    }
  })

  test("decodes compaction part with minimal handoff", () => {
    const result = decodeCP({
      id: partID,
      messageID: msgID,
      sessionID: sessID,
      type: "compaction",
      auto: false,
      handoff: {
        to: "target-faculty",
        policy: "summarize",
      },
    })
    expect(Exit.isSuccess(result)).toBe(true)
    if (Exit.isSuccess(result)) {
      expect(result.value.handoff).toBeDefined()
      expect(result.value.handoff!.to).toBe("target-faculty")
      expect(result.value.handoff!.policy).toBe("summarize")
      expect(result.value.handoff!.from).toBeUndefined()
    }
  })

  test("decodes compaction part with full handoff", () => {
    const result = decodeCP({
      id: partID,
      messageID: msgID,
      sessionID: sessID,
      type: "compaction",
      auto: false,
      handoff: {
        from: "prev-faculty",
        to: "target-faculty",
        policy: "isolate",
        reason: "task complete",
        targetDescription: "Target faculty for analysis",
        targetContextNeeds: "data files, results",
      },
    })
    expect(Exit.isSuccess(result)).toBe(true)
    if (Exit.isSuccess(result)) {
      expect(result.value.handoff!.from).toBe("prev-faculty")
      expect(result.value.handoff!.to).toBe("target-faculty")
      expect(result.value.handoff!.policy).toBe("isolate")
      expect(result.value.handoff!.reason).toBe("task complete")
      expect(result.value.handoff!.targetDescription).toBe("Target faculty for analysis")
      expect(result.value.handoff!.targetContextNeeds).toBe("data files, results")
    }
  })

  test("rejects invalid handoff policy", () => {
    const result = decodeCP({
      id: partID,
      messageID: msgID,
      sessionID: sessID,
      type: "compaction",
      auto: false,
      handoff: { to: "x", policy: "invalid" },
    })
    expect(Exit.isFailure(result)).toBe(true)
  })
})

describe("buildPrompt handoff extension", () => {
  test("appends handoff briefing when handoff is provided", () => {
    const result = buildPrompt({
      previousSummary: undefined,
      context: ["User: Hello", "Assistant: Hi"],
      handoff: {
        from: "source-faculty",
        to: "target-faculty",
        targetDescription: "Target faculty for analysis",
        targetContextNeeds: "data files, results",
      },
    })
    expect(result).toContain("source-faculty")
    expect(result).toContain("target-faculty")
    expect(result).toContain("Target faculty for analysis")
    expect(result).toContain("data files, results")
    expect(result).toContain("handoff briefing")
  })

  test("does not append handoff section when handoff is undefined", () => {
    const result = buildPrompt({
      previousSummary: undefined,
      context: ["User: Hello"],
    })
    expect(result).not.toContain("handoff briefing")
  })

  test("handoff with previous summary", () => {
    const result = buildPrompt({
      previousSummary: "Prior summary here",
      context: ["User: Hello"],
      handoff: { to: "target-faculty" },
    })
    expect(result).toContain("target-faculty")
    expect(result).toContain("prior-summary")
    expect(result).toContain("handoff briefing")
  })

  test("handoff with no targetDescription or contextNeeds", () => {
    const result = buildPrompt({
      previousSummary: undefined,
      context: ["User: Hello"],
      handoff: { to: "target-faculty" },
    })
    expect(result).toContain("target-faculty")
    expect(result).toContain("(none specified)")
  })

  test("handoff includes the declared target environments line when names are supplied", () => {
    const result = buildPrompt({
      previousSummary: undefined,
      context: ["User: Hello"],
      handoff: { to: "target-faculty", targetEnvironmentNames: ["cassia-py", "cassia-r"] },
    })
    expect(result).toContain("cassia-py")
    expect(result).toContain("cassia-r")
    expect(result).toContain('目标 faculty 环境：')
  })

  test("handoff omits the environment line when no names are supplied", () => {
    const result = buildPrompt({
      previousSummary: undefined,
      context: ["User: Hello"],
      handoff: { to: "target-faculty" },
    })
    expect(result).not.toContain("目标 faculty 环境：")
  })
})

describe("HandoffMeta type", () => {
  test("HandoffMeta is correctly typed", () => {
    const meta: HandoffMeta = {
      from: "a",
      to: "b",
      policy: "summarize",
      reason: "test",
      targetDescription: "desc",
      targetContextNeeds: "needs",
    }
    expect(meta.to).toBe("b")
    expect(meta.policy).toBe("summarize")

    const isolate: HandoffMeta = { to: "c", policy: "isolate" }
    expect(isolate.policy).toBe("isolate")
  })
})

describe("ceremony judgment truth table", () => {
  type TestCase = {
    name: string
    currentFaculty: string | undefined
    targetFaculty: string | undefined
    hasAssistantMessages: boolean
    expectedCeremony: boolean
  }

  const testCases: TestCase[] = [
    {
      name: "no assistant history + same faculty → no ceremony",
      currentFaculty: "faculty-a",
      targetFaculty: "faculty-a",
      hasAssistantMessages: false,
      expectedCeremony: false,
    },
    {
      name: "no assistant history + different faculty → no ceremony",
      currentFaculty: "faculty-a",
      targetFaculty: "faculty-b",
      hasAssistantMessages: false,
      expectedCeremony: false,
    },
    {
      name: "has assistant history + same faculty → no ceremony",
      currentFaculty: "faculty-a",
      targetFaculty: "faculty-a",
      hasAssistantMessages: true,
      expectedCeremony: false,
    },
    {
      name: "has assistant history + different faculty → ceremony",
      currentFaculty: "faculty-a",
      targetFaculty: "faculty-b",
      hasAssistantMessages: true,
      expectedCeremony: true,
    },
    {
      name: "no current faculty + has assistant history → no ceremony",
      currentFaculty: undefined,
      targetFaculty: "faculty-a",
      hasAssistantMessages: true,
      expectedCeremony: false,
    },
    {
      name: "init no current faculty + no assistant history → no ceremony",
      currentFaculty: undefined,
      targetFaculty: "faculty-a",
      hasAssistantMessages: false,
      expectedCeremony: false,
    },
  ]

  for (const tc of testCases) {
    test(tc.name, () => {
      const needsCeremony =
        tc.currentFaculty !== undefined &&
        tc.currentFaculty !== tc.targetFaculty &&
        tc.hasAssistantMessages
      expect(needsCeremony).toBe(tc.expectedCeremony)
    })
  }
})

describe("context policy behavior", () => {
  test("carry policy does not need compaction", () => {
    const policy: string = "carry"
    const needsCompaction = policy !== "carry"
    expect(needsCompaction).toBe(false)
  })

  test("summarize policy needs compaction", () => {
    const policy: string = "summarize"
    const needsCompaction = policy !== "carry"
    expect(needsCompaction).toBe(true)
  })

  test("isolate policy needs compaction", () => {
    const policy: string = "isolate"
    const needsCompaction = policy !== "carry"
    expect(needsCompaction).toBe(true)
  })
})