import { expect, test } from "bun:test"
import { commandPrompt, compatibilityEvent, shellPrompt } from "../../src/util/native-compat"

test("command compatibility preserves quoted arguments and treats expansions as data", () => {
  expect(commandPrompt({ template: "Compare $1 against $2\n$ARGUMENTS" }, '"first file" second third\nmore')).toBe(
    'Compare first file against second third more\n"first file" second third\nmore',
  )
  expect(commandPrompt({ template: "$ARGUMENTS" }, "$(echo private) `pwd`")).toBe("$(echo private) `pwd`")
  expect(() => commandPrompt({ template: "Files: !`ls`" }, "")).toThrow("inline shell expansion")
  expect(shellPrompt("printf '%s' hello")).toContain("printf '%s' hello")
})

test("native permission and question events preserve plugin notification identities", () => {
  expect(
    compatibilityEvent({
      id: "evt_permission",
      type: "permission.v2.asked",
      data: {
        id: "per_native",
        sessionID: "ses_native",
        action: "bash",
        resources: ["echo *"],
        save: ["echo *"],
      },
    }),
  ).toMatchObject({
    id: "evt_permission",
    type: "permission.asked",
    properties: {
      id: "per_native",
      sessionID: "ses_native",
      permission: "bash",
      patterns: ["echo *"],
      always: ["echo *"],
    },
  })
  expect(
    compatibilityEvent({
      id: "evt_reply",
      type: "question.v2.replied",
      data: {
        sessionID: "ses_native",
        requestID: "que_native",
        answers: [["yes"]],
      },
    }),
  ).toEqual({
    id: "evt_reply",
    type: "question.replied",
    properties: {
      sessionID: "ses_native",
      requestID: "que_native",
      answers: [["yes"]],
    },
  })
})

test("step compatibility starts notification ownership and reports errors without declaring premature idle", () => {
  expect(
    compatibilityEvent({
      id: "evt_start",
      type: "session.next.step.started",
      data: {
        timestamp: 1,
        sessionID: "ses_native",
        assistantMessageID: "msg_native",
        agent: "build",
        model: { providerID: "fixture", id: "model" },
      },
    }),
  ).toMatchObject({ type: "session.status", properties: { status: { type: "busy" } } })
  expect(
    compatibilityEvent({
      id: "evt_failure",
      type: "session.next.step.failed",
      data: {
        timestamp: 2,
        sessionID: "ses_native",
        assistantMessageID: "msg_native",
        error: { type: "unknown", message: "Provider failed" },
      },
    }),
  ).toMatchObject({ type: "session.error", properties: { error: { data: { message: "Provider failed" } } } })
})
