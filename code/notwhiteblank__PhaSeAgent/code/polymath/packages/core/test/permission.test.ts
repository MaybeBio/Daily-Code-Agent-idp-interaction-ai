import { describe, expect } from "bun:test"
import { Cause, Deferred, Effect, Fiber, Layer } from "effect"
import { AgentV2 } from "@polymath-ai/core/agent"
import { Database } from "@polymath-ai/core/database/database"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { EventV2 } from "@polymath-ai/core/event"
import { Location } from "@polymath-ai/core/location"
import { PermissionV2 } from "@polymath-ai/core/permission"
import { PermissionTable } from "@polymath-ai/core/permission/sql"
import { PermissionSaved } from "@polymath-ai/core/permission/saved"
import { Project } from "@polymath-ai/core/project"
import { ProjectTable } from "@polymath-ai/core/project/sql"
import { AbsolutePath } from "@polymath-ai/core/schema"
import { SessionV2 } from "@polymath-ai/core/session"
import { SessionTable } from "@polymath-ai/core/session/sql"
import { SessionStore } from "@polymath-ai/core/session/store"
import { eq } from "drizzle-orm"
import { location } from "./fixture/location"
import { testEffect } from "./lib/effect"

const current = Layer.succeed(
  Location.Service,
  Location.Service.of(location({ directory: AbsolutePath.make("/project") })),
)
const it = testEffect(
  AppNodeBuilder.build(
    LayerNode.group([
      Database.node,
      EventV2.node,
      SessionStore.node,
      PermissionSaved.node,
      AgentV2.node,
      PermissionV2.node,
    ]),
    [[Location.node, current]],
  ),
)

function setup(rules: PermissionV2.Ruleset = []) {
  return Effect.gen(function* () {
    const { db } = yield* Database.Service
    yield* db
      .insert(ProjectTable)
      .values({ id: Project.ID.global, worktree: AbsolutePath.make("/project"), sandboxes: [] })
      .onConflictDoNothing()
      .run()
      .pipe(Effect.orDie)
    yield* db
      .insert(SessionTable)
      .values({
        id: SessionV2.ID.make("ses_test"),
        project_id: Project.ID.global,
        slug: "test",
        directory: "/project",
        title: "test",
        version: "test",
        agent: "test",
      })
      .onConflictDoNothing()
      .run()
      .pipe(Effect.orDie)
    yield* setRules(rules)
  })
}

function setRules(rules: PermissionV2.Ruleset) {
  return Effect.gen(function* () {
    const agents = yield* AgentV2.Service
    yield* agents.transform((editor) =>
      editor.update(AgentV2.ID.make("test"), (agent) => {
        agent.permissions = [...rules]
      }),
    )
  })
}

function assertion(input: Partial<PermissionV2.AssertInput> = {}) {
  return {
    id: PermissionV2.ID.create("per_test"),
    sessionID: SessionV2.ID.make("ses_test"),
    action: "read",
    resources: ["src/index.ts"],
    ...input,
  } satisfies PermissionV2.AssertInput
}

function waitForRequest(input: Partial<PermissionV2.AssertInput> = {}) {
  return Effect.gen(function* () {
    const service = yield* PermissionV2.Service
    const events = yield* EventV2.Service
    const inputValue = assertion(input)
    const asked = yield* Deferred.make<PermissionV2.Request>()
    const unsubscribe = yield* events.listen((event) =>
      event.type === PermissionV2.Event.Asked.type && (event.data as PermissionV2.Request).id === inputValue.id
        ? Deferred.succeed(asked, event.data as PermissionV2.Request).pipe(Effect.asVoid)
        : Effect.void,
    )
    yield* Effect.addFinalizer(() => unsubscribe)
    const fiber = yield* service.assert(inputValue).pipe(Effect.forkScoped)
    const request = yield* Deferred.await(asked)
    return { service, fiber, request }
  })
}

describe("PermissionV2", () => {
  it.effect("returns the evaluated effect and only queues prompts", () =>
    Effect.gen(function* () {
      yield* setup([{ action: "read", resource: "*", effect: "allow" }])
      const service = yield* PermissionV2.Service
      expect(yield* service.ask(assertion())).toEqual({ id: PermissionV2.ID.create("per_test"), effect: "allow" })
      expect(yield* service.list()).toEqual([])
      yield* setRules([{ action: "read", resource: "*", effect: "deny" }])
      expect(yield* service.ask(assertion())).toEqual({ id: PermissionV2.ID.create("per_test"), effect: "deny" })
      expect(yield* service.list()).toEqual([])
      yield* setRules([])
      expect(yield* service.ask(assertion())).toEqual({ id: PermissionV2.ID.create("per_test"), effect: "ask" })
      expect(yield* service.get(PermissionV2.ID.create("per_test"))).toBeDefined()
    }),
  )

  it.effect("evaluates against an explicit provider-turn agent", () =>
    Effect.gen(function* () {
      yield* setup([{ action: "read", resource: "*", effect: "allow" }])
      const agents = yield* AgentV2.Service
      yield* agents.transform((editor) =>
        editor.update(AgentV2.ID.make("reviewer"), (agent) => {
          agent.permissions.push({ action: "read", resource: "*", effect: "deny" })
        }),
      )
      const service = yield* PermissionV2.Service

      expect(yield* service.ask(assertion())).toMatchObject({ effect: "allow" })
      expect(yield* service.ask(assertion({ agent: AgentV2.ID.make("reviewer") }))).toMatchObject({ effect: "deny" })
      yield* agents.transform((editor) =>
        editor.update(AgentV2.ID.make("reviewer"), (agent) => {
          agent.permissions = []
        }),
      )
      expect(yield* service.ask(assertion({ agent: AgentV2.ID.make("reviewer") }))).toMatchObject({ effect: "ask" })
      expect(yield* service.get(PermissionV2.ID.create("per_test"))).not.toHaveProperty("agent")
    }),
  )

  it.effect("allows and denies from explicit rules without asking", () =>
    Effect.gen(function* () {
      yield* setup([{ action: "read", resource: "*", effect: "allow" }])
      const service = yield* PermissionV2.Service
      yield* service.assert(assertion())
      yield* setRules([{ action: "read", resource: "*", effect: "deny" }])
      const blocked = yield* service.assert(assertion()).pipe(Effect.flip)
      expect(blocked).toBeInstanceOf(PermissionV2.BlockedError)
      expect(yield* service.list()).toEqual([])
    }),
  )

  it.effect("allows managed output reads without granting external directory access", () =>
    Effect.gen(function* () {
      yield* setup([
        { action: "*", resource: "*", effect: "deny" },
        { action: "read", resource: "*", effect: "allow" },
      ])
      const service = yield* PermissionV2.Service

      expect(yield* service.ask(assertion({ resources: ["tool_123"] }))).toMatchObject({ effect: "allow" })
      expect(
        yield* service.ask(assertion({ action: "external_directory", resources: ["/tmp/tool-output/*"] })),
      ).toMatchObject({ effect: "deny" })
    }),
  )

  it.effect("uses build permissions when the Session agent is omitted", () =>
    Effect.gen(function* () {
      yield* setup()
      const { db } = yield* Database.Service
      yield* db
        .update(SessionTable)
        .set({ agent: null })
        .where(eq(SessionTable.id, SessionV2.ID.make("ses_test")))
        .run()
        .pipe(Effect.orDie)
      const agents = yield* AgentV2.Service
      yield* agents.transform((editor) =>
        editor.update(AgentV2.ID.make("build"), (agent) => {
          agent.permissions = [{ action: "todowrite", resource: "*", effect: "allow" }]
        }),
      )

      const service = yield* PermissionV2.Service
      expect(yield* service.ask(assertion({ action: "todowrite", resources: ["*"] }))).toEqual({
        id: PermissionV2.ID.create("per_test"),
        effect: "allow",
      })
      expect(yield* service.list()).toEqual([])
    }),
  )

  it.effect("denies omitted-agent permissions when no primary default agent exists", () =>
    Effect.gen(function* () {
      yield* setup()
      const { db } = yield* Database.Service
      yield* db
        .update(SessionTable)
        .set({ agent: null })
        .where(eq(SessionTable.id, SessionV2.ID.make("ses_test")))
        .run()
        .pipe(Effect.orDie)
      const agents = yield* AgentV2.Service
      yield* agents.transform((editor) => {
        editor.remove(AgentV2.ID.make("test"))
        editor.remove(AgentV2.ID.make("build"))
      })

      const service = yield* PermissionV2.Service
      expect(yield* service.ask(assertion())).toEqual({ id: PermissionV2.ID.create("per_test"), effect: "deny" })
      expect(yield* service.list()).toEqual([])
    }),
  )

  it.effect("evaluates bash with the normal configured-rule semantics", () =>
    Effect.gen(function* () {
      yield* setup([{ action: "*", resource: "*", effect: "allow" }])
      const service = yield* PermissionV2.Service
      const bash = assertion({ action: "bash", resources: ["pwd"] })
      expect(yield* service.ask(bash)).toEqual({ id: PermissionV2.ID.create("per_test"), effect: "allow" })

      yield* setRules([])
      expect(yield* service.ask(bash)).toEqual({ id: PermissionV2.ID.create("per_test"), effect: "ask" })
      expect(yield* service.get(PermissionV2.ID.create("per_test"))).toBeDefined()
    }),
  )

  it.effect("uses saved bash approvals while preserving configured deny precedence", () =>
    Effect.gen(function* () {
      yield* setup()
      const saved = yield* PermissionSaved.Service
      yield* saved.add({ projectID: Project.ID.global, action: "bash", resources: ["pwd"] })

      const service = yield* PermissionV2.Service
      expect(yield* service.ask(assertion({ action: "bash", resources: ["pwd"] }))).toEqual({
        id: PermissionV2.ID.create("per_test"),
        effect: "allow",
      })
      expect(yield* service.list()).toEqual([])

      yield* setRules([{ action: "bash", resource: "*", effect: "deny" }])
      expect(yield* service.ask(assertion({ action: "bash", resources: ["pwd"] }))).toEqual({
        id: PermissionV2.ID.create("per_test"),
        effect: "deny",
      })
    }),
  )

  it.effect("resolves an asked permission once", () =>
    Effect.gen(function* () {
      yield* setup()
      const { service, fiber, request } = yield* waitForRequest()
      expect(yield* service.list()).toEqual([request])
      expect(yield* service.forSession(request.sessionID)).toEqual([request])
      expect(yield* service.forSession(SessionV2.ID.make("ses_other"))).toEqual([])
      expect(yield* service.get(request.id)).toEqual(request)
      yield* service.reply({ requestID: request.id, reply: "once" })
      yield* Fiber.join(fiber)
      expect(yield* service.list()).toEqual([])
      expect(yield* service.get(request.id)).toBeUndefined()
    }),
  )

  it.effect("defects when an asked permission is declined", () =>
    Effect.gen(function* () {
      yield* setup()
      const { service, fiber, request } = yield* waitForRequest()
      yield* service.reply({ requestID: request.id, reply: "reject" })
      const exit = yield* Fiber.await(fiber)

      expect(exit._tag).toBe("Failure")
      if (exit._tag === "Failure")
        expect(
          exit.cause.reasons.some(
            (reason) => Cause.isDieReason(reason) && reason.defect instanceof PermissionV2.DeclinedError,
          ),
        ).toBe(true)
      expect(yield* service.list()).toEqual([])
    }),
  )

  it.effect(
    "feedback rejection cancels sibling requests with recoverable feedback rather than a user-decline defect",
    () =>
      Effect.gen(function* () {
        yield* setup()
        const first = yield* waitForRequest()
        const second = yield* waitForRequest({ id: PermissionV2.ID.create("per_sibling") })
        expect(first.request.id).not.toBe(second.request.id)
        yield* first.service.reply({
          requestID: first.request.id,
          reply: "reject",
          message: "Use task-owned public sources",
        })
        for (const fiber of [first.fiber, second.fiber]) {
          const exit = yield* Fiber.await(fiber)
          expect(exit._tag).toBe("Failure")
          if (exit._tag !== "Failure") continue
          expect(
            exit.cause.reasons.some(
              (reason) => Cause.isDieReason(reason) && reason.defect instanceof PermissionV2.DeclinedError,
            ),
          ).toBe(false)
          expect(Cause.findErrorOption(exit.cause)).toMatchObject({ value: { _tag: "PermissionV2.CorrectedError" } })
        }
        expect(yield* first.service.list()).toEqual([])
      }),
  )

  it.effect("stores and removes saved resources for a project", () =>
    Effect.gen(function* () {
      yield* setup()
      const service = yield* PermissionV2.Service
      const asked = yield* Deferred.make<PermissionV2.Request>()
      const events = yield* EventV2.Service
      const unsubscribe = yield* events.listen((event) =>
        event.type === PermissionV2.Event.Asked.type
          ? Deferred.succeed(asked, event.data as PermissionV2.Request).pipe(Effect.asVoid)
          : Effect.void,
      )
      yield* Effect.addFinalizer(() => unsubscribe)
      const fiber = yield* service.assert(assertion({ save: ["src/*"] })).pipe(Effect.forkScoped)
      const request = yield* Deferred.await(asked)
      yield* service.reply({ requestID: request.id, reply: "always" })
      yield* Fiber.join(fiber)

      const { db } = yield* Database.Service
      expect(
        yield* db.select().from(PermissionTable).where(eq(PermissionTable.project_id, Project.ID.global)).all(),
      ).toMatchObject([{ action: "read", resource: "src/*" }])
      const saved = yield* PermissionSaved.Service
      const id = (yield* saved.list())[0]!.id
      expect(yield* saved.list()).toEqual([{ id, projectID: Project.ID.global, action: "read", resource: "src/*" }])
      yield* service.assert(assertion({ id: PermissionV2.ID.create("per_next"), resources: ["src/next.ts"] }))
      yield* saved.remove(id)
      expect(yield* saved.list()).toEqual([])
    }),
  )

  it.effect("publishes reject reply when a pending permission fiber is interrupted", () =>
    Effect.gen(function* () {
      yield* setup()
      const events = yield* EventV2.Service
      const replied: EventV2.Payload[] = []
      const unsubscribe = yield* events.listen((event) =>
        Effect.sync(() => {
          if (event.type === PermissionV2.Event.Replied.type) replied.push(event)
        }),
      )
      yield* Effect.addFinalizer(() => unsubscribe)
      const { service, fiber, request } = yield* waitForRequest({
        action: "external_directory",
        resources: ["/outside/file.ts"],
      })

      expect(yield* service.list()).toEqual([request])
      yield* Fiber.interrupt(fiber)
      expect(yield* service.list()).toEqual([])
      expect(replied.map((event) => event.data)).toEqual([
        { sessionID: request.sessionID, requestID: request.id, reply: "reject" },
      ])
    }),
  )
})

it.effect("reviews gray-zone commands in process and audits the outcome without broadening project scope", () =>
  Effect.gen(function* () {
    yield* setup()
    let review = "allow"
    const received: unknown[] = []
    const fixture = yield* Effect.acquireRelease(
      Effect.sync(() =>
        Bun.serve({
          hostname: "127.0.0.1",
          port: 0,
          async fetch(request) {
            expect(new URL(request.url).pathname).toBe("/chat/completions")
            expect(request.headers.get("authorization")).toBe("Bearer test-review-key")
            received.push(await request.json())
            if (review === "failure") return new Response(null, { status: 503 })
            return Response.json({
              choices: [
                {
                  message: {
                    content: JSON.stringify({ decision: review, reason: "Use the workspace staging directory." }),
                  },
                },
              ],
            })
          },
        }),
      ),
      (server) =>
        Effect.sync(() => {
          server.stop(true)
        }),
    )
    yield* Effect.acquireRelease(
      Effect.sync(() => {
        const key = process.env.PHASEAGENT_REVIEWER_API_KEY
        const url = process.env.PHASEAGENT_REVIEWER_BASE_URL
        process.env.PHASEAGENT_REVIEWER_API_KEY = "test-review-key"
        process.env.PHASEAGENT_REVIEWER_BASE_URL = fixture.url.href
        return { key, url }
      }),
      ({ key, url }) =>
        Effect.sync(() => {
          if (key === undefined) delete process.env.PHASEAGENT_REVIEWER_API_KEY
          else process.env.PHASEAGENT_REVIEWER_API_KEY = key
          if (url === undefined) delete process.env.PHASEAGENT_REVIEWER_BASE_URL
          else process.env.PHASEAGENT_REVIEWER_BASE_URL = url
        }),
    )
    const service = yield* PermissionV2.Service
    const events = yield* EventV2.Service
    const recorded: string[] = []
    const unsubscribe = yield* events.listen((event) =>
      Effect.sync(() => {
        if (event.type === PermissionV2.DecisionEvent.type) recorded.push(JSON.stringify(event.data))
      }),
    )
    yield* Effect.addFinalizer(() => unsubscribe)

    const operation = (mode: "auto" | "auto-full", command = "rm -r staging") =>
      assertion({
        action: "bash",
        resources: [command],
        mode: { mode, projectRoot: "/project" },
      })
    yield* service.assert(operation("auto", "printf ok"))
    const denied = yield* service
      .assert(
        assertion({
          action: "external_directory",
          resources: ["/other/case/*"],
          mode: { mode: "auto", projectRoot: "/project" },
        }),
      )
      .pipe(Effect.flip)
    expect(denied).toBeInstanceOf(PermissionV2.CorrectedError)
    expect(received).toHaveLength(0)

    yield* service.assert(operation("auto"))
    expect(received).toHaveLength(1)
    expect(yield* service.list()).toHaveLength(0)
    expect(recorded.at(-1)).toContain("Automatic review (allow)")

    review = "correct"
    const correction = yield* service.assert(operation("auto")).pipe(Effect.flip)
    expect(correction).toMatchObject({ feedback: "Automatic review (correct): Use the workspace staging directory." })

    review = "review"
    expect(yield* service.ask(operation("auto"))).toMatchObject({ effect: "ask" })
    const [pending] = yield* service.list()
    expect(pending?.metadata?.approvalReason).toContain("Automatic review (review)")
    yield* service.reply({ requestID: pending.id, reply: "reject" })
    expect(yield* service.ask(operation("auto-full"))).toMatchObject({ effect: "deny" })

    review = "failure"
    const outage = yield* service.assert(operation("auto-full")).pipe(Effect.flip)
    expect(outage).toMatchObject({ feedback: "Automatic review service returned HTTP 503." })
    expect(yield* service.list()).toHaveLength(0)
  }),
)
