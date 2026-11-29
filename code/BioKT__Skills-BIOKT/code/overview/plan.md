# Overview — plan mode

Plan one working week: read the calendar, collect project state, cap the number of active fronts, give each deep-work block one front with one concrete target, draft the agent tasks to launch at the start of each block, and log plan vs. outcome.

Invoked from [SKILL.md](https://github.com/BioKT/Skills-BIOKT/blob/HEAD/overview/SKILL.md) when `$ARGUMENTS` starts with `plan`. Run from the machine with access to all hosts.

## Arguments

| Argument | Effect |
|----------|--------|
| `plan` | Plan next week; but if today is Mon–Wed before 12:00 (`plan.timezone`), plan the current week |
| `plan this` / `plan next` | Force current / next week |
| `plan <YYYY-MM-DD>` | Plan the week containing that date |
| `plan dry [this\|next\|<date>]` | Everything except calendar writes and file writes (no plan file, no `fronts.md`, no Outcome append, no snapshot) |
| `plan retro` | Only the retrospective of the last plan (P7), then stop |

The week runs Mon 00:00 → Sat 00:00 `plan.timezone`. Its label is the ISO week: `date -j -f %Y-%m-%d <monday> +%G-W%V` (on GNU `date`: `date -d <monday> +%G-W%V`) (e.g. `2026-W49`).

---

## Configuration

All tunables live in the `plan:` section of the personal config file (see SKILL.md Step 0 and [config.example.yaml](https://github.com/BioKT/Skills-BIOKT/blob/HEAD/overview/config.example.yaml)). If that section is missing, tell the user that `plan` needs it, offer to add an example section to the config, and stop. The steps below reference the keys as `plan.<key>`:

| Key | Meaning |
|-----|---------|
| `plan.timezone` | Display time zone; 24 h; dates `YYYY-MM-DD` |
| `plan.working_window` | Working hours, Mon–Fri |
| `plan.load_hours` | Weekly load classes: normal ≤ `normal_max`; heavy ≤ `heavy_max`; overloaded above |
| `plan.cap_active_fronts` | Cap on active fronts (teaching in term time counts as one front) |
| `plan.min_deep_block_min` | Minimum deep block (shorter remnants become slack) |
| `plan.deadline_horizon_days` | A "hard deadline" within this horizon is top priority |
| `plan.dormant_after_days` | Dormant = no activity, no running jobs, nothing ready for analysis |
| `plan.max_blocks_per_front` | Max deep blocks per front per week (a front with a deadline ≤ 7 days may take all) |
| `plan.agent_launch_min` | Agent launch slot: first N minutes of each deep block |
| `plan.max_agent_threads` | Agent threads at once, same front as the block |
| `plan.teaching_gets_deep_blocks` | Whether teaching fronts get deep blocks (default no: grading etc. is hidden workload scheduled outside deep blocks) |
| `plan.exam_lookback_days` | Grading is implied for the 2 weeks after an exam in this lookback |
| `plan.long_lab_run` | ≥ `days` days in the week with ≥ `hours` h of lab sessions → "no research capacity those afternoons" |
| `plan.uncommitted_target_pct` | Target share of uncommitted time |
| `plan.tag` | Tag put in every event description the skill creates (`{week}` = ISO week label) |
| `plan.template` | Weekly template: day, start, end, type (deep, slack, review, fixed, batch), note |
| `plan.calendars` | Calendars: `id`, `role` (`load` or `constraint`), optional `write: true` (the one calendar the skill may write to), optional `teaching: true` |
| `plan.event_classes` | Ordered title regexes, first match wins; optional `calendar:` restriction. Classes: exam, teaching, 1:1, group meeting, seminar, external, other |
| `plan.lab_session_regex` | Teaching events matching this are lab sessions (long-lab-run rule) |
| `plan.holidays` | Public holidays (`date`, `name`) |
| `logs_dir` | Files: fronts `<logs_dir>/fronts.md`; plans `<logs_dir>/plans/YYYY-Www.md` |

Any calendar not listed is not read. **Constraint-only** calendars (`role: constraint`): their busy intervals count as unavailable time and count toward load, but their titles, descriptions, locations and attendees never appear in chat, files or created events — refer to them only as "personal commitment".

**Front priority** (highest first): 1. hard deadline within the horizon → 2. results ready for analysis → 3. writing in `draft` or `review` → 4. stale front marked `Important: yes` → 5. the rest. Ties: nearest deadline, then most open tasks.

---

## P0 — Week and question budget

1. Determine the target week and label from the arguments. Today's date: `date +%F`, weekday and hour: `date +%u%H`.
2. The whole run may ask the user **one** round of questions (P4/P7 combined, plus any calendar ambiguity from P3). Confirming the calendar write in P9 is a confirmation, not a question round. If the user's reply doesn't answer a question, proceed with the stated default and say so in the output.
3. For `plan retro`: run P7 only (it needs no scan and no calendar), then stop.

## P1 — Collect project state (reuse SKILL.md Steps 1–3)

Run SKILL.md Steps 1–3 unchanged, with `extra=1` and `since` = date of the newest `<logs_dir>/*.md` snapshot (14 days ago if none). Do not print the digest. From the parsed result plus the extra sections, for each machine project record:

- **open tasks** (TODO.md `- [ ]`), **writing** status, **machines**, **running jobs** (live: `===PROC:` / `===JOB:`).
- **JOBS.md rows** (`---JOBS---`): job, machine, ID, status. Parse leniently: strip `**`/`~~`; take the `Status` column if the table has one, else the first status word found anywhere in the row (case-insensitive: running, pending, complete(d), failed, killed, cancelled). A row is **finished** if its status is `complete`/`failed`/`killed`/`cancelled` or it is struck through; a row still marked `running` whose ID is absent from the live `ps`/`squeue` output of its machine is **probably finished** (say "probably"). `===DONE:` lines (sacct, SLURM hosts) give finished SLURM jobs since `since`; if sacct returns nothing (accounting off), rely on JOBS.md + live queue silently.
- **last activity**: the date of `---LABNOTEBOOK-LAST---`; if `NONE`, the `---MTIME---` date (newest file at depth ≤ 2, `data/` excluded). Take the max across machines.

Derived marks:
- **ready for analysis**: at least one job finished (or probably finished, or a `===DONE:` line) since the last snapshot, and no LABNOTEBOOK entry dated after the job's finish (if the finish date is unknown, after JOBS.md `Last updated`) — i.e. results not yet looked at. Name the job(s).
- **stale**: exactly the [analyze.md](https://github.com/BioKT/Skills-BIOKT/blob/HEAD/overview/analyze.md) stale rule — task set identical across ≥ 3 consecutive snapshots in `<logs_dir>/*.md`, and running jobs = 0 in those snapshots. With fewer than 3 snapshots containing the project, it cannot be stale; say "stale: n/a (k snapshots)" once, not per project.

**Non-machine fronts** — `<logs_dir>/fronts.md`:

```
# Fronts
## <Front>
Deadline: YYYY-MM-DD        (optional)
Status: active|paused|done
Important: yes              (optional; marks it for priority tier 4)
- [ ] task
```

A `## <Name>` that matches a machine project name holds that project's status/deadline/importance overrides (it may have no tasks). If `fronts.md` does not exist: add to the question round "List your non-machine fronts (grants, reviews, teaching, committees, supervision) with deadlines and 1–3 tasks each"; write the file from the answer (not in `dry`). If no answer, plan with machine projects only and say so.

**Merge** into one list of fronts: machine projects (status `active` unless fronts.md says otherwise; a project with no fronts.md entry is **dormant** if past the dormancy threshold — dormant ones are listed in one line, not counted toward the cap) + fronts.md fronts with `Status: active` + **Teaching** if the target week or the exam lookback contains teaching/exam events (term time; counts as one front). `done` fronts are ignored.

## P2 — Retrospective input (if a previous plan exists)

Find the newest `plans/*.md` for a week before the target week. If it has no `## Outcome`, P7 runs and its table goes into the question round.

## P3 — Read the calendar (read-only)

For each calendar in `plan.calendars`, call `list_events` with `calendarId`, `startTime` = Monday `T00:00:00`, `endTime` = Saturday `T00:00:00`, `timeZone` = `plan.timezone`, `pageSize` 250 (follow `nextPageToken`). For calendars with `teaching: true`, also read the exam lookback window. Then:

- **Time handling**: use each event's own `dateTime` with its offset, convert to `plan.timezone`. All-day events (`date` only) are **notes**, not hours.
- **Exclude from load**: events with transparency `transparent` / availability free (mention them as notes, e.g. a visitor arriving — but never for constraint-only calendars), events the user declined, and events whose description contains the plan tag (the skill's own). Free events are still classified and still count for clashes (marked "free") and for hidden workload (an exam marked free still implies grading).
- **Classify** with the classification table. Constraint-only events are class `personal` and are not shown.
- **Load**: union of all busy intervals (load + constraint calendars) clipped to the working window, Mon–Fri, so overlaps are not double-counted. Report total hours, hours per class (personal as one number), and the class from the thresholds.
- **Clashes**: (a) overlapping events (show both titles, times; a constraint-only side is "personal commitment"); (b) events cutting into template slots of type deep, review, slack, or the fixed Fri 1:1 slot when the event is not itself a 1:1.
- **Hidden workload**: an exam in the lookback or in the week → "grading <course>, due ≈ <exam + 14 d>"; a long lab run → "no research capacity <days> afternoons"; any other pattern that obviously implies prep (e.g. a talk the user gives) → one line.
- **Holidays**: if a weekday of the target week is in the holiday table (or there is an all-day event that is plainly a holiday), check whether load-calendar events exist that day. If they do, add to the question round: "<date> is <holiday> but <events> are on the calendar — is it a working day?" Default if unanswered: treat it as a holiday (no blocks generated that day; the events still count toward load and are flagged). If no events exist, treat it as a holiday silently and note it.

## P4 — Cap on active fronts

If active fronts (Teaching included) exceed the cap: in the question round, list each active front with last activity, nearest deadline, open-task count, and marks (ready/writing/stale), and ask which to pause. **Never pause anything without the user's answer.** On confirmation, set `Status: paused` in fronts.md (creating a stub `## <Project>` entry for a machine project) — not in `dry` (show the edit instead). If unanswered: plan with the top-`cap` fronts by priority, list the rest as "over cap (not paused)", and say so.

If the user asks to add a front while at the cap, require them to name the front that goes; do not add it otherwise.

## P5 — Build the week

1. Start from `plan.template` for each working day of the week (holidays removed).
2. Subtract all busy intervals (incl. personal) from deep, review and slack blocks. A deep block may split; each piece ≥ the minimum stays deep, shorter pieces become slack. Review and batch blocks that are cut are kept at the nearest free 30/60 min and flagged.
3. By load class:
   - **normal** — keep all surviving deep pieces.
   - **heavy** — keep at most one deep block: the morning (08:30–13:00) with the most free time; place the block in that morning's largest free window (≥ minimum, ≤ that day's template length). Ties: the larger usable window, then the earlier day. All other deep pieces become slack.
   - **overloaded** — no deep blocks. Output a **triage list** instead: events of class seminar/other/external that could be declined or delegated, tasks without a deadline to postpone, tasks an agent or a student could take.
4. **Assign fronts** to deep blocks in chronological order: rank eligible active fronts by the priority order (teaching excluded unless `plan.teaching_gets_deep_blocks`); give the top front its blocks first, consecutively, up to the per-front maximum, then the next. One-line reason per assignment, naming the tier ("deadline 2026-12-10", "3 jobs finished on server1, not analysed", "writing: draft").
5. **Target** per deep block: one concrete outcome taken from that front's open tasks, preferring judgement work (write/draft/decide/design/interpret/read). A second block on the same front takes the next task. If no task fits, write "no task fits — define one" rather than inventing.
6. **Slack** blocks stay empty. Never assign work to them. Report the uncommitted share: (working window − busy − deep − review − batch) / working window, against `plan.uncommitted_target_pct`.

## P6 — Agent launch list

For each deep block, at most 2 tasks, on the block's front only, launched in its first 10 minutes. Only mechanical or parallelisable work: analysis scripts on finished data, literature sweeps (literature-search tools), figure regeneration, reformatting, first drafts of admin text. **Never** the judgement work of the block, and never submitting, restarting or modifying simulations or jobs (those need the user's validation). Spec per task:

`Goal | Inputs (paths/machine) | Constraints | Done when | If unsure: stop and note it, don't ask`

Review time: the 13:00 batch if the block ends by 13:00 and the task is short, otherwise ~17:00. If a block has no suitable task, say "none".

## P7 — Retrospective

Read the previous plan's `## Blocks` deep rows. In the (single) question round, show:

```
| Day | Start | Front | Target | done / partly / lost | cause if lost |
```
causes: meeting, email, agent supervision, student, admin, other. Also ask: "Slack used: how many hours, on what?"

From the answer compute deep hours done (done = full block, partly = half, lost = 0) vs. planned, and active fronts in that plan. Append to the previous plan file (not in `dry`; show it instead):

```
## Outcome
Deep hours: <done>/<planned>
Active fronts: <n>
Slack used: <h> h — <on what>
| Day | Start | Status | Cause |
|-----|-------|--------|-------|
| Mon | 10:00 | done | — |
```

If unanswered, do not write an Outcome; say "retro pending" in the output.

## P8 — Output and logging

Print in this order:
1. Week label + dates, load (h, class, per-class breakdown), clashes, hidden workload, holidays/notes — ≤ 5 lines (clashes may be a short list).
2. Fronts: active (n/cap) with marks and nearest deadline; paused; dormant (one line); one line each.
3. Day-by-day schedule: `| Day | Time | Block | Front | Target |` (include calendar events as `event: <class> <title>`, constraint ones as `personal`), then the one-line reasons and the uncommitted share.
4. Agent launch list per block, full spec.
5. Last week's outcome: deep hours done/planned, main cause of losses (or "retro pending" / "no previous plan").

Unless `dry`: write `<logs_dir>/plans/YYYY-Www.md` (`mkdir -p` first) in exactly this format (no `## Outcome` until the retro):

```
# Weekly Plan — YYYY-Www (YYYY-MM-DD → YYYY-MM-DD)
Load: <h> h (<normal|heavy|overloaded>)
Active fronts (<n>/<cap>): A; B; C
Paused fronts: D; E
## Blocks
| Day | Start | End | Type | Front | Target |
|-----|-------|-----|------|-------|--------|
| Mon | 10:00 | 13:00 | deep | A | ... |
| Wed | 15:00 | 17:00 | slack | — | — |
## Agent tasks
- [Mon 10:00] A — <goal> | review 13:00
```

`Type` ∈ deep, slack, review, batch. `Paused fronts:` is `—` if none. If the file exists (re-run), overwrite it after showing the diff. Also save a standard snapshot of the scan (SKILL.md Steps 4–6 format, `save` behaviour) so weekly snapshots accumulate for `analyze`; do not print that digest.

## P9 — Calendar write (only after explicit confirmation; never in `dry`)

1. List the events to create: `Deep: <Front>` (description: target outcome + tag), `Hold`, `Weekly review` — the calendar with `write: true` only, `availability` BUSY, times in `plan.timezone`, every description containing `[overview-plan YYYY-Www]`. Batch blocks are not created.
2. On a re-run for the same week, first `list_events` on the `write: true` calendar for the week with `fullText` = the tag; show the diff (create / update / delete) of the skill's own events only.
3. Wait for an explicit "yes". Then create/update/delete, using `notificationLevel` NONE. Never move, edit or delete an event without the tag. Report clashes; do not resolve them.
4. Report what was written.

## Rules

- Calendar is read-only except P9.
- No contents of constraint-only calendars in any output or file.
- One question round per run; never pause a front or write fronts.md without the user's answer.
- English; 24 h `plan.timezone`; `YYYY-MM-DD`.
