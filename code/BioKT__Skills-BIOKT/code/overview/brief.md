
# Overview — brief mode

Invoked from [SKILL.md](https://github.com/BioKT/Skills-BIOKT/blob/HEAD/overview/SKILL.md) when `$ARGUMENTS` starts with `brief`; the rest of the arguments are this mode's `$ARGUMENTS`. Produces a 2–5 page **executive brief per project** (PDF) — where the project stands, what progress was made, and the best next moves, strategic and computational — plus a one-page portfolio cover note.

The brief is a *decision document for the user*, not a status dump. Status dumps already exist (`/overview`, CHECKPOINT.md). A brief earns its pages by **interpreting** the evidence and **recommending** — while keeping what is documented clearly separated from what is inferred.

Parse `$ARGUMENTS`:
- *(empty)* or `all` — briefs for **every** project with status files, plus the cover note. If more than 6 projects qualify, first list them (name, host, last-activity date from the MTIME extra) and ask for confirmation or a subset before writing anything: each brief is a long read and a PDF build.
- `<Project> [<Project> ...]` — briefs for the named projects only. Each token is a project folder name (`Tau_jR2R3`), a path relative to the projects root (`IDPs/Tau_jR2R3`), or an absolute/`~` path. `.` means the project containing the current directory. A name matching several projects is ambiguous: list the matches and ask. A path that points at a sub-project folder under a project root is briefed as that sub-project. Cover note only if ≥2 projects.
- `top <N>` — the N highest-priority projects by Step 4 score
- `since:<YYYY-MM-DD>` — progress window start (default: date of the project's previous brief; else 60 days ago)
- `dry` — do everything except writing files; print the Markdown of each brief

Options combine, e.g. `brief IDPs/Tau_jR2R3 since:2026-10-01 dry`.

---

## Step 1 — Scan (reuse overview Steps 1–4)

Run SKILL.md Steps 1–4 with `extra=1` (same scan as `plan`), to get the project list, machines, running jobs/processes, priority score, and the JOBS / LABNOTEBOOK-LAST / MTIME extras. Select the projects per `$ARGUMENTS` (resolving paths against the scanned project directories; a path that matches none is an error, not a guess).

State the selection and the projects' host(s) in one line before continuing.

## Step 2 — Gather evidence per project

For each selected project (on the host where it lives; use one SSH command per remote project), read **only** these sources, in this order. Record the modification date of each — it is printed in the brief.

1. `README.md` — aim and scope.
2. `CHECKPOINT.md`, `TODO.md` — current state, open tasks. Also any nested `CHECKPOINT.md`/`TODO.md` at most 2 levels below the project root (sub-projects/aims), excluding `data/`.
3. `JOBS.md` — running, finished, failed runs. Cross-check with the live scan from Step 1; the live scan wins on conflict.
4. `LABNOTEBOOK.md` — entries dated inside the progress window (newest first). If none, say so: it is a finding.
5. Manuscript: top-level `*.tex`, or inside `paper/`, `manuscript/`, `writing/`. Read the abstract, section headings, and count `TODO`/`\todo`/`XXX`/`??` markers. Do **not** read the full text.
6. `docs/brief/` — the most recent previous brief, if any (for the "since last brief" delta).

Do not read: `data/`, raw trajectories, `CLAUDE.md`/`AGENTS.md` (instructions, not status), anything under the config's `exclude_read` paths.

**Staleness.** If CHECKPOINT.md is older than 14 days, or newer files exist (MTIME extra) that postdate both CHECKPOINT.md and the last LABNOTEBOOK entry, flag it: the brief's "where we are" may be out of date. Say so in the brief rather than papering over it.

**Missing sources.** Note which sources were absent (e.g. "no LABNOTEBOOK.md"). Never fill a gap with a guess.

## Step 3 — Analyse

Before writing, work out for each project (keep notes short; they are not output):

- **The question.** What scientific question is the project answering, and what result would answer it?
- **Distance to answer.** What is *done and validated*, what is *done but unvalidated*, what is *missing*?
- **Critical path.** The shortest chain of steps from here to the answer or the paper. What is it blocked on (compute, a decision, a person, a figure, a reference calculation)?
- **Risks.** Sampling adequacy, validation against experiment/reference, force-field or protocol doubts, stale or contradictory notes, single points of failure (one person, one machine).
- **The call.** Decide the Verdict label before writing. Signals of *no progress*: no dated result since the last checkpoint; runs launched but not analysed; the same quantity recomputed with new settings; task list growing faster than it closes; scope widening while the main comparison is unquantified. Signals of *ready to write*: the central claim has a number with an error estimate, a control or reference, and a replicate or block analysis; the remaining open items are polish, wording, or optional extras; a draft already exists. Signals of *past diminishing returns*: several independent attempts at the same open question have failed and the next ones are variations.
- **Candid view.** Hot takes are welcome in the Verdict and in Recommended moves: say what you would stop doing. They must stay falsifiable and traceable to the evidence, and must be labelled as opinion.
- **Candidate moves.** Strategic (what to commit to, drop, merge, or write up) and computational (what to run next).

**Honesty rules (scientific record standards):**

- Every factual claim about the project's state must be traceable to a source file in the evidence list. Quote numbers exactly as documented (value, unit, error); never round, convert, or recompute silently.
- Opinion is allowed and wanted in the Verdict and the moves, but never as a statement of fact about the data. Mark **interpretation** as interpretation ("Assessment:", "Likely…"). Mark **unknowns** as unknowns.
- Do not claim a result is converged, validated, or publishable unless the sources say how that was checked. If they do not, write "validation not documented".
- Recommendations are **proposals**. Never state a calculation's cost, number of windows, simulation length, force field, etc. unless it is documented or clearly labelled as a suggestion to be confirmed. Where a parameter is genuinely a choice (force field, cutoff, protocol), list it under **Decisions for the user** rather than picking.
- Do not launch, submit, or modify anything. The brief is read-only with respect to the science.

## Step 4 — Write the brief (Markdown source)

Target length: **2 pages for a quiet project, up to 5 for an active one** (≈ 900–2500 words with the tables); the two narrative sections take roughly a third of it. Cut before padding. Use exactly these sections, in this order; omit a section only if empty and then do not mention it.

```markdown
---
project: "<Project>"
date: "<YYYY-MM-DD>"
subtitle: "<host(s)> · progress window since <YYYY-MM-DD>"
title-meta: "<Project> — Executive brief"
byline: "<brief.byline from config, omit if unset>"
---

## Bottom line
::: bottomline
3–4 sentences of plain prose (no bold, no lists): the question, how far along
(one honest phrase), the single most important next move, and the one thing
most likely to go wrong. Details belong in the sections below.
:::

## Verdict
Open with one bold label from this fixed set, then 3–6 sentences of candid,
opinionated assessment in the first person plural or impersonal ("my read"):
**Advancing** · **Advancing, but not toward the claim** · **Slowing** ·
**Stalled** · **Ready to write** · **Ready to write, after N things** ·
**Past diminishing returns (park or stop)** · **Unclear (record too stale)**.
Say plainly if we have not been making progress, if the project is stalled,
if it is mature enough for a manuscript, or if effort is going into the wrong
thing. Give the evidence for the call (days since the last documented
result, results vs. runs launched, tasks closed vs. opened, repeated
reruns, gap between what has been computed and the claim), a confidence
(low/medium/high), and what would change your mind. If "ready to write":
the one-paragraph outline of the paper that the data support today and the
shortest list of what is still missing.

## The story so far
Two to four paragraphs of connected prose, not bullets: the scientific
question and why it matters; the approach in one or two sentences; what has
been established so far, with the key numbers (value, unit, error, and the
source in brackets); and where the project stands now and what it is
waiting for. Written so that someone who knows the field but not the project
can follow the arc.

## What the results mean
One to three paragraphs of interpretation, explicitly labelled as the
assessment. What do the results show and not show? Which claims they
support, which they do not yet support, and what is missing to support them
(a control, a reference, a replicate, convergence evidence). Name the
alternative explanations a referee would raise. Use hedged, calibrated
language ("suggests", "is consistent with", "does not yet show") and never
state a conclusion the sources do not back. If the evidence is too thin to
interpret, say that instead.

## Where we are
Compact table of workstreams/aims:
| Workstream | Status | Evidence |
Status ∈ {done & validated, done, running, blocked, not started}; Evidence is
the source file (and date) behind the status. One or two lines of prose
after it on writing status (none/draft/submitted/review/published) and what
the manuscript still lacks, if one exists.

## Progress since <window start>
What actually happened in the window (from LABNOTEBOOK/JOBS/CHECKPOINT):
completed runs and analyses, key numbers with errors, decisions taken.
If a previous brief exists: what changed relative to its recommendations —
which were taken, which were not.

## Compute
Running / queued / failed jobs and where (host, job id). Anything idle that
should not be. One line if nothing is running.

## Risks and open questions
Ranked, each with why it matters for the conclusion (not just that it exists).

## Recommended moves
### Strategic
2–3 moves, ranked. For each: the move, the rationale, the trade-off or what
it displaces, and what would make you change your mind.
### Immediate calculations
Ranked list or table (max 5):
| # | Calculation | Question it answers | Inputs ready? | Blocked by |
"Inputs ready?" must be justified from the evidence. Add cost/time only if
documented; otherwise "to estimate".

## Decisions for the user
Numbered list of the choices that only the user can make (including any
force-field / protocol / scope choices raised above). Each one line.

## Evidence and gaps
Sources read with modification dates; sources absent; staleness warnings;
anything contradictory between sources.
```

Style: prose first. "The story so far" and "What the results mean" carry the argument and must be real paragraphs; tables and lists support them and never replace them. Progress is a short narrative paragraph followed by dated bullets only where dates matter. Plain declarative prose, no marketing language, no emoji, no hedging filler. Equations/units in LaTeX inline (`$k=2000$`, `kJ mol$^{-1}$`). Use the project's own terminology (aim names, system identifiers).

If a project has several independent aims (like a umbrella project with sub-projects), keep one brief but make "Where we are" a per-aim table and rank moves across aims.

## Figures (optional, max 3)

Figures make a brief readable, but they are evidence, so the rules are strict:

- **Reuse, never regenerate.** Pick existing project figures (typically `figures/` or `analysis/figures/`, newest version of the figure that the manuscript or CHECKPOINT points to). Copy them into `docs/brief/figs/` under their original names (the figure naming convention already encodes system/observable/version). From a remote project, `scp -p` them. Do not redraw, crop, or restyle.
- **Look before including.** Read each image; it must support the sentence it sits next to. Compare any numbers printed on it with the numbers in the text, and report mismatches in "Evidence and gaps" (they have already caught a stale error bar once).
- **Caption** = what is plotted (panels as labelled), the source path, host, and modification date, plus any watermark or provisional flag visible on the figure. No interpretation beyond what the project's own sources state; cite the TODO/LABNOTEBOOK item.
- **Insert** as `![**Figure N.** caption](https://github.com/BioKT/Skills-BIOKT/raw/HEAD/overview/figs/%3Cfile%3E){width=NN%}` inside "Progress" (or "Where we are"). Typical widths: composite multi-panel 60%, small 45%.
- If no suitable figure exists, say nothing; do not draw a substitute chart from documented numbers unless the user asks.
- Keep the total within 5 pages: shrink figure widths before cutting text.

## Step 5 — Build the PDF

Output location:

- Project on the **local** machine (or on several including local): `<project>/docs/brief/`
- Project **only on a remote host**: build in `<logs_dir>/briefs/<Project>/` locally, then `scp` the PDF and `.md` to `<project>/docs/brief/` on the host. If the copy fails, leave the local copy and say so.
- File names: `brief_<Project>_<YYYY-MM-DD>.md` and `.pdf` (same date as the brief; if one exists for today, bump `_v2`, `_v3` — never overwrite). Keep the `.md` next to the PDF: it is the source for regeneration and for the next brief's delta.

Create `docs/brief/` if absent (`mkdir -p`); check that `docs/` is not git-ignored in a way that surprises: tell the user whether the new files are tracked or ignored (`git check-ignore`), do not change `.gitignore` or commit.

Compile. Template files in this skill's directory: `brief.lua` (title block; moves the Bottom line into it as the abstract), `brief-header-common.tex`, and one style file `brief-header-<style>.tex`. Two styles, chosen by the optional `style:` key in the front matter (default: `brief.style` from the config, else `fair`): `fair` (sans title and headings, grey rounded abstract card, serif body; after Meta FAIR preprints) and `iclr` (Times, heavy top bar, centred title and abstract; after ICLR preprints). Use the same style in the build command and in `-M style=`.

```bash
cd <project>/docs/brief
sk=~/.claude/skills/overview; st=fair   # sk = this skill's directory
pandoc brief_<Project>_<date>.md -o brief_<Project>_<date>.pdf \
  -M style=$st -N --shift-heading-level-by=-1 \
  --pdf-engine=xelatex --syntax-highlighting=none \
  --lua-filter $sk/brief.lua \
  -H $sk/brief-header-common.tex -H $sk/brief-header-$st.tex \
  -V documentclass=article -V geometry:a4paper,margin=2.0cm \
  -V fontsize=11pt
```

The filter escapes LaTeX special characters in the project name. Check the compile log:

- any `Missing character` / `Overfull` warning → fix the source (replace the glyph or wrap the string) and recompile; **do not** ignore it,
- page count outside 2–5 → tighten or expand the text, then recompile (`pdfinfo` or `mdls -name kMDItemNumberOfPages`).

If `pandoc`/`xelatex` is missing, keep the `.md`, say so, and do not fall back to another engine without asking.

## Step 6 — Cover note (≥2 projects)

Write `<logs_dir>/briefs/portfolio_<YYYY-MM-DD>.md` and `.pdf` (same build as above, `project: "Portfolio"`). One page:

1. **Recommended order of attention this week**, ranked, one line of justification each. Respect the cap on active fronts (`plan.cap_active_fronts`, default 4): if more projects are active than the cap, say which to park and why.
2. **Table**: Project | Host | Writing | Running jobs | Phase | Top move | Staleness warning.
3. **Cross-project observations**: shared compute contention, shared dependencies (a person, a dataset, a method), and projects with nothing to do that could be closed or merged.
4. **Decisions for the user** consolidated from the briefs (deduplicated).

## Step 7 — Report

Print, per project: the PDF path, page count, and the "Bottom line" paragraph. Then the cover-note path. Run `open` on the cover note (or the single brief) so the user can read it. Flag every staleness warning and every missing source in the terminal output too.

Do not offer to run the recommended calculations. If the user wants one, it goes through the relevant simulation skill with the normal propose-then-execute flow.

---

## Rules

- Read-only on project science: the only files written are `docs/brief/*` in each project and the cover note under `<logs_dir>/briefs/`.
- Never overwrite an existing brief.
- No invented numbers, estimates, or parameter choices (see Step 3).
- No commit, push, or `.gitignore` edit.
- If a project's evidence is too thin to support a recommendation (empty CHECKPOINT, no notebook), write a short brief that says so and recommends refreshing the status files (`/checkpoint save`, `/todo`) as the first move — do not fabricate substance.
- Brief dates use `YYYY-MM-DD`.
