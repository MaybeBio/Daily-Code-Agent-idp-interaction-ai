---
name: overview
description: Aggregate CHECKPOINT.md and TODO.md from all your research machines and produce a prioritized digest; `analyze` mines saved snapshots for trends (task velocity, stale projects, plan outcomes); `plan` plans the working week from your calendar with a cap on active fronts, one front per deep-work block, an agent launch list and a plan-vs-done log; `brief` writes a 2–5 page executive brief (PDF) per project — state, progress, strategic and computational next moves. Machines, paths and calendars come from a personal config file. Use when planning the day/week, checking project status across machines, reviewing progress over time, deciding what to work on next, or writing project summaries.
argument-hint: "[day | save | <Project> | analyze [<Project>] | plan [dry] [this|next|<YYYY-MM-DD>] | plan retro | brief [<Project|path>...|top N] [since:<YYYY-MM-DD>] [dry] | init]"
allowed-tools: Bash, Read, Write
---

# Overview

Collect project status and running-job information from the local machine and every reachable remote machine in your configuration, then produce a prioritized digest. Companion modes: `analyze` (trends), `plan` (weekly plan), `brief` (executive briefs).

> Run this skill from the machine that has SSH key access to all the others (typically a laptop).

**Companion skills.** The status files this skill reads follow the conventions of the `checkpoint` (CHECKPOINT.md), `todo` (TODO.md), `jobs` (JOBS.md) and `bitacora` (LABNOTEBOOK.md) skills in the same repository. Without them the scan still works; the digest is just thinner.

---

## Step 0 — Load configuration

Look for the config file at `$OVERVIEW_CONFIG`, else `~/.claude/overview/config.yaml`. Parse it with a YAML-aware tool, not by guessing: `yq -o=json . <file>`, or `ruby -ryaml -rjson -e 'puts YAML.safe_load_file(ARGV[0]).to_json' <file>`, or Python with PyYAML (any one that is installed). [config.example.yaml](https://github.com/BioKT/Skills-BIOKT/blob/HEAD/overview/config.example.yaml) in this skill's directory documents every key.

Keys used here: `logs_dir`, `status_files`, `marker_files`, `process_regex`, `exclude_scan`, `exclude_read`, `hosts` (`name`, `local`, `root`, `depth`, `slurm`), `extra_projects`, `priority_keywords`. Expand `~` and `$HOME` locally for local hosts; leave them for the remote shell on remote hosts.

**No config found** (or `$ARGUMENTS` is `init`): do not guess hosts. Ask the user, in one round: the local projects root, the other machines (SSH aliases, roots, which have SLURM), and where to write logs. Offer to write `~/.claude/overview/config.yaml` from the answers (`mkdir -p` the directory, never write inside the skill's own directory) and then, for `init`, stop. Otherwise continue in **local-only mode** with the answers given.

Never print the config file's contents back verbatim in shared output (briefs, snapshots, plans): it lists machines and calendars. Host names appear in the digest only as the machine labels the user chose.

## Parse arguments

Parse `$ARGUMENTS`:
- *(empty)* — full digest, all projects
- `day` — top 3 highest-priority projects only
- `save` — full digest, all projects, then save output to `<logs_dir>/`
- `<ProjectName>` — deep dive on that one project across all machines
- `analyze [<ProjectName>]` — no machine scan; read [analyze.md](https://github.com/BioKT/Skills-BIOKT/blob/HEAD/overview/analyze.md) in this skill's directory and follow it
- `plan [this|next|dry|retro]` — read [plan.md](https://github.com/BioKT/Skills-BIOKT/blob/HEAD/overview/plan.md) and follow it (weekly plan; needs the `plan:` config section). It reuses Steps 1–3 below with `extra=1`.
- `brief [<Project|path>...|top N]` — read [brief.md](https://github.com/BioKT/Skills-BIOKT/blob/HEAD/overview/brief.md) and follow it (empty = all projects, with a confirmation gate above 6). It reuses Steps 1–4 below with `extra=1`.
- `init` — Step 0 only

`analyze`, `plan`, `brief` and `init` are reserved words, not project names. The raw modes (empty, `day`, `save`, `<ProjectName>`) run Steps 1–6 with `extra=0`: they only connect to the machines and build the digest; their output and the snapshot format are fixed (Step 5) and must not change.

---

## Prerequisites

SSH key-based authentication must work for every remote host in the config (`ssh -o BatchMode=yes <name> true`). If a host fails, tell the user and show:

```bash
ssh-keygen -t ed25519   # skip if a key already exists
ssh-copy-id <name>
```

---

## Step 1 — Scan the local machine

For each host with `local: true` (and each `extra_projects` entry on it), run both file scanning and process monitoring locally.

**Status files** (substitute `<root>`, `<depth>`, and build the `-name` alternation from `status_files` + `marker_files`):
```bash
find -L <root> -maxdepth <depth> <exclude: -not -path "<glob>" for each exclude_scan> \
  \( -name "CHECKPOINT.md" -o -name "TODO.md" -o -name "CLAUDE.md" -o -name "AGENTS.md" \) 2>/dev/null
```

Group results by parent directory — each unique parent is one project (name = directory basename). For each project directory found, read its status files. Marker files (`marker_files`) make a project visible to the scan but hold instructions, not status — note which exist, do not read them. Label results with the host's `name`.

For each `extra_projects` entry, scan only its top level (`depth` as given): read only the status files at that level, never anything below it, and never any path in `exclude_read`.

**Plan-mode extras (`extra=1` only; skip in raw modes).** For every local project directory found (not `extra_projects`), also collect:
```bash
d=<project dir>
echo "---JOBS---"; cat "$d/JOBS.md" 2>/dev/null || echo "NONE"
echo "---LABNOTEBOOK-LAST---"
grep -m1 -E "^## [0-9]{4}-[0-9]{2}-[0-9]{2}" "$d/LABNOTEBOOK.md" 2>/dev/null || echo "NONE"
echo "---MTIME---"
find "$d" -maxdepth 2 -path "$d/data" -prune -o -type f \
  -exec stat -f %Sm -t %Y-%m-%d {} + 2>/dev/null | sort | tail -1
```
(On Linux use `stat -c %y … | cut -c1-10` or `find -printf "%TY-%Tm-%Td\n"`.)

**Simulation processes (macOS has no /proc):**
```bash
ps -eo pid,args | grep -v grep | grep -E "<process_regex>" | \
while IFS= read -r line; do
  pid=$(echo "$line" | awk '{print $1}')
  cwd=$(lsof -p "$pid" -a -d cwd -Fn 2>/dev/null | grep ^n | sed 's/^n//' || echo "unknown")
  echo "===PROC: $cwd | $line"
done
```

---

## Step 2 — Scan remote machines

For each non-local host, SSH in with a **single command** that collects status files, processes, and (for `slurm: true` hosts) queued jobs. Substitute `<root>`, `<depth>`, `<regex>` (= `process_regex`), the `-name` alternation and exclusions as in Step 1.

### Non-SLURM hosts

```bash
ssh -o BatchMode=yes -o ConnectTimeout=5 <name> \
  'root=<root>; depth=<depth>; extra=<0|1>; since=<YYYY-MM-DD>
   files=$(find -L "$root" -maxdepth $depth <exclude> \( -name "CHECKPOINT.md" -o -name "TODO.md" -o -name "CLAUDE.md" -o -name "AGENTS.md" \) 2>/dev/null)
   if [ -z "$files" ]; then echo "NO_STATUS_FILES"; else
     echo "$files" | xargs -I{} dirname {} | sort -u | while read d; do
       echo "===PROJECT: $(basename $d)"
       echo "---CHECKPOINT---"
       cat "$d/CHECKPOINT.md" 2>/dev/null || echo "NONE"
       echo "---TODO---"
       cat "$d/TODO.md" 2>/dev/null || echo "NONE"
       echo "---AGENT-FILES---"
       ls "$d" 2>/dev/null | grep -x -E "CLAUDE\.md|AGENTS\.md" || echo "NONE"
       if [ "$extra" = 1 ]; then
         echo "---JOBS---"; cat "$d/JOBS.md" 2>/dev/null || echo "NONE"
         echo "---LABNOTEBOOK-LAST---"
         grep -m1 -E "^## [0-9]{4}-[0-9]{2}-[0-9]{2}" "$d/LABNOTEBOOK.md" 2>/dev/null || echo "NONE"
         echo "---MTIME---"
         find "$d" -maxdepth 2 -path "$d/data" -prune -o -type f -printf "%TY-%Tm-%Td\n" 2>/dev/null | sort | tail -1
       fi
       echo "===END==="
     done
   fi
   ps -eo pid,args --no-headers 2>/dev/null | grep -v grep | grep -E "<regex>" | \
   while IFS= read -r line; do
     pid=$(echo "$line" | awk '"'"'{print $1}'"'"')
     cwd=$(readlink /proc/$pid/cwd 2>/dev/null || echo "unknown")
     echo "===PROC: $cwd | $line"
   done' 2>&1
```

### SLURM hosts (`slurm: true`)

Same command, plus, before the closing quote:

```bash
   squeue -u $USER --noheader -o "%.10i %.40j %.10T %.10M %Z" 2>/dev/null | \
   while IFS= read -r line; do
     echo "===JOB: $line"
   done
   if [ "$extra" = 1 ]; then
     sacct -u $USER -X -n -S "$since" -s CD,F,TO,CA,OOM \
       -o JobID,JobName%40,State,End,WorkDir%150 2>/dev/null | \
     while IFS= read -r line; do echo "===DONE: $line"; done
   fi
```

`extra` is `0` in raw modes (then the output is byte-identical to the scan without the extras) and `1` in `plan` and `brief` modes. `since` is only used when `extra=1`: the date of the newest `<logs_dir>/*.md` snapshot (or 14 days ago if none). The `---JOBS---`, `---LABNOTEBOOK-LAST---`, `---MTIME---` and `===DONE:` sections are consumed only by `plan` and `brief`; Step 3 ignores them.

**Connection error handling:**
- **Connection refused / timeout** → mark host as **unreachable**, continue to next.
- **`NO_STATUS_FILES`** → mark as **no projects with status files** (jobs may still be present).
- Otherwise → parse output block by block.

---

## Step 3 — Parse and synthesize

For each project (local and remote), extract:

- **Goal**: the paragraph under `## Current Goal` in CHECKPOINT.md (first 2–3 sentences suffice)
- **Writing status**: scan CHECKPOINT.md for a line matching `**Writing:**` and extract the value. Valid values are `none`, `draft`, `submitted`, `review`, `published`. Default to `none` if the line is absent.
- **Open tasks**: all lines matching `- [ ]` in TODO.md
- **Machine**: which host(s) this project was found on
- **Agent files**: which of the `marker_files` exist (from `---AGENT-FILES---`, or the local scan)

**Job/process association:** For each `===PROC:` and `===JOB:` line, take the working directory and match it against the project directories found on that host: the project is the one whose directory is the longest prefix of the job's working directory. Attach matched jobs/processes to their project. Collect unmatched ones as orphans.

**SLURM job fields** (from `===JOB:` lines, space-separated): jobid, name, state, elapsed-time, workdir.

**Process fields** (from `===PROC:` lines): everything before ` | ` is the CWD; after is `<pid> <full-args>`. Truncate args at 80 characters for display.

Flag any project that appears on **more than one machine** with a warning — the status files may be out of sync. (A directory on one machine without status files that mirrors a project living on another is a stale copy; the machine with status files is the live one.)

Skip projects where both CHECKPOINT.md and TODO.md are missing or empty **and** no jobs are running. Exception: a project with a marker file but no status files is not skipped silently — list it by name in a single closing line, **Projects without status files**, with the marker file(s) it has, so it is known to exist and can be given a `TODO.md`.

---

## Step 4 — Prioritize

Sort projects by priority score (higher = more urgent):

1. **Running jobs** — any active SLURM job or matching process → boost priority
2. **Open task count** — more open tasks → higher priority
3. **Urgency keywords** — scan CHECKPOINT.md and TODO.md for the `priority_keywords` and for explicit dates (current year, month names). Each hit adds weight.
4. **No open tasks and no running jobs** → lowest priority (place at the bottom)

If `$ARGUMENTS` is `day`, keep only the top 3 projects.

---

## Step 5 — Output

Print a clean markdown digest. Show **Running jobs** before **Open tasks** within each project block (only include the section if non-empty):

```
# Research Overview — 2026-04-09

## ProjectName  [machine: server1]
**Goal:** One-sentence summary of current goal.
**Writing:** draft
**Running jobs (1):**
- [PID 38291] gmx_mpi mdrun -deffnm metad (server1, cwd: .../ProjectName/runs/f0/metad/)
**Open tasks (3):**
- [ ] task one
- [ ] task two
- [ ] task three

---

## AnotherProject  [machine: laptop, cluster1] ⚠️ multi-machine
**Goal:** ...
**Running jobs (36):**
- [SLURM #84312] umbrella_rep03 — RUNNING 14:22:05 (cluster1, cwd: .../AnotherProject/data/)
- [SLURM #84313] umbrella_rep04 — RUNNING 14:21:58 (cluster1, cwd: .../AnotherProject/data/)
  ... (34 more)
**Open tasks (1):**
- [ ] task
```

When there are many identical jobs (e.g. 36 SLURM array replicas), group them:
```
**Running jobs (36):**
- [SLURM] umbrella_rep* — 36 jobs RUNNING, elapsed 14:22–14:23 (cluster1)
```

After all projects, add a footer:

```
### Machine status
- laptop: OK (0 processes)
- server1: OK (2 processes)
- server2: unreachable
- cluster1: OK — SLURM: 36 jobs, 0 processes

### Orphan jobs (not matched to any project)
- [SLURM #99001] test_run — RUNNING 0:05:12 (cluster1, cwd: /tmp/test/)
```

If `$ARGUMENTS` is a project name, show the **full** CHECKPOINT.md and TODO.md for that project from every machine it was found on, plus all running jobs/processes associated with it.

---

## Step 6 — Save log (only when `$ARGUMENTS` is `save`)

After printing the complete digest:

1. Determine the log filename from the date at the top of the digest: `YYYY-MM-DD_HH-MM.md` using the current time (e.g. `2026-04-10_14-32.md`).
2. Ensure the log directory exists: `mkdir -p <logs_dir>`.
3. Write the full markdown digest (everything printed in Step 5, including the machine status footer) to `<logs_dir>/<filename>` using the Write tool.
4. Print one confirmation line after the digest: `Log saved → <logs_dir>/<filename>`.

Do **not** save when `$ARGUMENTS` is empty, `day`, or a project name.

---

## Rules

- Always print the current date at the top.
- Be concise in goal summaries — one sentence per project unless it's a deep-dive request.
- Do not modify any project files. The only files this skill writes are in `<logs_dir>`, each project's `docs/brief/` (brief mode), and the config file during `init`.
- Job monitoring is best-effort: if `squeue` or `ps` fails on a host, skip silently (do not report an error).
- If `%Z` (SLURM WorkDir) is blank or unavailable, match by job name instead.
- Truncate process args at 80 characters.
- If no projects are found anywhere, say so clearly and suggest checking the config and the SSH key setup.
