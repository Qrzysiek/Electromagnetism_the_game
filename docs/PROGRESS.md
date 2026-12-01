# Long computations

How this repository's long computations are run so that they can be followed (`/progress`)
and lose at most an hour of work when interrupted (the owner, 2026-10-20). The rules are in
`CLAUDE.md`; this is the reference. The tool: `scripts/progress.py` (`run`, `chain`,
`status`, `watch`, `estimate`; its docstring).

## Launching a long computation (more than a few minutes)

1. **Estimate before starting**, per item and in total; within 50 % is good enough. Tube levels
   with metals: `python scripts/progress.py estimate <level.json>` (carriers × steps ×
   1.5e-6 s); otherwise the timings below, or time one item first.
2. **Run it through the wrapper**, counting this computation's items with a pattern that
   matches one line per finished item (each computation has its own: see the table):
   `python scripts/progress.py run <job> --total N --each S --match "<regex>" [--idle] -- <command>`
   Its output goes to `target/progress/<job>.log`.
3. **Say it in the message**: what runs, N items × ~S s ≈ total, and that `/progress` shows
   where it is.
4. **When woken or asked, check**: measured per item against the estimate. Over 1.5 times
   slower: find out why before waiting longer.
5. **Waiting on it costs context** (CLAUDE.md, context economy; DEC-59). A session woken after
   its prompt cache has lapsed (an hour) reads its whole context again at full price, and
   every turn of a large session re-reads it all even from the cache. Before launching a run
   longer than the cache lasts, either hand off (the steps after the run written into
   `docs/HANDOFF.md`, the session cleared, a fresh one finishing from it), or, when the steps
   after it need this session's context and it is small, wait warm:
   `python scripts/progress.py wait <job>` as a background task returns at the run's end or
   after 50 minutes (`--max`, seconds; exit 0 done, 1 failed or lost, 3 still running), and
   is re-armed at once, with no other work, while the run goes on. In a chain (below) the
   coordinator waits, not a part.

## Chains of parts: a fresh subagent per part (DEC-59)

A chain of tasks longer than one session should carry runs as parts, each a fresh subagent,
the main session a lean coordinator (the owner asked for subagents per part, 2026-12-01; the
system prompt otherwise says not to spawn agents unasked).

- **The plan** is a section of `docs/HANDOFF.md`, "Chain <name>": numbered parts, each with a
  checkbox, its goal, its first steps as commands, where its results go; a "Notes" list that
  each part extends for the next. The coordinator keeps in its context only the plan and
  each part's report.
- **A part** is one `general-purpose` subagent (the Agent tool, in the background) with this
  prompt and nothing more:
  > Chain <name>, part <k>: read docs/HANDOFF.md's chain section and do part <k> only; the
  > checks CLAUDE.md requires; commit (never push); update the handoff (tick part <k>, notes
  > for the next); where the chain section's rules differ from this prompt, they win; reply
  > in at most 150 words ending with one line
  > `status: continue | run <job> -- <command> | review | blocked: <question>`.

  CLAUDE.md is in a subagent's context from its start (the dry run, 2026-12-01), so the
  prompt need not point to it. A part's cost is about 50 000 tokens of context, nearly all
  the fixed start read from the cache.
- **A run** longer than a few minutes is never waited on by a part: it prepares everything
  and returns `run <job> -- <command>` (the command a `progress.py run` line). The
  coordinator launches it as its own background task (it must outlive the part), waits at no
  token cost (the task's notification at its end; past the cache's hour, `progress.py wait
  <job>` re-armed), then spawns the next part, which reads the results.
- **The status line:** `continue`, the next part at once; `run`, as above; `review` or
  `blocked`, stop, with the part's summary or question as the chat's last message (not
  cleared: the owner reads it there).
- **Weigh each step:** the coordinator does a trivial one itself (a status check, a one-line
  fix); a part may take a short follow-up step in its own context when it needs that
  context; a fresh agent when the next step is independent of the current context or that
  context is large. Every agent's fixed start (the system prompt, the tools, CLAUDE.md) is
  the same each time and mostly read from the cache.
- **A usage limit:** `~/.claude/tools/watch_limit.py`, a background task of the coordinator,
  wakes it at the reset; it spawns the interrupted part again (the handoff and `git status`
  say where it stopped).
- **Guards:** at most 25 parts a chain; before each spawn the coordinator checks
  `target/relay/STOP` (the owner's brake: any file there stops the chain with a report); a
  part that fails twice (no status line, or its checks failing) becomes `blocked`.
- **The log, at no token cost:** hooks (`.claude/settings.json`, `scripts/hooks/relay.py`)
  append each finished subagent's transcript and each cleared session's to
  `target/relay/<date>.md`, rendered by `scripts/transcript_log.py` (the prompts, the
  assistant's text, each tool call summarized with its result cut to 20 lines, the tokens:
  the context at the end, the cache's reads and writes, the output). After `/clear` the
  SessionStart hook prints the handoff's Start section into the new context, so "continue"
  suffices. A hook never fails the session (its errors: `target/relay/hook-errors.log`).
  Claude Code reads the project's settings from the folder the session started in, and
  reloads them while it runs: a session started in the main checkout and working in a
  worktree gets the hooks once they are in the main checkout's `.claude/settings.json`; the
  hook then runs the scripts of the checkout it is called in (`git rev-parse`), else of the
  main one.

## Chunks: never more than an hour of work at risk

A computation that would take an hour or more is split into consecutive chunks of at most
an hour each (less is better), each saving its results before the next starts, so that an
interruption (the owner needs the machine, a crash, a restart) loses at most one chunk. The
chunks run one after another by themselves, without the owner's input:

    python scripts/progress.py chain <job> --plan target/progress/<job>.plan.json [--idle]

The plan: `{"chunks": [{"name": "...", "cmd": [...], "total": N, "each": S, "match": "..."}, ...]}`.
Each chunk runs as `run` would (its log `target/progress/<job>-<k>.log`, kept: often it is the
chunk's result); each one that finishes is recorded in `target/progress/<job>.chain.json`; a
failed chunk stops the chain (look at its log, fix, and run the same command again: it
resumes at the first chunk not finished, as after any interruption). Launch the chain itself
in the background. A chunk that writes its own results should write them as they come, so
that even a chunk cut short keeps most of its work. Ways to split this repository's long runs:
- `generator window`: one slider at a time (`--element K`) and its range in parts
  (`--from`/`--to`), each part's intervals appended to a results file.
- `generator analyze`: one level per run (and fewer `--samples`/`--runs` if a level alone
  exceeds an hour).
- Golden hashes for levels without a recorded hash (`UPDATE_GOLDEN=1 cargo test --release -p
  level --test per_level`, each computed twice): in groups with `GOLDEN_ONLY=<part of the
  names>` (the file keeps the other entries).
- The heavy tests (`-- --ignored`): by a range of levels, each a filter (`level::1`,
  `level::12`); a level whose checks passed is skipped when rerun, so a chain of them
  resumes (`affected.py run --part K/N` too).
- `generator tube-scan`: a placements file per chunk (or one placement per process, run in
  parallel when the machine is free).
- Design scripts: write each result as it comes (append to a JSON lines file) and skip the
  ones already written when restarted.

## Runs of independent items: `scripts/runner.py` (DEC-23)

Anything that runs many independent items (tests, a scan's points, design runs) goes through
`scripts/runner.py`: from a plan (`runner.py run <job> --plan plan.json`: the items' commands
and their inputs, the job's own inputs such as the program's binary) or as a library
(`affected.py` does). Each item's outcome is saved as it finishes, keyed by the fingerprint of
its command and inputs. While it runs, from another terminal:

    python scripts/runner.py ctl <job> pause | resume | stop | skip ITEM | jobs N
    python scripts/runner.py state <job>             # outcomes, and where it stopped

An item past four times its expected time is hung: the job stops there (the next items may
hang too; `--on-hang continue` goes on), and the incident log names it with its output's end.
Items are timed by the machine's awake time (a sleep counts neither toward the limit nor in
the times recorded), and `progress.py run` and `chain` keep Windows from sleeping when idle
(`--allow-sleep` lets it).
Fix it and run the same command again: the item that stopped the job runs first, finished
items whose inputs are unchanged are not rerun, and those the fix changed are. `state --save
FILE` keeps a ledger, `--load FILE` restores one. The heavy tests' job is `affected`.

## Item patterns and timings (owner's 16-thread machine, full speed, 2026-10-20)

| computation | item | `--match` | per item |
|---|---|---|---|
| `cargo test --workspace` | a test binary | `^test result:` | the fast tier: the per-level checks are ignored (DEC-16) |
| `cargo test --release -p level --test per_level -- --ignored` | one level's checks (129) | `^test \S+ \.\.\. ` | seconds for most, minutes for metal tubes |
| `python scripts/affected.py run [--filter F] [--part K/N]` | one heavy test (a level) | `^\[\d+/\d+\] ` | seconds for most, up to ~10 min for a metal tube; four at a time |
| `UPDATE_GOLDEN=1 cargo test --release -p level --test per_level` | a level | `^\S+: [0-9a-f]{16}$` | its golden hash: the one its test recorded (instant), else both runs of its reference twice |
| `generator window` (tube level) | one slider value | `^\[window\]` | one preview run (`estimate`) |
| `generator tube-scan` | one placement | `^\d+: ` | one run at `--refine` (`estimate`: preview or verification) |
| `generator check` (tube level) | the level | `^  cost:` | preview + verification (Laminations 36 + 124 s) |
| `generator analyze` | a tenth of a phase | `^\[analyze\] .*: \d+/\d+ after` | tube levels: ~1 preview per new placement |
| `python scripts/levels.py --only …` | a level | `reference (verified|NOT VERIFIED)` | its `check`, plus a search if it has no reference |
| `python scripts/pairs.py --only X` | the whole run | `^physics worker:` | a game build (~1.5 min) and a second per case |

Metal tube runs: 1.4–1.6e-6 s per carrier-step (`progress.py estimate`); the verification has
twice the carriers and twice the steps: ~4 times the preview. Several runs at once share the
cores: their times add up roughly as if run one after another.
