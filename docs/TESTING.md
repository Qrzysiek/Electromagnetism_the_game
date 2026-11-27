# Testing

The criterion (the owner, 2026-11-27; DEC-50): the testing architecture minimizes the total
time spent on testing over the project's life. That time is three things: the time checks
hold up work or occupy the machine; the time spent running, watching and maintaining the test
tooling; and the time lost to defects found late (finding the commit, redoing work built on
it). The constraint: nothing reaches `main` without every check its changes can affect having
passed. So each check runs when its inputs changed, and runs as late as finding a failure
there still costs little.

## What runs when

| when | checks | time (owner's machine) |
|---|---|---|
| a commit of documents only | none | – |
| a commit that changes the scripts | `python -m mypy`, `python -m pytest` (DEC-21) | ~20 s |
| a commit that changes Rust code, a Cargo file or a level file | `cargo fmt --all`, `cargo clippy --workspace --all-targets -- -D warnings`, and the fast tier of the crates it can affect (`affected.py note` names them) | ~4 min (all crates) |
| a change to the engine meant to keep its results bit for bit (a refactor, a speed-up), when a quick check helps | the sample (`python scripts/affected.py run --sample`: one level per feature; optional) | ~3.5 min |
| before a push to `main`, and before a long computation builds on a changed engine (design scans, the level documents' game data) | the heavy tests the batch selects (`python scripts/affected.py run`): every level after a change to the engine's code, the changed levels' after a change to levels alone | ~20–25 min all |
| the toolchain or `Cargo.lock` changed, on request, or a bug escaped | every heavy test (`affected.py run --all`) | ~20–25 min |

`python scripts/affected.py note` writes the change note for the commit message: the files
changed, the checks they call for, the heavy tests the branch selects (to run before the push)
and the results last recorded. Any heavy test also runs by name (`cargo test --release -p
level --test per_level -- --ignored <part of a name>`).

## The fast tier

`cargo test --workspace` (or `cargo nextest run --workspace`, which shows each test as it
finishes): every unit and integration test but the per-level checks. 346 tests, 3.6 min
under nextest on the owner's 16-thread machine (2026-10-27); the slowest are the tube
engine's tests of `level/tests/tubes.rs`, 2 to 3.5 min each, run side by side. A change to one
crate affects its tests and those of the crates depending on it (physics → level → game,
generator), and the level files the level crate's and the game's tests read
(`cargo test -p <crate> …` runs those alone). CI runs the whole tier on Windows and Linux.

## The heavy tier: one test per level

`crates/level/tests/per_level.rs` makes a test of each shipped level, `level::<level file's
stem>` (129), ignored by default. Each flies its level's reference once (a tube level: the
preview's run and the verification's) and checks, on those runs:

| check | what it asserts |
|---|---|
| reference | every shot's reference verified, the level's step and memory budgets kept (tube levels: the goal met) |
| radiation | the radiation the model neglects below 1e-10 of the launch energy; with radiation reaction, the reaction valid and needed (without it the reference no longer solves, or radiates more than may be neglected) |
| golden (T11, PHYSICS.md §9) | every bit of the runs hashed, equal to `levels/golden_hashes.json` |
| determinism | a hash equal to the file's reproduces a run of another process; one that differs is computed a second time in the same process and must come out the same before it is reported |

Run any by name: a filter is a part of the name.

    cargo test --release -p level --test per_level -- --ignored level::109_
    cargo test --release -p level --test per_level -- --ignored inverter

Four run at a time (they share the process's rayon threads; nextest gives each four threads,
`.config/nextest.toml`). A level whose checks passed is skipped while its physics
(`Level::physics_json`) and the test program are unchanged (`level::run_cache::TestPasses`,
`target/test-passes`, which keep its hash), so an interrupted run resumes; `EM_TEST_FULL=1`
runs it anyway. A recorded hash is still compared with the golden file.

Golden hashes change only when the physics or a level changes intentionally. After one, the
heavy run fails the levels whose hash changed (each reproduced, its other checks passed and
recorded); `UPDATE_GOLDEN=1 cargo test --release -p level --test per_level` then writes the
recorded hashes in seconds (`GOLDEN_ONLY=<part of a name>`: only the matching levels', keeping
the rest), computing twice only a level without a record, and a rerun passes from the records.

## The heavy tests a batch selects

    python scripts/affected.py status     # what the working tree selects, and why
    python scripts/affected.py run        # runs them (--all every one; --sample the sample's)
    python scripts/affected.py note       # the change note for the commit message

Each heavy test's record (the main checkout's `target/affected/verdicts.json`, shared by every
worktree: a run in one is known to the others) holds its inputs when it last ran:

- the engine's code: every file of `crates/physics/src` and `crates/level/src` (their unit
  tests aside) and `per_level.rs`, each hashed without comments, layout or `#[cfg(test)]`
  items;
- the build's global inputs: `Cargo.lock`, the `Cargo.toml` files of the workspace, `physics`
  and `level`, `rust-toolchain.toml`, the compiler's version;
- its level's physics (`Level::physics_json`, hashed, as the program computes it) and its
  golden entry.

| change | selects |
|---|---|
| the engine's code (a body, a declaration, a file added or removed) | every test |
| comments, layout, a file's unit tests | nothing |
| a global input | every test |
| a level's physics (not its texts) | that level's test |
| a golden entry | that level's test (from its record: seconds) |
| a test that failed, or never ran | that test |
| anything else (the game, the generator, the scripts, the documents) | nothing |

Why it is sound: the runs are deterministic (PHYSICS.md §9), so a test whose inputs are bit
for bit those of a passing run passes again. What it relies on: the heavy checks read no file
but their level's and the golden file (a check that starts reading another must add it to the
record), and the engine reads no environment variable that changes a result.

The tests run through `scripts/runner.py` (DEC-23), the longest first, four at a time on a
quarter of the machine's threads each: `python scripts/runner.py ctl affected skip <test>`
(or `pause`, `resume`, `stop`) while they run; a hung test (four times its expected time, ten
minutes at least) stops the run, the incident log says where, and running again after the fix
continues from there.

## The sample

`crates/level/tests/sample.txt` names one level per feature (charges, box electrodes,
ferrites, finite c, drives, beams, radiation reaction, free particles, metal spheres, clouds,
radiation goals, waves, vacuum and metal tubes, rings, a transistor circuit) by its slug, so a
renumbering keeps it, and a slug that names no level stops the run (CI's list named levels by
number until 2026-11-27: the two renumbered on 2026-11-05 matched no test and passed, unchecked
on Linux for three weeks). CI runs it on Linux; `affected.py run --sample` runs it here, a
quick check where one helps (not a rule: after every engine commit it would cost ~3.5 min
each to spare, now and then, the 15–30 minutes of finding at the push which commit changed a
result).

## Why one run per level, and no coverage (measured 2026-11-27)

Until 2026-11-27 each check of each level was a test of its own (533), and `affected.py`
selected them by the files each had executed (LLVM source-based coverage of an instrumented
build, one process per test). Measured on the records of the last full run:

- the heavy tier took 5.87 test-hours (≈1.5 h of the machine): 95.9 % of it the 21 metal
  levels', 3.1 % the other 10 tube levels', 1.0 % the 98 flight and beam levels'. A level's
  checks computed the same runs four times (`golden::` once, `reference::` once,
  `repeated::` twice): 75 % of the tier repeated work. One run per level: 1.31 test-hours,
  23.7 min of the machine (4.5 times less);
- the coverage took 100.5 h of instrumented single-thread runs (6–10 h of the machine), and
  any change to the tube engine's shared files (`level/src/tube/mod.rs`, `fields.rs`,
  `drives.rs`, `lib.rs`, `physics/src/bem.rs`: executed by every test) made all of it stale;
- of the month's 20 engine commits, 16 selected all 533 tests even after declarations were
  followed by name (`prototypes/affected/replay.py`): coverage could only spare the 1 % of
  the time the flight levels take, or the tube levels on a change none of them executes;
- so an engine commit cost about 8 to 11.5 h of tests (verdicts, then coverage), and most of
  that bought nothing.

What dropping coverage gave up: a change confined to engine files no heavy test executes (T2,
`level/src/cost.rs`) now runs the whole tier, once per push (~20–25 min), where coverage selected
nothing. Coverage by function instead of by file (proposed the same day) would have narrowed
more, but every refresh would still have cost about four times the verdicts it spared.

## CI

`.github/workflows/ci.yml`: format, clippy and the fast tier on Windows and Linux; the sample's
heavy tests on Linux (T11 across platforms: the hashes are committed from Windows); the
scripts' type checks and tests; the dependencies' licences and advisories, unused dependencies
and the documentation's links (DEC-17). It runs on a push to `main` and on pull requests.
