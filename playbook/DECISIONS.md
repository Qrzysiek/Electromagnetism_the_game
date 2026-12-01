# Process decisions, for reuse

The decisions behind the rules in [`CLAUDE.template.md`](CLAUDE.template.md), restated for
any repository: each choice, why it was made (with the evidence from this project, where a
rule usually came from a failure), the alternatives turned down, and what to adapt. The
`DEC-n` references point to this repository's own log, `docs/DECISIONS.md`, which has the
full history; the `P-n` numbers are this file's and are cited by the template.

## P-0: The decision log's format

Start the new repository's `docs/DECISIONS.md` with this:

```markdown
# Design decisions

Every design choice: the model, algorithm or design taken, its purpose, what else was
considered and why not, and where it lives. When a choice is changed, its entry is not
rewritten: the change is appended to its history with the reasons.

## DEC-<n>: <short title>

- **Status:** in use | replaced by DEC-<m> | deferred | dropped (since <date>)
- **Area:** <physics | numerics | display | interface | tools | process | …>
- **Choice:** <the model, algorithm or design, precisely>
- **Purpose:** <what it is for; whose request, with the date>
- **Alternatives:** <what else was considered, and why not (measured where possible)>
- **Where:** <files, functions, tests, docs>
- **History:**
  - <date>: chosen. <the reasons, the measurements that decided it>
  - <date>: changed from <a> to <b>. <why: what was found inappropriate, the evidence>
```

Entries are numbered in order and never renumbered.

## P-1: An append-only design-decision log (DEC-8)

- **Choice:** every model, algorithm or design chosen for a feature, a tool or a piece of
  content gets an entry in the same commit; a change appends a dated history line and
  updates the status, and never rewrites the entry.
- **Why:** the owner wanted to see each choice, why it was made, and why it changed when it
  did. Rewritten entries lose the evidence that a choice was tried and failed, and the next
  session tries it again. Here the history lines carry the measurements that overturned a
  choice: the first test-selection rule missed compile-time constants (DEC-16), and the
  first runner skipped hung items, which the owner revised (DEC-23).
- **Alternatives:** commit messages alone (not findable by topic, no status); a wiki
  (drifts from the code; not in the commit that makes the change).
- **Adapt:** start empty with an entry for the log itself. Older choices are added when
  they are next touched, not reconstructed.

## P-2: The owner's rulings cited where they are applied

- **Choice:** a rule that comes from the owner carries the date and, where it matters, the
  owner's words: "(the owner, 2026-11-02: longer is too slow for sensible feedback)". A
  later ruling cites what it supersedes.
- **Why:** an agent cannot tell a deliberate rule from an accident unless the rule says
  where it came from. A dated reason also shows when a rule has been overtaken. For
  example, "every few levels, a full run" was superseded by triggered full runs (DEC-16),
  and the 30 s preview rule was clarified the next day into separate bounds.
- **Adapt:** as is.

## P-3: A handoff document instead of transcripts

- **Choice:** `docs/HANDOFF.md` holds the state (what is on main, what is verified and how),
  the open questions to the owner, and the next steps. Sessions read it first and update it
  last.
- **Why:** sessions end and contexts get compacted. A transcript is too long to reread, and
  a summary of one loses the reasons. The handoff is the one page that must be true.
- **Adapt:** as is. Keep it short; move finished material into the permanent documents.

## P-4: Open problems logged, not lost (the `open-problems` skill)

- **Choice:** a question the literature does not answer, and that cannot be derived in
  reasonable time with the tools at hand, goes into `docs/OPEN_PROBLEMS.md`. Each entry
  gives the precise question, the evidence, what was searched and tried, and the
  workaround in use.
- **Why:** without the log, the workaround looks like the answer, and the search gets
  repeated.
- **Adapt:** the skill is user-level (`~/.claude/skills/open-problems/`), so it already
  works in every repository.

## P-5: Audits archived with their resolution

- **Choice:** each external review goes into `audits/<date>_<fix commit>/` as delivered,
  with a `RESOLUTION.md` giving a verdict and a fix for every remark. `audits/README.md`
  records the audited commit and the fixing commit, so the next audit reviews only
  `git diff <fixed in>..HEAD`.
- **Why:** the remarks would otherwise be fixed once and forgotten, and the next audit would
  start from nothing.
- **Adapt:** as is.

## P-6: Numbers in documents written by the tests that measure them (DEC-22)

- **Choice:** a test records each number a document quotes (`measured(id, value, digits)`
  writes `target/measured/<id>`). The document marks each quote with
  `<!--m:<id>-->0.027<!--/m-->`, which is invisible when rendered. `scripts/measured.py
  update` writes the recorded values in, and `check` lists the quotes that differ.
- **Why:** numbers copied by hand from test output drifted: two table rows were rewritten
  twice as the method changed.
- **Alternatives:** generating whole tables (their setups are prose that no test knows);
  tests asserting the documented numbers (a test would then fail on a documentation lag,
  not on the code).
- **Adapt:** `scripts/measured.py` is generic apart from its document list. The helper is
  about ten lines in each test language.

## P-7: Testing judged by the total time it costs; the heavy tier once per batch (DEC-16, DEC-50)

- **Choice:**
  - The criterion (the owner, 2026-11-27): the testing architecture minimizes the total time
    spent on testing over the project's life (the time checks hold up work or occupy the
    machine, the time spent running, watching and maintaining the tooling, the time lost to
    defects found late), with nothing reaching `main` before every check its changes can
    affect has passed. A check runs when its inputs changed, as late as a failure there still
    costs little. Weigh every new check, cadence or tool by it, with measured numbers.
  - Each commit runs the checks its files call for (`affected.py note` names them): none for
    documents; the scripts' type checks and tests for scripts; the formatter, the linter and
    the fast tier of the modules it can affect for code. A sample (one content item per
    feature, named by a stable slug, the same list CI runs) is a quick check where one helps:
    run after every engine commit it costs more than the rare bisect it spares.
  - The heavy tier is one test per content item, computing the item's expensive runs once and
    taking every check (verdict, budgets, golden hash) on them; ignored by default, runnable
    by name. It runs once per batch: before a push to `main`, and before a long computation
    builds on a changed engine.
  - `scripts/affected.py` records each heavy test's inputs when it last ran (the engine's
    code without comments, layout or unit tests; the lock file and toolchain; the item's data;
    its golden value) and selects those whose inputs differ; any engine code change selects
    every test. It writes the change note for the commit message.
  - Full runs are triggered, not scheduled: when a global input changes, on request, or when
    a bug escapes the checks (log it).
- **Why:** selection is sound only because the runs are deterministic (P-12): a test whose
  inputs are bit for bit unchanged can only give its recorded result. Measured here
  (2026-11-27): heavy verdicts 1.5 h, their coverage 6–10 h more, per engine commit; batching,
  one computation per item and no coverage brought the tier to 20–25 min once per push.
- **Lessons learned the hard way:**
  - Measure what a selection mechanism costs against what it saves before keeping it.
    Coverage-based selection (LLVM coverage of an instrumented build, one process per test)
    cost about four times the verdicts it spared: the instrumented runs are 4–32× slower,
    and any change to a file every test executes (the shared engine) makes all coverage
    stale. Of a month's 20 engine commits, 16 selected every test anyway. It was built and
    tuned for a month before this was measured.
  - Check where the tier's time goes: here 96 % was 21 of 129 items (the metal levels), so
    narrowing the selection elsewhere could save at most the other 4 %.
  - Checks of one item that each recompute the same runs multiply the cost: five tests per
    level computed its runs four times (a hash, a verdict, a determinism check running the
    hash twice). Compute once; check determinism by reproducing the stored hash (another
    process's run), and compute twice only a hash about to be written.
  - Constants are folded in at compile time, so "the files a test executed" misses them;
    any selection by execution must treat declarations separately.
  - The records are shared by every worktree, in the main checkout: per-worktree records
    made each new worktree select everything again.
  - A runner keeps the order it is given: sort the heavy items longest first, or the longest
    run on alone at the end while the other slots wait.
  - A hang limit based on an estimate needs an estimate of the same work (a run that took a
    recorded result in 0.2 s set a 600 s limit on a computation of 30 minutes).
  - Name the items of a sample (CI's, the commit's) by a stable slug, and fail when a name
    matches nothing: a list by number went stale at a renumbering, and the two items it lost
    passed (a test filter that matches nothing passes) for three weeks.
- **Alternatives:** selection by coverage, by file or by function (above: its refreshes cost
  more than they spare when every test executes the shared engine); static selection from
  the module graph (trait impls, macros and generics make it unsafe to under-approximate in
  Rust); a hand-written map from features to modules (goes stale silently); the heavy tier
  before every commit (its cost times every engine commit, where once per push keeps `main`
  as safe); the heavy tier in CI on pushed branches (frees the machine; needs work branches
  pushed and the tier split across runners: the next step if the tier grows).
- **Adapt:** `affected.py` is tied to Rust (the token-level code hash, `#[cfg(test)]`) and a
  data-driven heavy test program (`libtest-mimic`, one trial per item). For another language
  keep the criterion, the inputs-only selection, one computation per item and the batching.

## P-8: Long computations estimated, tracked, chunked and resumable (DEC-23, `docs/PROGRESS.md`)

- **Choice:**
  - Estimate per item and in total before launching (within 50 % is fine), and say it.
  - Run through `scripts/progress.py run` with a regex counting finished items. `/progress`
    shows done/total, time per item against the estimate, and the ETA.
  - Anything of an hour or more is split into chunks of at most an hour, each saving its
    results, chained to run by themselves (`progress.py chain`).
  - Runs of many independent items go through `scripts/runner.py`. Each item runs in its
    own process, N at a time. A ledger keyed by each item's command and inputs records
    every outcome as it comes. `ctl <job> pause|resume|stop|skip ITEM|jobs N` works while
    it runs.
  - An item past four times its estimate is hung, and the job stops there. After the fix
    the same command continues: the stopping item runs first, and only finished items whose
    inputs changed run again.
  - Items are timed by the machine's awake time, not the wall clock: a night's sleep once
    counted as 6.7 h of a test's run, killed it as hung and interrupted its 15 neighbours.
- **Why:** before this, a run with one hung or failing item had to be killed and redone
  whole, twice in one session. "Hangs on one item for several hours" also went unseen,
  because progress was counted per test binary.
- **Alternatives:** nextest alone (per-test timeouts, but no ledger across runs and tests
  only); GNU parallel (not on Windows, no fingerprints); skipping a hung item and going on
  (the owner: the next items may hang too).
- **Adapt:** `runner.py` is generic. `progress.py` is generic except its `estimate`
  subcommand (this game's cost model): drop it or write your own. Write `docs/PROGRESS.md`'s
  table of item patterns and timings anew. Keep an unattended run's machine awake
  (`SetThreadExecutionState` on Windows) and release it at exit.

## P-9: Scripts type-checked and tested like the code (DEC-21)

- **Choice:** `python -m mypy` (mypy's defaults, which check the bodies of annotated
  functions) and `python -m pytest` on every script, locally and in CI. The tests cover what
  could go wrong silently, above all the tools the process trusts (the selection's parser).
- **Why:** the scripts had grown to 9300 lines without checks, and test selection depends on
  one of them.
- **Alternatives:** strict mypy (thousands of annotations on data-like code); pyright (an
  equivalent tool, one more to install).
- **Adapt:** `mypy.ini` and `pytest.ini` as is.

## P-10: A pinned toolchain and CI hygiene (DEC-17)

- **Choice:** `rust-toolchain.toml` pins the compiler and its components; an upgrade is a
  deliberate bump followed by every test. CI installs that toolchain, and its hygiene job
  runs cargo-deny (licences, advisories, sources), cargo-machete (unused dependencies) and
  the documentation with warnings as errors.
- **Why:** golden hashes, exact caches and test selection all assume the compiler does not
  change under them.
- **Adapt:** for other ecosystems, a lock file plus a pinned interpreter or compiler, and
  their audit tools.

## P-11: Structure for safety, and refactors as verified pure moves (DEC-18, DEC-19, DEC-20)

- **Choice:**
  - A quantity is computed in one place and used by every consumer. A doubled background
    came from fields assembled in two places.
  - A constructor leaves every optional part empty, and literals name only what they set
    (`..Tube::new(...)`). One new field had needed 18 literals edited.
  - A named struct replaces several alike positional numbers: a constructor with nine
    positional arguments, four of them alike floats, had invited swaps.
  - Test helpers are shared, not copied.
  - The largest files are split into modules by concern as pure moves: visibility kept
    exactly, paths re-exported, made by a mover that lexes the language, and verified bit
    for bit (golden outputs, every test).
- **Why:** each rule answers a bug class this project actually hit. Splitting by concern
  also made coverage-based selection finer while it was used (P-7).
- **Alternatives:** full builder types (more code for the same safety); new crates for the
  splits (a crate boundary changes privacy, which a pure move must not).
- **Adapt:** as principles.

## P-12: A deterministic authoritative path

- **Choice:** the computation whose results count (here the trajectories) is f64 on the CPU
  and bit-reproducible:
  - no fused multiply-add;
  - a fixed summation order, in parallel reductions too;
  - elementary functions (`sin`, `exp`, `atan2`, …) from a portable library (the `libm`
    crate), never the platform's C library. `clippy.toml` disallows the std methods.

  The GPU is for visuals, and for any simulation where it gains performance without
  becoming a bottleneck for the visuals: a heavy solver (here the full-wave field), a first
  solve that the CPU refines in an iterative algorithm (the owner, 2026-11-27, DEC-48).
  Where such a run decides results, its reproducibility is settled with its design (f32, the
  driver's own compiler and its fused multiply-adds differ between machines, and a CPU
  refinement's last bits depend on the GPU's starting guess).
- **Why:** the golden hashes differed between Windows and Linux CI until the elementary
  functions moved to `libm`: `atan2` in an acceptance margin. Determinism is what makes
  golden hashes, the hash-keyed run cache (keyed by every input including the executable)
  and test selection exact rather than approximate.
- **Adapt:** for a numerical project, take it early; retrofitting changed every hash once.

## P-13: Validation discipline (the owner, 2026-10-20)

- **Choice:**
  - Validation tests compare against analytic or independent results, such as a CAS at
    high precision or an independent implementation.
  - Thresholds are set from the target accuracy before measuring. A threshold change is
    documented with its reason, and never loosened to make a test pass.
  - Symmetry and conservation tests are mandatory for every algorithm that implements the
    model:
    - the system's symmetries;
    - those of the equations of motion and their conservation laws;
    - the background's (translations, rotations, boosts);
    - the discrete ones (P, T, C, their products) and the model's scalings.


    Each is tested against the exact transformed solution, and the model document records
    how well and over what time each holds. They are examples of P-19's approach that must
    always hold, not the whole of it.
  - Every number in an explanatory document is computed by its own script, independently of
    the program, and compared with the program's output. A failed comparison is fixed, not
    widened.
- **Why:** a numerical method can silently break a symmetry, and a threshold fitted to the
  measurement proves nothing.
- **Adapt:** name the model document (here `PHYSICS.md`) and its symmetry section.

## P-14: Disk hygiene (DEC-37)

- **Choice:**
  - Builds go only to the checkout's standard build directories; temporary ones go under
    `target/temp/`.
  - A session's files go to `target/scratch/`; whatever a tracked file cites from there
    moves to `prototypes/` in the same commit.
  - `scripts/cleanup.py` (`status` read-only; `run`) deletes:
    - temporary directories and anything under `target/` its `KNOWN` does not name;
    - builds over their caps (about twice their fresh size; cargo never deletes stale
      builds);
    - cache records older than the program that wrote them;
    - uncited scratch untouched for 14 days;
    - removed worktrees' leftovers.
  - It runs after each merge and whenever a build directory passes 20 GB.
- **Why:** the project reached 84 GB. 66 GB were extra build directories that sessions had
  made and never removed. The rest was stale builds inside the profiles: 26 versions of one
  library. 29 citations in tracked files pointed into one worktree's unversioned scratch.
- **Alternatives:** cargo's unstable gc; cargo-sweep (access times, unreliable on
  Windows); a check at every session start (slow, and it could delete what a running session
  uses).
- **Adapt:** `cleanup.py`'s `KNOWN`, `CAPS`, the rebuild after a cap and the cache rule are
  this project's; the structure is generic.

## P-15: Worktrees, fast-forward merges, and finishing steps

- **Choice:**
  - Work happens on a branch in a worktree.
  - Finished work is merged to main fast-forward only.
  - What the owner runs from the main checkout is rebuilt if code changed.
  - Main and the branch are pushed, then the cleanup runs.
  - The stash is shared by every worktree and session: stash only with a unique tag and
    apply by SHA, or prefer a WIP commit.
  - Commit messages end with the change note (P-7) and the co-author line.
- **Why:** the owner plays from the main checkout. A fast-forward keeps main exactly the
  tested commit.
- **Adapt:** as is.

## P-16: Visual checks without touching the desktop (DEC-29)

- **Choice:** the program has a capture mode. Environment variables open a given state and
  view, it saves a screenshot of its own window at a given frame (or when the results are
  in), and it exits. The agent never sends clicks or keys to the desktop. README
  screenshots are retaken by one script (WebP, a quarter of PNG's size).
- **Why:** the owner uses the machine while the agent works, and a screenshot taken by hand
  is not reproducible. The capture mode also carries regression checks: switching views
  at given frames, minimizing and restoring, abandoning stale computations, and a log of
  the frame rate and the time shown each second (the animation must play on while results
  are computed: the game's had stood still through a verification, DEC-39).
- **Adapt:** design the capture mode in from the start; add a variable for each state a
  check needs.

## P-17: Interactive content: complete, explained, honest, non-trivial

For an interactive simulation or educational game (this project's levels):

- **Reproducible in the sandbox:** the editor edits every field of the content format. Each
  type is destructured exhaustively, with no `..`, so a new field fails to compile until it
  gets a control. The editor's ranges are shared constants that a test validates on every
  shipped file. A new feature needs its control in the same change.
- **Everything explained, without clutter:** every mark drawn that is not hoverable has a
  legend row. Panel text is one short line with the detail on hover. Controls carry hover
  text.
- **Says what it represents** (the owner, 2026-10-21): the real thing shown, what carries
  over, what is simplified or left out. Also its scales: the real-world magnitudes, and the
  dimensionless ratios that decide the behaviour. Each item has a test.
- **No trivial solutions** (DEC-12, DEC-30):
  - nothing solves with the controls untouched or at their first touch;
  - slider ranges hide the answer: no solving interval at 0, an end, or a half's middle,
    and on a logarithmic slider none within 5 % of those;
  - one slider scaling a response in proportion is an introduction at most.
- **Showcase everything feasible:** every control spans all the behaviours the model can
  produce within reason, and the views make them visible. The answer is picked from among
  them, with a comfortable solving interval (about 5 % of a slider).
- **Curriculum:** every new element or concept gets an easy introduction first. Within a
  chapter, difficulty and the number of elements needed rise on average.
- **Timing** (the owner, 2026-11-02/03):
  - the preliminary answer within 30 s;
  - the animation streams without stutter at speed 1, however long it is;
  - the verification within a few minutes;
  - each bound may be exceeded by at most 100 % where that makes an item a lot better.

  What does not fit accurately becomes another format (here an "interlude"). The cost
  meters take these bounds as their budgets, per kind of content: fine within the rule, high
  within the allowance, over beyond it (DEC-49; this project's meters had kept a stricter
  budget for every level, so every slower kind showed red).
- **One source of truth for content:** a generator script builds the content files, which
  are never edited by hand. Every shipped item has a verified reference solution, checked
  in the heavy tier.
- **Adapt:** the rules are about the player's understanding, not about physics. The
  thresholds (30 s, 5 %) are this owner's.

## P-18: One shared engine, extended (the owner, 2026-11-27; DEC-47)

- **Choice:** a new feature extends the engine that exists (its world, solvers and content
  format); a separate world or solver only where that is necessary or very inefficient.
  Here wave optics goes into the tube world's FDTD instead of the boundary-integral solver
  first planned beside it.
- **Why:** every element should cooperate with every other at each scale (a lens beside a
  metal, a beam through a cavity). A second solver for the same field is a second model
  to validate and keep consistent, and its elements cannot meet the others'.
- **Alternatives:** a specialised solver per feature (often more accurate for its own
  case, e.g. a boundary-integral solver for steady scattering, but isolated): kept as a
  test reference where it is exact.
- **Adapt:** as is.

## P-19: Agreement with what is known independently; new guides from failures (the owner, 2026-11-28)

- **Choice:**
  - An approach, not a checklist. Every computed result, whether it decides an outcome or
    is only shown, must agree with what can be known about the system without the method
    that produced it. The symmetries and conservation laws (P-13) are examples that must
    always hold; the main further source is tractable approximations, the simpler models of
    the same system in some regime (a parameter's limit, coarse-graining or a continuum
    limit, linear response, a static or quasi-static limit, a lumped model, the far field).
    Each is checked where it holds, quantitatively where controlled, otherwise
    qualitatively (sign, shape, smoothness, scaling, where the behaviour changes). An
    approximation that discards physics the result depends on cannot judge it; then a set
    of approximations whose domains together cover the system as far as possible. A
    disagreement is resolved, never explained away: name what the approximation neglects,
    predict how that would show (how the gap scales with size, resolution or a parameter),
    test the prediction; if it fails, the result is wrong.
  - New guides from failures. When an error escapes the checks, or a guide is shown wrong
    or incomplete (a counterexample, an argument, another source), generalize instead of
    patching: find the independent knowledge that would have exposed the error; find why
    the guides did not (outside their scope, a kind of check they do not name, named but
    not applied); widen from the instance to the class of failures and to every other place
    where that class can occur; write the class as an approach with the instance as its
    example where it belongs, amending or replacing what the counterexample showed wrong;
    apply it to those places; log the escape and the change.
- **Why (the failures):**
  - A level's electric-field map, a GPU sum of some five thousand f32 terms (a metal's
    carriers, then its background), speckled from pixel to pixel as much as the field: the
    running sum climbed to about 1e4 and its rounding differed between neighbouring pixels.
    The agent called the speckle the carriers' thermal noise without a test; the owner
    refuted it from a tractable approximation that keeps the relevant physics: far from
    its sources a field is the coarse-grained source's (its multipoles) and must be smooth.
    The rules then covered "algorithms that implement physics", the maps counted as visual
    only, and the symmetry classes compare a solution with a transformed one, so nothing
    applied.
  - In the same week the covering set showed its worth on the physics itself: a metal
    plate's AC response against a one-pole (lumped) model missed the square's band of
    modes; against a fluid model it missed the surface's kinetics by 6 to 9 % at the peak;
    only the kinetic theory covered every regime, and each gap was explained by what that
    model neglects, not by tuning.
  - The first rules written after the map bug named its particulars (harmonic potentials,
    f32 budgets, displays): the owner judged them too specific to catch the next error of
    the kind, and asked for the approach, and for the rule that generates such guides.
  - The audit that followed (2026-11-29) found a map drawn from a coarser model than the
    path drawn over it: its error had been measured and disclosed in the legend as a small
    fraction of a potential, yet put the turning line a dozen pixels off the path; the
    same map left out a source kind added later and froze a time-dependent one. Hence the
    rule's addition: judge a shown result against what it is shown beside, at the same
    state and time and with every source, in units of what shows; a disclosed gap is not a
    resolved one.
  - Those maps' checks emulated each shader in f32 on the CPU. A field view's energy flow,
    a product of fields ~1e-7 and ~1e-8 in the program's units, vanished on the GPU a few
    decades below its colour's saturation: its squares fell below f32's normal range, which
    the GPU flushes to zero and a CPU's f32 keeps. Only a check of the picture as drawn
    (the screen read back and compared with the f64 field, pixel by pixel) found it. Hence:
    the result checked is the one produced, in its own arithmetic.
  - That check sampled 3 % of each picture's pixels. A grid's error relative to a field,
    small everywhere, showed only beside the field's nulls on a logarithmic colour scale:
    86 pixels of 560 000, of which the sample met one. Hence: a result is checked wherever
    it shows; a sample finds what is spread, not what is confined to a few pixels, and a
    full check is made cheap without changing its verdict (here: a pixel within a step of
    its centre's expected colour passes, so the footprint around it is evaluated only for
    the others), not thinned.
  - A readback compares the GPU's value at a pixel with a reference at the pixel's centre,
    but the rasterizer snaps vertices to a sub-pixel grid (1/256 of a pixel with 8 bits),
    so the GPU samples up to half a grid step away; where a colour crosses its range within
    a fraction of a pixel, that alone is several colour steps. Hence: compute the
    reference's position exactly (an f32 unprojection was itself 2e-3 of a pixel off) and
    accept the reference anywhere within the rasterizer's offset, no further.
  - "In units of what shows" means each view's own mapping from value to colour: a measure
    written for one view and reused on another with a different scale (a tanh colour
    applied to a logarithmic one) was 1.4 to 2.4 times too lenient. Derive each view's
    measure from its own shader lines.
  - Check a fast approximation against the direct, independent computation at every point
    when that is affordable (a direct sum over every source, seconds per picture on all
    cores), rather than against the same approximation in higher precision: the latter
    checks the arithmetic, not the approximation's truncation.
  - A display with state (a running average, an accumulation) is checked by driving it
    through a short history the check chooses and records (a restart, then a few steps),
    then comparing it with the same recursion computed independently; the history it
    happened to accumulate is long and unrepeatable. Show the check fails without the state
    (the last step alone).
  - A shader's elementary functions are not the CPU's: WGSL allows atan 4096 ULP and log
    only an absolute error near 1, so a CPU emulation of the shader (with libm) cannot see
    their errors. Where their results enter a sum that cancels, remove the cancellation (a
    difference of two atans is one angle, atan(a) − atan(b) = atan2(a − b, 1 + ab)) or use a
    formulation accurate on the GPU (a reduced argument and a short series), and confirm it
    on the GPU itself.
  - A state shown is a sample like a pixel: a picture checked at one time of a run (its
    end) was clean there and speckled two time units before it. Check each picture at
    several times, in increasing order where the state is computed forward.
  - A check that ends without its output must fail: a capture whose window the system
    closed (the display powered off) exited cleanly and was counted as passed. Take an
    output only from the run that just passed, and keep what the check needs (the display)
    on while it runs.
- **Alternatives:** a growing list of specific rules, one per failure (each catches its
  instance and little else, and the list hides the principle); leaving displays out of
  validation ("visual only": how the map bug lived).
- **Adapt:** as is; the approximations follow the domain (here Laplace's and Maxwell's
  equations, the Boltzmann equation, circuits).

## P-20: Context economy: parts that start fresh from a handoff (DEC-59)

- **Choice:**
  - Keep in a session only what its next steps need. A chain of tasks is split into parts
    that each need only what the handoff carries (P-3). At the end of a part, or once the
    context is large and the rest no longer needs its details, the session writes the
    handoff's Start section (the next steps as commands, where each result goes, drafts and
    numbers) and says that it can be cleared.
  - Before launching a run longer than the prompt cache lasts (an hour, or five minutes), the
    session decides: hand off before launching, or wait warm. Waiting warm is a background
    `progress.py wait <job>` that returns at the run's end or after 50 minutes and is
    re-armed at once with no other work. It is chosen only when the steps after the run need
    the session's context and that context is small.
  - A chain longer than one session should carry runs as parts, each a fresh subagent; the
    main session is a lean coordinator. It keeps only the plan (a chain section of the
    handoff: numbered parts with checkboxes, notes for the next) and each part's report of
    at most 150 words ending in a status line (`continue`, `run <job> -- <command>`,
    `review`, `blocked: <question>`). A part never waits on a long run: it hands it back,
    and the coordinator launches it and waits at no token cost. Weigh each step: the
    coordinator does a trivial one itself, a part a short follow-up that needs its context,
    a fresh agent the rest. Guards: a cap on the parts, a stop file, a part failing twice
    becomes blocked. Hooks log every subagent's and every cleared session's transcript as
    Markdown, and print the handoff's Start section after a clear.
- **Why:** a session's whole context is read again on every turn: from the cache at about a
  tenth of the input price, written to it again at 1.25–2 times the price once the cache has
  lapsed. A session that waited 1 h 45 min on a sweep with a large context would have read
  it cold at the end, and every later turn re-reads it all even from the cache. A fresh
  session reads the rules and the handoff only. With a fixed budget, tokens spent on
  re-reading are work not done (the owner, 2026-12-01).
- **Alternatives:** compaction (a lossy summary, made at the cost of reading everything);
  third-party handoff plugins (the project already keeps a handoff, P-3); a subagent per part
  (each starts cold and re-derives its context: right for a self-contained search, not for
  work that builds on the session's); a headless chain of sessions started by a script
  (unattended permissions); waking at a fixed interval regardless of the run (wakes that a
  run-aware wait saves). Subagents per part were first turned down (each starts cold), then
  chosen for chains whose parts the handoff makes self-contained: a part's cold start is the
  fixed prompt, mostly cached, and the coordinator never grows (the owner, 2026-12-01).
- **Adapt:** as is; the cache's lifetime and prices are the provider's, so check them. Hooks:
  project settings load from the folder the session started in, so a hook added in a
  worktree acts only once merged (or in a session started there).
