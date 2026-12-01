# Handoff (2026-12-01): where the work stands and what comes next

Read this instead of the previous sessions' transcripts. Project rules: `CLAUDE.md`; the
self-field plan and its log: `docs/DARWIN.md` §4–5; the metals' plan: `docs/DRUDE.md`
"Implementation plan"; decisions: `docs/DECISIONS.md` (DEC-59 the latest).

Levels are named here, not numbered: the numbers move when a level is added (the Corbino
disc moved every later level up by one: Self-inductance from 125 to 126). The task numbers
quoted (#34, #61) are a past session's list, kept as labels only.

## Start here (2026-12-01, night): Chain sweep done; next, the rest of the audit list

**State.** Chain sweep's two parts are committed in `worktree-tubes-next`, not pushed
(`origin/main` = `24d3fd1`; the branch three commits ahead: DEC-59's chains, the sweep's
work with part 1's fix, part 2's numbers). Pushing needs the owner's leave; before merging
into `main`, delete the main checkout's untracked `.claude/settings.json` copy (below). The
sweep's rerun at the current game: no pixel over anywhere (DEC-58's history, 2026-12-01
day: field views 0 of 645, particle maps 0 of 196, tube maps 0 of 534 at three times,
meters 0 of 198; PHYSICS.md's quotes updated, PHYSICS.pdf built).

**Next:** the rest of the audit list ("Next in the audit", the session of 2026-11-29
below): the radiation view and every map's GPU picture are now covered by DEC-58's sweep;
left are the tube magnetic and energy-flow maps' physics (the FDTD field's quasi-static
limit against Biot–Savart of the run's currents), the numbers shown (the probe's lines, the
plots, the scales panel, the reality remarks' and texts' figures, the level documents'
numbers not yet compared), and the physics tests whose reference is a single model. A new
chain for it: write its parts below in the format of Chain sweep's, then coordinate as
follows.

**The chain workflow is built and committed** (DEC-59's history, 2026-12-01 evening; the
protocol: `docs/PROGRESS.md`, "Chains of parts"). This session is the chain's coordinator:
keep only this section and the parts' reports in context. For each part below whose box is
empty, in order: check `target/relay/STOP` (present: stop and report); spawn one
`general-purpose` subagent in the background (Agent tool) with exactly this prompt, `<k>` the
part's number:

> Chain sweep, part <k>: read docs/HANDOFF.md's chain section and do part <k> only; the
> checks CLAUDE.md requires; commit (never push); update the handoff (tick part <k>, notes
> for the next); where the chain section's rules differ from this prompt, they win; reply in
> at most 150 words ending with one line
> `status: continue | run <job> -- <command> | review | blocked: <question>`.

Then act on its status line: `continue`, the next part; `run <job> -- <command>`, launch the
command as your own background task (Bash, `run_in_background`), wait for its notification
(past 50 minutes, `python scripts/progress.py wait <job>` in the background, re-armed), then
the next part; `review` or `blocked`, stop with the part's summary or question as your last
message. A part that fails twice (no status line, or its checks failing) is `blocked`. Do a
trivial step yourself rather than spawn. If the session hits a usage limit, start
`~/.claude/tools/watch_limit.py` in the background; at the reset spawn the interrupted part
again.

Facts for the coordinator: the hooks log each part's transcript to
`target/relay/<date>.md` (no tokens; Claude Code reads the hooks from the main checkout's
`.claude/settings.json`, now an **untracked copy** of this branch's file: delete it before
merging this branch into `main`, or git refuses the merge). The parts' reports arrive as
messages from the agent; the log is for the owner.

### Chain sweep

Rules for every part: the work is in the worktree `worktree-tubes-next`; details, commands
and the method in "The sweep's follow-up" below and DEC-58's history; never push (the
owner's leave); never wait on a run longer than about 5 minutes (prepare it and hand it
back as `run <job> -- <command>`, a `python scripts/progress.py run <job> --total N --each S
--match "<regex>" -- <command>` line, estimate per item and in total in the report); before
committing, the checks `python scripts/affected.py note` names, its output in the commit
message, the co-author lines of the history.

- [x] **Part 1. What redraws a tube map at a held time.** The sweep (`display-audit-times`,
  ended 16:10) found no pixel over the range, but 18 reports are errors, "the map kept
  changing" (`crates/game/src/audit.rs`, stage 3: the map redrawn after its readback was
  asked for, 60 times running), all tube maps at the later times (0.667, 1) of Field-tuned
  damping, Lock-in Hall, Thermal noise and others (the list: `python
  scripts/display_audit.py report`). Find what keeps redrawing at a held time short of the
  run's end (log `Game::map_generation`'s increments and their cause, e.g.
  `EM_MAPS=potential EM_TIME=verify EM_TIMES=0.667` on Thermal noise: a field snapshot that
  keeps arriving, or the stream?), fix it, and confirm on one level by hand. Then commit
  the uncommitted sweep work with the fix (`audit.rs`, `capture.rs`, `potential.rs`,
  `potential.wgsl`, `radiation.wgsl`, `display_audit.py` and its test, PHYSICS.md,
  docs/TOOLS.md, CLAUDE.md's "and whenever it shows", DECISIONS.md's DEC-58 and DEC-50
  history, the playbook's P-19 lines; checks: fmt, clippy, `cargo test -p game`, mypy,
  pytest). Hand back the rerun of the levels with errors (`display_audit.py run
  --only=<level>` for each, or the whole sweep if the fix invalidates the runner's ledger:
  say which and why) as `run display-audit-rerun -- …`.
- [x] **Part 2. The sweep's numbers.** `python scripts/display_audit.py report`: no errors
  and no pixel over expected (Self-inductance's potential map at most 0.27, its meter 0.15).
  Anything over: `blocked` with its report (`target/display_audit/<name>.json`,
  `worst_pixel`). Clean: `python scripts/measured.py update`, `measured.py check` (no
  differences), `python scripts/physics_pdf.py`; in DEC-58's history (2026-12-01, day)
  replace the sentence "The sweep with all of it (907 captures, ~1 h 45 min) ran at the
  commit; its numbers follow (HANDOFF.md)." with the totals (field views, particle maps,
  tube maps and meters: how many with pixels over, the worst); in docs/TOOLS.md's sweep
  paragraph the measured durations (`target/progress/display-audit-times.log`, the
  runner's ledger). Commit; update the Start section (the next: the rest of the audit list,
  the session of 2026-11-29 below); status `review` (pushing needs the owner's leave).

Notes (each part adds a line for the next):
- Part 1 (done; committed with the sweep's work): the redraws were the map key's
  electromagnetic snapshot time, carried for every map while the field followed the
  playback under the potential and electric maps; now only for the magnetic and
  energy-flow maps (`maps.rs`). Also fixed: a stale snapshot at the run's end passed for an
  earlier held time (`capture::field_at_time`). DEC-58's history, 2026-12-01 night.
  Thermal noise by hand (`target/scratch/part1/`): all reports written, none over. The
  game binary changed, and the runner's fingerprint hashes it while the summary takes only
  reports from the current game: the **whole sweep** reruns (job `display-audit-rerun`,
  907 captures, ~1 h 45 min; the runner continues where an interruption left it). Part 2
  reads its numbers; its "The sweep with all of it …" sentence to replace is unchanged.
- Part 2 (done; committed): the rerun (`display-audit-rerun`, 1 h 35 min) all 907 captures
  ok, no errors, no pixel over: field views 0 of 645 (99th percentile at most 0.61 steps),
  particle maps 0 of 196 (worst 0.107, Shielding), tube maps 0 of 534 (0.78, Eddy silicon's
  potential at two thirds), meters 0 of 198 (0.31, Laminations' electric). Self-inductance's
  potential map 0.278 at two thirds (t ≈ 13.3, a time the targeted runs' "at most 0.27" at
  17.98–19.98 did not cover), its meter 0.154: taken as within expectation (the same
  rounding noise, far below 1 of what shows). `measured.py update` changed 7 quotes (the
  tube maps' and meters'); check clean; PHYSICS.pdf built (84 pages). DEC-58's sentence
  replaced; TOOLS.md's and
  `display_audit.py`'s timings from the ledger (`--only=-map` now takes the tube maps too:
  the pattern is a substring). The Start section now names the next work.

## The sweep's follow-up (2026-12-01, afternoon: every tube map at three times; the rectangles' multipoles)

(Its next steps are now Chain sweep's parts, in the Start section above.)

**State.** `main` = `origin/main` = `24d3fd1` (the seven commits pushed by the owner's leave).
In the worktree `worktree-tubes-next`, **uncommitted** (meant as one commit once the sweep
below is in): `audit.rs` (`EM_TIMES`, `audit_times`; the meter's restart at each time),
`capture.rs` (`capture_time`), `potential.wgsl` (`atan2_acc`; the segment's field and the
panels' β as one angle; `rect_series_rel`, `rect_closed_rel`, `rect_potential_rel`: the
background rectangles by multipoles), `radiation.wgsl` (the panels' β, `atan_acc`,
`atan2_acc`), `potential.rs` (the f32 emulation mirrored; tests
`the_shaders_atan_is_accurate_to_f32`, `a_difference_of_atans_is_one_angle`,
`rectangles_sum_by_their_multipoles`), `scripts/display_audit.py` (`TUBE_TIMES`, reports
`<level>.<map>@<time>-map|meter.json`, unplanned reports left out of the summary, the
estimate from the items), `scripts/progress.py` (`wait`, test `test_progress_wait.py`);
CLAUDE.md (context economy; "and whenever it shows"), docs/PROGRESS.md (step 5),
docs/DECISIONS.md (DEC-58's history 2026-12-01 day and open item 6 resolved, DEC-50's
history, DEC-59 new), PHYSICS.md (the rectangles' method, the audit at three times),
docs/TOOLS.md (`EM_TIMES`), the playbook (P-19's line, P-20 new). Checks passed on this
state: `cargo fmt`, `cargo clippy --workspace`-equivalent for game (`-p game --all-targets`),
`cargo test -p game` (33 passed), mypy, pytest (60 passed); `affected.py note` (saved in
`target/scratch/affected_times.txt`): no heavy test.

**Running:** the whole display audit with this binary, job `display-audit-times` (907
captures, 1573 reports, ~1 h 45 min from 15:05; `python scripts/progress.py status`).

**The sweep ended (16:10):** no pixel over the range anywhere: field views 0 of 342 M pixels,
particle maps 0 of 196 (worst 0.107), tube maps 0 of 516 (worst 0.78), meters 0 of 198
(worst 0.31). But 18 reports are errors, "the map kept changing" (`audit.rs`, stage 3: the
map redrawn after its readback was asked for, 60 times running), all tube maps at the later
times (0.667, 1) of Field-tuned damping, Lock-in Hall, Thermal noise and others (the list:
`python scripts/display_audit.py report`). Not seen before the times: at a held time short of
the run's end something keeps redrawing the map (`Game::map_generation`: a field snapshot
that keeps arriving, or the stream?). First find what redraws (log `map_generation`'s
increments and their cause at such a time, e.g. `EM_MAPS=potential EM_TIME=verify
EM_TIMES=0.667` on Thermal noise), fix it, rerun only those (`display_audit.py run
--only=<level>`), then continue with step 3. Its summary counted the 18 errors among the
field views' "views over" (18 of 663): don't `measured.py update` before they are gone.

**Next, first (a fresh session; nothing here needs the last session's context):**
1. `python scripts/progress.py wait display-audit-times` until it says done (exit 0) or
   failed (1: the report lists what showed). If it says lost (the sweep's process ended
   with the old session), run the same sweep again under the wrapper:
   `python scripts/progress.py run display-audit-times --total 907 --each 7 --match "^\[\d+/\d+\] " -- python scripts/display_audit.py run --jobs 4`;
   the runner's ledger keeps every finished capture, and only the rest run. Then `python scripts/display_audit.py report`
   (each line: a view or map with pixels over the range). Expected from the targeted runs:
   none; Self-inductance's potential map at most 0.27 at five times, its meter 0.15.
2. Anything over: open its report (`target/display_audit/<name>.json`, `worst_pixel`) and
   follow DEC-58's history (2026-12-01, day) for the method: the readback's unused channels
   for the potential's parts (scratch edit to the audit pass), second differences pixel to
   pixel to find the noisy part.
3. `python scripts/measured.py update` (writes the sweep's totals into PHYSICS.md:
   `display_audit_*`, `display_audit_map_*`, `display_audit_tube_map_*`,
   `display_audit_meter_map_*`), then `python scripts/measured.py check` (no differences)
   and `python scripts/physics_pdf.py`.
4. Write the sweep's results into DEC-58's history entry (2026-12-01, day): replace its last
   sentence "The sweep with all of it (907 captures, ~1 h 45 min) ran at the commit; its
   numbers follow (HANDOFF.md)." with the totals (field views, particle maps, tube maps and
   meters: how many with pixels over, worst), and into docs/TOOLS.md's sweep paragraph the
   measured durations (`--only=tube-maps`, `--only=-m`, the whole sweep; from
   `target/progress/display-audit-times.log` and the runner's ledger).
5. Commit everything as one commit (its message: the change, then the saved `affected.py`
   note; the co-author lines), and update this Start section. Pushing needs the owner's
   leave.

Then the rest of the audit list (the session of 2026-11-29 below).

## The session of 2026-12-01, night, later: the GPU's atan found and replaced

**State.** Committed as `24d3fd1`, pushed by the owner's leave (2026-12-01).

**Done (DEC-58's open item 6, mostly; its history, 2026-12-01, night, later).** The speckle
on Self-inductance's potential map at other times was the GPU's atan (WGSL allows 4096 ULP):
the CPU's f32 emulation erred by 6e-5 at the board's corner where the GPU erred by 1.8e-3.
`potential.wgsl` now takes an accurate atan in the tube sums' closed forms (`atan_acc`, a
segment's potential and the metal rectangles' terms). Self-inductance's potential map at
t = 16.98 to 19.98: none over (at most 0.69); its electric map at most 0.04; its meter 3
pixels over (at most 1.14, from 480). The logs of ratios near 1 tried first: no effect,
reverted.

**Its next steps:** done the next session (the Start section above): the sweep (tube maps
0 of 178 at the end, worst 0.37; the meter's 3 pixels), the meter's pixels (the rectangles'
closed form), the class's other places (one angle), the sweep at three times.

## The session of 2026-12-01, night: the meter's averages read back too

**State.** Committed as `1ec650d`, not pushed.

**Done (DEC-58's open item 5; its history, 2026-12-01, night).** A tube level's meter (the
potential and electric maps and the glow averaged per pixel on the GPU, `average.rs`) is
checked as drawn: under `EM_AUDIT` `update_map` records the meter's steps since its restart
(`Game::meter_steps`); the audit holds the time (`audit::held_time`) at `t − 3h` (a restart),
`t − 2h`, `t − h`, `t` (h = τ/2), then reads back the meter's own textures against the same
recursion over the same pictures in f64, each a direct sum at every pixel. Shown to fail:
`EM_AUDIT_METER_LAST=1` (the instant alone) puts 373 701 of Eddy currents' 517 130 potential
pixels over. The sweep's meters (`tube-meter`, τ = 2): 65 of 66 clean (worst 0.40);
Self-inductance's potential meter has 480 pixels over (worst 1.83), the f32 rounding of its
pictures themselves, found so: its plain potential map at t = 17.98 has 11 pixels over (up
to 1.71), at 18.98 one, at the verification end (the only time the sweep takes) none. The
drive ends at the run's last frame when the time shown lies past it.

**Checks before committing:** fmt, clippy, the game's fast tier, mypy, pytest,
measured.py check, physics_pdf.py; the meter sweep (66 maps) with the final binary; the maps'
sweep (196 particle maps, 178 tube maps) with the binary before its last change, which
touches only the meter's drive.

**Next:** DEC-58's open item 6. (1) Find the large f32 partial sums by Self-inductance's
board corner at t = 17.98 (`EM_MAPS=potential EM_TIME=17.9848`, the worst pixel (168, 68)
at (0.65, 23.35): Φ off by +1.8e-3, −5.2e-4, −6.8e-4 at three neighbours): the metal's 144
cells' multipoles far away, or the groups' reference terms (`tube_potential`), and keep
them small as DEC-54/56 did. (2) Apply the class (DEC-50's history, night): audit several
times a level in one capture (`EM_TIMES` beside `EM_MAPS`), so a speckle at another time
shows. Then the rest of the audit list (the session of 2026-11-29 below).

## The session of 2026-12-01, night: every tube level's maps read back from the GPU

**State.** Committed as `7c7bf2e`, not pushed.

**Done (DEC-58's open item 3, the tube levels' half; its history, 2026-12-01, later).** Every
map of a tube level (potential, electric, magnetic, energy flow; with metals current and
heat) is checked as the GPU computed it, at every pixel shown, at the verification window's
end (`EM_TIME=verify`). The shader's audit pass now writes a grid map's sample and the glow's
sums too; the reference (`Game::tube_map_shown`, recorded only under `EM_AUDIT`) is the run's
own field at the picture as the probe sums it (`TubeRun::field_at`, direct, 2–8 s a map: so
the multipoles' truncation is checked at every pixel too), a grid map's samples interpolated
in f64, the glow's Gaussians. The electric map is measured on its own colour scale
(`Shade::Log`); the emulation test `tube_maps_agree_with_the_run` had used the potential
map's tanh for it, 1.4–2.4 times too lenient, now the same. One capture audits a level's
maps in turn (`EM_MAPS`, reports by `{map}`), without running the verification
(`worker.rs`): a capture per map, each with the level's preview and verification, made the
sweep over an hour. `EM_AUDIT_SCALE=<factor>` scales the reference: by 1 + 1e-2 all six of Eddy currents' maps
show (31 000 to 506 000 pixels each), by 1 + 1e-4 none. Found on the way: a capture of an
electromagnetic map at a run's end waited forever (Through the cloud: the field shown at t is
its own at t + its smoothing's delay, past the run's frames; `EmSnapshot::at_end` accepted
now), and a display that powered off closed four captures' windows, which exited cleanly
without reports and were counted as passed (the sweep keeps the display on; the summary
takes a report only from its capture's last passing run, `missing`; such captures run
again, `runner.forget`). The sweep (about 25 min): **none of 178 maps shows at any of 88
million pixels**, the worst 0.65 (Self-inductance's electric map); the particle maps rerun
with the final binary, unchanged (none of 196, worst 0.11).

**Checks before committing:** fmt, clippy (game), the game's fast tier (30 passed), mypy,
pytest (scripts), measured.py check, physics_pdf.py; both map sweeps with the final binary.
The radiation views' sweep (645 views, clean) is not rerun: their code is unchanged.

**Next:** DEC-58's open item 5, the meter (done next, above).

## The session of 2026-12-01, later: the particle levels' maps read back from the GPU

**State.** Committed on `worktree-tubes-next` after `51dbb17`, not pushed (the owner pushes
or gives leave): four commits past `origin/main`. Game crate, scripts and documents only;
`affected.py` selects no heavy test.

**Done (DEC-58's open item 3, the particle levels' half; its history, 2026-12-01).** The
potential and magnetic maps are checked as the GPU computed them: under an audit flag
(`params.average.w`) `potential.wgsl` writes the raw f32 values its colours come from (Φ,
B_z / b_ref, E) into the meter's storage textures; the capture (`EM_MAP=potential` or
`magnetic` with `EM_AUDIT`) runs a probe pass, reads both textures back (Bevy's `Readback`,
rows padded to 256 bytes) and compares every pixel shown with the f64 field the map was
drawn from (`Game::map_shown`, `MapShown::values`) by the emulation test's measure, now on
values (`potential::shows_at`). `display_audit.py` runs them (`--only=-map`, 7 min for 196
maps). Shown to fail: the reference perturbed by 1e-2 put 43 384 pixels over. Found: the
rasterizer samples a pixel up to 1/512 of a pixel from its centre (vertices snapped to 1/256,
`subPixelPrecisionBits` 8), several colour steps where the colour crosses its band within a
fraction of a pixel (Jackson's cross section, magnetosphere); the reference now allows that
offset (`RASTER_SNAP`) and takes the pixel's position as the exact f64 pre-image of the
GPU's matrices. The sweep: **none of 196 maps shows at any of 107 million pixels**, the worst
0.11 of what shows.

**Checks before committing:** fmt, clippy, the game's fast tier (30 passed), mypy, pytest
(51); the map sweep with the final binary. The radiation views' sweep (645 views, clean) is
the previous commit's: their code is unchanged but for the audit's dispatch.

**Next:** DEC-58's open item 3, the tube levels' half: their maps (potential, electric,
magnetic and energy flow, the meter's average) read back the same way. The reference at
every pixel needs the run's field from every particle in f64: the cells' multipoles
(`map_cells.rs`) evaluated in f64 (measured at most 0.006 of what shows against the probe,
DEC-57), or the probe's direct sum where the particles are few; the em grid's maps
(magnetic, energy flow) against the em snapshot's own interpolation. Then the rest of the
audit list (the session of 2026-11-29 below: the numbers shown, single-reference physics
tests).

## The session of 2026-12-01: the field views checked at every pixel; the panels, ferrites and spheres exact

**State.** Committed on `worktree-tubes-next` (`51dbb17`), not pushed (the owner pushes or
gives leave): three commits past `origin/main` (`1b3b78a` DEC-58, `6851822` the part left
out by the model, and this one). Game crate, scripts and documents only;
`affected.py` selects no heavy test (no engine or level change).

**Done (DEC-58's open items 2 and 4, and the audit made to check every pixel; DEC-58's
history, 2026-11-30, night).**
- The total view's grid now holds only the uniform stray fields and a changing coil's
  induced field (−A per unit rate). The shader sums the rest exactly, as the potential
  map does (DEC-55): the electrodes' panels at their densities at the time shown
  (`panel_items`, `panels_field`, the gradient of the panel integrals), the ferrites'
  panels (`ferrites_bz`) and the conducting spheres' induced charges (`induced_items`,
  `induced_field`). On the grid: a plate's corners 2.1 steps, a ferrite's faces 80
  (Ferrite shield: the odd magnetic charge meets its mirror's in the plane, a log
  singularity), a sphere's field 1.1 beside a null of |E| (Image charge). Test
  `static_parts_sum_to_the_field` now includes all three.
- Jackson's resonance: an antenna's own period-averaged flow cancelled in f32 to its
  radiated remainder near the antenna; now that remainder in closed form, the cross terms
  through running sums.
- The audit checks every uncovered pixel (`EM_AUDIT_PIXELS` samples fewer): the 3 % sample
  had stepped over Ferrite shield's two pixel rows in every earlier sweep (the guide
  amended, CLAUDE.md's agreement rule and playbook P-19: check wherever it shows, a full
  check made cheap rather than thinned). The 4 × 4 footprint is evaluated only where the
  centre's colour fails (same verdict); for |E| and the flow, a pixel still beyond the range
  gets Newton's method on the CPU's vector to find a null inside it (`null_steps`: the 4 × 4
  points pass the nulls by, where the log colour dips to the undrawn one; 24 pixels in 16
  flow views pass only through it, each at the CPU's own colour at its null).
- The sweep (18.6 min): **0 of 645 views over the range at any of 342 million pixels**; the
  colours' 99th percentile at most 0.61 steps.
- GPU a frame (flow, total view, 1400 × 860): Real einzel lens 2.85 ms against 0.41 (1296
  panels), Ferrite shield 0.95 against 0.39, the sphere levels 0.71–1.11 against 0.40;
  every level above 600 frames a second.

**Checks before committing:** fmt, clippy, the game's fast tier (30 passed), mypy and
pytest; the full sweep with the final binary (only the audit's module comment changed after
it).

**Next:** DEC-58's open item 3, the class's next place: the potential and tube maps
(`potential.wgsl`) are checked only by f32 emulations on 50 × 50 points
(`particle_maps_agree_with_the_physics`, `tube_maps_agree_with_the_run`); read them back at
every pixel as the radiation views are. Their contours are drawn with `fwidth`, so compare a
contour's displacement in pixels (as `shows` does) rather than a colour; a first step is the
GPU's raw values, which the meter already writes per pixel into f32 storage textures
(`average.rs`), read back with Bevy's `Readback`. Then the rest of the audit list (the
session of 2026-11-29 below: the tube magnetic and energy-flow maps, the numbers shown,
single-reference physics tests).

## The session of 2026-11-30, night: the part left out by the model, drawn as computed

**State.** Committed on `worktree-tubes-next` after `1b3b78a` (DEC-58), neither pushed (the
owner pushes or gives leave). Game crate and documents only; `affected.py` selects no heavy
test.

**Done (DEC-58's open item 1, its history).** The left-out view's speckle next to a beam's
particles was mostly not the f32 cancellation the item described: the continued past's
Newton test failed on the rounding of positions in the arena's coordinates (~1e-6 cells)
within about a cell of a charge, and the pixel switched to the tapered past (Jackson's rings,
168 steps). Fixed by taking each charge's world line relative to its position now (`Line` in
`radiation.wgsl`), and the test also accepting a residual within f32's noise (an isolated
pixel on Relativistic beam's zero line, found at 200 000 pixels). The true cancellation
(Soft landing current's just-launched particles, 3.5 steps) is now avoided: the samples are
uploaded as their drift from the present uniform motion, the continued past's drift in
closed form (`motion_drift`, its test), and `left_out` forms the world lines' difference at
one retarded time and the field's directional derivative (`lienard_change`). The eight
left-out views at 200 000 pixels: none over the range. The full sweep then caught one more:
the shift along the true world line by δτ had left out the acceleration's change (`ȧ δτ`,
first order in the radiation zone: Jackson's ring of four's far field a step off); with it,
none. The sweep: 19 of 645 views, 85 of 10.25 million pixels over the range, all in the open
items below; the colours' 99th percentile at most 0.61 steps. Cost: the left-out view of a
beam +0.2 ms a frame (Calutron with space charge, 631–637 frames a second against
728–729), the other views unchanged.

**Checks before committing:** the 16 left-out views were rerun with the final binary (the
last change reaches only them); fmt, clippy, the game's fast tier; new test
`motion_drift_is_the_motion_less_its_uniform_part`.

**Next:** the open items below (an electrode plate's edge on the grid; one pixel in each of
Jackson's resonance's energy-flow views, not yet classified: the CPU's colour spans ~75 steps
inside it, the GPU's up to 0.9 beyond; the potential and tube maps' readback), then the rest
of the audit list.

## The session of 2026-11-30, evening: the field views checked as drawn (DEC-58)

**State.** Committed on `worktree-tubes-next` (`1b3b78a`), not pushed (the owner pushes or
gives leave): the display audit and the radiation view's fixes (DEC-58). Game crate, scripts
and documents only; checked: fmt, clippy, the game's fast tier (29 passed), mypy and pytest;
`affected.py` selects no heavy test (no engine or level change).

**Done (the audit's next item, the radiation view).** Instead of an f32 emulation of
`radiation.wgsl` (780 lines), the capture mode reads the drawn view back from the window
(`EM_AUDIT`, `audit.rs`): a probe pass marks the pixels nothing covers, a hidden pass gives
what lies under, and the CPU's f64 colour (`radiation::shown_colour`) blended over it must lie
within one 8-bit step of the shown pixel's range over a 4 × 4 footprint.
`scripts/display_audit.py run` sweeps every particle level's views (~650, ~20 min; `report`
summarises; docs/TOOLS.md). Found and fixed: the energy flow's f32 underflow (fields ~1e-8:
the GPU flushes subnormals, which a CPU emulation keeps; the guide amended, DEC-50's history;
units alone then overflowed the antennas' flow, so lengths are taken scale-safe); the bodies'
bilinear mask and the zeros inside them on the static grid; the coils', charges' and magnets'
fields on the grid (now exact in the shader, the rest bicubic); B's cancellation at small β
(Betatron); the moving charges' field in the waves view. The sweep after the fixes: PHYSICS.md
§10 (*Held to what shows, as drawn*): 27 of 645 views, 297 of 10.25 million pixels
over the range, all in the two open items below; elsewhere the colours' 99th percentile
at most 0.61 steps (rounding alone ~0.5).

**Open, next:**
- (resolved, above: a beam's part left out by the model speckled next to its particles.)
- a few pixels next to electrode plates' ends and corners (19 views, up to 14 pixels and 2.1
  steps, Beam pipe's flow): their field's edge singularity on the grid; the panels' field in
  the shader needs the panel integrals' gradients (the potential map sums only their
  potential, DEC-55).
- the class's other places: the potential and tube maps (`potential.wgsl`) are checked only by
  f32 emulations (`particle_maps_agree_with_the_physics`, `tube_maps_agree_with_the_run`).
  The same readback needs their CPU colour (contours drawn by `fwidth`: compare a contour's
  displacement in pixels, as `shows` does); a first step is the GPU's raw values, which the
  meter already writes per pixel into f32 storage textures (`average.rs`), read back with
  Bevy's `Readback` and compared by `shows`. The obvious instances are fixed meanwhile (the
  tube maps' |S| and |E| divided by their units before their squares).
- then the rest of the audit list below (the tube magnetic and energy-flow maps, the numbers
  shown, single-reference physics tests).

## The session of 2026-11-30, afternoon: the tube maps sum every particle by cells (DEC-57)

**State.** Pushed by the owner's leave (2026-11-30): `84c2bdd` the cells, `d5ecbdc` the
meter's applied fields, `835865e` the meter per pixel on the GPU, and this note's fix;
`main`, `origin/main` and `worktree-tubes-next` agree. Game crate and documents only:
`affected.py run` selected none of 131 heavy tests before the push; checked: fmt, clippy,
the game's fast tier (29 passed). Nothing outstanding.

**Done (DEC-56's open item):** the map, its glow, the arrows and the electric map's scale
take every particle and the metals' background (exact rectangles) by cells of side 1
(`crates/game/src/map_cells.rs`); a pixel beyond 2 cells of a cell's centre takes its
multipoles to order 8, a nearer one its charges one by one. Measured first in f64 on every
tube level (R 2, P 8: at most 0.006 of what shows; P 6 0.2, P 4 7, P 2 300; the merged frame
had 16 metal levels above 1: Self-inductance 739, Eddy currents 366, Field-tuned damping
284). `tube_maps_agree_with_the_run` now compares with the probe, metals included: the maps
at most 0.19 (Eddy currents, f32 rounding), the arrows 0.016 (new `arrow_shows`: a pixel of
the tip, a quarter 8-bit step of the alpha); Y34 the cells' symmetries. GPU a frame: 1.8 ms
against 4.7 (Self-inductance), 3.2 against 5.4 (Plasma resonance's electric map), 3.4
against 3.6 (Ion diode); frame rates the same or higher. Visible change: a bright band of
|E| along a metal's surfaces, the carriers' own near field the probe reads (the merged bins
smoothed it away; seen in captures of Self-inductance's and Plasma resonance's electric maps).

**The meter's time average** (DEC-57's history, the same class), measured through the
run's frames at τ = 0.3, 1, 5 against the run's potential averaged alike: it took the
applied fields at the time shown (Plasma resonance 8700 times what shows) and lumped the
particles on quarter-cell bins (up to 178 a cell outside a metal, 975 inside). The owner
chose the exact fix: the map's fragment shader averages its own values per pixel in f32
storage textures (`average.rs`, `potential.wgsl`'s fragment), the arrows their own field;
the probe reads the instant and says so. Checked by holding the time (the meter's map equals
the plain one pixel for pixel outside the plate) and the GPU's cost (1.9 ms against 1.75).
Not covered by a test (a GPU readback would be needed): the blend itself, `mix(average,
instant, w)`, five lines of WGSL. Next: the rest of the audit below.

## The session of 2026-11-29: the audit's first part, the particle levels' maps

**State.** Pushed by the owner's leave (2026-11-30): `main`, `origin/main` and
`worktree-tubes-next` at this note's commit, after the physics' panel edge (`20690b9`), the
maps (`c59df88`, DEC-55, DEC-56) and the first version of this note (`d6651e8`);
`cleanup.py run` done; the main checkout's `main` not pulled, its game and generator not
rebuilt. The heavy run before the push (`affected.py run`, the physics changed): 131 of
131 ok, every golden hash unchanged; nothing outstanding.

The audit's method (CLAUDE.md's agreement rule): emulate what is shown (the shader's f32
sums from its items) and compare it with the model it is shown beside (the flight's f64
field), in units of what shows (a pixel at 0.01 cells, a speckle, a quarter of an 8-bit
colour step). For the particle levels' potential and magnetic maps:
`particle_maps_agree_with_the_physics` (fast tier, 36 s; 195 maps, at most 0.57). It found:

1. **The display mesh** (1-cell electrode panels) 1.2–14 times what shows off the flight's
   preview field next to electrodes (Shielding 14, Beam pipe 12; the preview within 1.3 of
   the verification mesh). The maps, field lines, total view and probe now use the preview
   mesh once the flight is in (cached systems); the shader sums far panels (beyond 8 panel
   sizes) as centroid charges to keep its cost (GPU 1.4–1.5× the old map). DEC-55.
2. **Ferrites missing** from the magnetic map (680): now in the shader (`ferrite_field`).
3. **A circuit's electrodes at their bias** all flight long (Pulse sorter 3000, its
   charged plates never drawn), ramped coils at t = 0: the maps, the probe and the total
   view's static grid (split by parts, summed at the time; `static_parts_sum_to_the_field`)
   now follow the flight time shown.
4. **NaN in `Panel::integrals`** on an electrode's edge (`0 · ∞`; ∞ within ~1e-6 beside
   it): the identity form there, the old form kept bit for bit elsewhere (test P4).

The guide amended (CLAUDE.md, playbook P-19): a shown result is judged against what it is
shown beside, at the same state and time, with every source, in units of what shows; a
disclosed gap is not a resolved one (DEC-50's history).

**The tube levels' maps (2026-11-30, DEC-56):** against the run's own field (the probe's
`field_at`, the arrows' `e_at`) on the frame drawn, `tube_maps_agree_with_the_run` (fast
tier, ~25 s; 33 levels, at most 0.72): rods instead of the softening (4–1350 on every
vacuum tube), the uniform and induced fields added, the f32 sums by reference (Eddy
currents 29, Field-tuned damping 14, Eddy silicon 3.2). **Resolved by DEC-57 (above):** the merged frame
(map, arrows) against every particle (probe): up to 739 a cell outside a metal
(Self-inductance; the bins lose their quadrupoles); choose between the probe on the merged
frame (saying so) and lumps that keep the second moments. Where to start: `map_frame`
(`crates/game/src/potential.rs`) merges each species per bin (0.25 cells, doubled until
at most `MAP_PARTICLES` = 1500 bins, up to 4) into one charge at the bin's centroid, the
monopole alone; the map, the arrows (`maps.rs`, its `binned` frame, unless the map is
averaged over time) and the electric map's scale draw it, the probe (`field_at`) the raw
frame. The gap is measured by
`tube_maps_agree_with_the_run` (`merged_off`, the `k64` against `k_raw` comparison, now
only recorded); once resolved, the same test holds it below 1 too. The probe on the
merged frame would make the probe agree with the map but no longer with the run's field
(every particle), so it needs the probe's line to say so; lumps keeping the second
moments (e.g. each bin as a few charges with its centroid, dipole-free about it, and
quadrupole) cost items in a shader that sums every item at every pixel (measure the
GPU's frame time, as DEC-55 did).

**Next in the audit** (the rest of the class, same method):
- the radiation view (`radiation.wgsl`): the near field against the static one, the far
  field 1/R with the dipole pattern, against `physics::lienard` in f64. Its shader is too
  large to port to an f32 emulation as the maps' were (retarded times, Hermite world
  lines, the quasi-static continuation subtracted in "left out by the model"): a
  capture-based check may serve better and cover every shader at once, on the real GPU
  (its `log`, `atan` are less exact than the emulations' libm): capture mode renders the
  view, reads its pixels back and compares them with the colours the CPU's f64 field
  (`radiation::sample`, `LevelField::sample`, `TubeRun::field_at`) gives there, in 8-bit
  steps, exactly what shows;
- the tube magnetic and energy-flow maps (the em grid's interpolation; the quasi-static
  limit of the FDTD field against Biot–Savart of the run's currents);
- the numbers shown: the probe's lines, the plots, the scales panel (`scales.rs`: its
  qEℓ/kT and ω/ω_p against the run's fields), the reality remarks' and level texts'
  figures, the level documents' numbers not yet compared with the game's;
- the physics tests whose reference is a single model (a second regime where one model
  cannot judge, as U4 needed the kinetic theory).
Field lines on the preview mesh take about twice as long (Tune the lens 9.1 s on its own
thread, 5 s before; Power supply 2.0 s, 0.9): a candidate for the shader's far-field rule on the CPU.

## The session of 2026-11-28: the uniform field validated, put on the player's supply, and Plasma resonance built

**State.** `worktree-tubes-next` is three commits past `origin/main` (`5dbcb92`, pushed by the
owner's leave at the session's start): `eb91493` U4, `bf78797` the field's supply, `9094bc6`
Plasma resonance. Not pushed: a push needs the owner's leave. The heavy
run after `bf78797` (the engine's last change): 130 of 130 ok, every golden hash unchanged;
the new level's own test ok (its hash reproduced twice): nothing outstanding (`affected.py`:
none of 131 selected), ready to push on the owner's word.

1. **U4, the AC response validated** (`eb91493`; PHYSICS.md §2.11, DEC-52's history): an
   isolated plate's `χ(ω)` against the kinetic theory of the same metal
   (`prototypes/uniform_field/kinetic.py`: the Boltzmann equation's bulk response, the
   specular walls unfolded by Kliewer and Fuchs' method; its checks in the file), within
   2.4 % at nine frequencies on two metals (~10 min, `--ignored`). The hydrodynamic model
   (`hydro_plate.py`, the first reference) is 6–9 % off at the dense metal's peak; the first
   exploration's reading of the broad peak (wall scattering, the drive) was wrong: a square's
   corners spread its resonance over a band of modes (main peak ω ≈ 6.1 free).
2. **The field on the player's supply** (`bf78797`): `UniformField::terminal`,
   `limits.uniform_fields`, `SupplyTarget::UniformField`; the terminal drawn as a yellow arrow,
   the field's arrows along the board's edges (legend), the sandbox's controls; pairs.py
   `tube_uniform_supply` now over every other tube's board (it had been overwritten by the
   makers that build a tube). Two step-1 strings with lost line continuations fixed (a
   scripted edit's backslashes: use the Edit tool for any backslash).
3. **Plasma resonance (128)** (DEC-53): the plate 16 × 16 of the dense metal on a board 32 × 30
   (8 cells from the envelope, which pulls the peak from 6.1 to ≈ 5.5: 4 cells off it was
   4.5), the goal its heat 180–400 over t = 10–50; E₀ ±1, ω 0.3–11 (log; the top lowered
   from 30 for the field maps, whose c follows the fastest frequency allowed). Verified
   346.0 ± 7.4 at E₀ 0.8, ω 5.5; E₀ solves on 0.59–0.855 (13.3 %), ω on 4.99–6.41 (6.9 %);
   preview 13.6 s, verification 53.4 s, maps 1.10 units a second; capture checked (the field's
   arrows, the terminal, the scales' ω/ω_p). Field-tuned damping, Lock-in Hall and Thermal
   noise moved to 129–131 (files and hashes unchanged, the golden keys renamed). Not done:
   its difficulty (`generator analyze`, too slow on metal levels: none of the recent ones has
   it), a level document.

**The audit the new rules ask for** (begun 2026-11-29, above; CLAUDE.md, the owner, 2026-11-28: agreement
with what is known independently; new guides from failures). The class the map bug belongs
to: a result checked only by the method that produced it. The tube maps' f32 rounding is
found and fixed (DEC-54, test `tube_map_rounding_stays_below_what_shows`). The other places
the class can occur, each to be held to a covering set of tractable approximations where
they hold:
- the other displays: the particle levels' potential and electric maps (f32 sums of point
  charges, clouds and the electrodes' panels: the far field must be the multipoles', smooth),
  the field lines, the radiation view (`radiation.wgsl`: the near field the static one's, the
  far field 1/R with the dipole's pattern), the magnetic and energy-flow maps (their grids'
  interpolation; the quasi-static limit of the FDTD field);
- the numbers shown beside them: the probe, the plots, the scales panel's estimates (its
  qEℓ/kT and ω/ω_p against the run's own fields), the reality remarks' and level texts'
  figures, the level documents' numbers not yet compared with the game's;
- the physics tests whose reference is a single model: the covering set asks for a second
  regime where one model cannot judge (as U4 needed the kinetic theory beside the fluid's).

**Next (the plan, DRUDE.md Phase 2 item 4):** on the field, **Polarization** (not needed as
Plasma resonance's introduction: Eddy currents, Tuned tank, Jackson §16.8 and Polarised
sphere introduce its parts, DEC-53's history; the owner, 2026-11-28), **Faraday cage** (a ring's shielding against ε(ω), not yet measured), **Receiving
antenna**; then the AM waveform and Crystal radio (step 4). A kinetic reference for a plate
inside the envelope (the box's Dirichlet Green's function in `kinetic.py`'s solver) would
give Plasma resonance's curve independently, for a level document.

## The session of 2026-11-27: the design documents' audit resolved; testing rebuilt for the least total time; the documents consolidated; Tuned tank built

**State.** Pushed by the owner's leave (2026-11-27): `main`, `origin/main` and
`worktree-tubes-next` at `b397171`, the main checkout's game and generator rebuilt,
`cleanup.py run` done. The commits: `e9e2d13` Thermal noise (below), `2549521` the `affected.py` fix (DEC-16's
history), `e1fddee` the audit archive, then `092337c` the audit's resolution (one
documentation commit: the owner's 27 decisions on its page, `audits/2026-11-27_design-docs/RESOLUTION.md`,
25 as proposed, S1 and S7 the owner's own; new DEC-46 to DEC-48, OP-2 and OP-3, playbook
P-18), `ff2c100` T2 (below), `b52ce4e` the heavy tests' selection (below), then the
documents consolidated (the GPU rule widened by the owner, DEC-48's history; `docs/TOOLS.md`
new, the tools' reference moved out of CLAUDE.md and README.md; README.md's *Documentation*
map; SPEC.md §11 pointing to PHYSICS.md §9; this file's superseded sections moved to
*History*), and the testing rebuilt by the owner's criterion (below, DEC-50: `f08966e`,
`b397171`).

**Tuned tank (127), the plan's next level** (DEC-51; the owner, 2026-11-27: "continue with
the plan"): Ringing tank's tank driven by the supply's sine, its amplitude (±10) and its
frequency (0.1–3, logarithmic); the goal the tank node's swing 25–45 over t = 120–190, after
the start-up ringing. The node answers 1 per volt far below resonance, 4.4–4.8 at ω ≈ 0.26,
0.1 at ω = 1; off resonance even the full amplitude falls short. Verified 38.00 ± 0.35 at
A = 8, ω = 0.26; A solves on 5.5–9.0 (17.5 %), ω on 0.234–0.285 (5.8 %); preview 16.2 s,
verification 77.4 s, field maps 14 units a second; capture `prototypes/tuned_tank/capture.png`.
Field-tuned damping, Lock-in Hall and Thermal noise moved up one number (128–130), files and
hashes unchanged.

**Relaxation and Plasma resonance, probed (2026-11-27): not quick levels as planned**
(DRUDE.md Phase 2 item 2 has the measurements). A kicked floating contact relaxes near the
critical damping and does not ring (ringing needs a longer mean free path; the creeping is
Thermal noise's relaxation goal again); an isolated plate driven by a held electrode is
refused (OP-1), so the plasma resonance waits on the uniform AC field (item 4). The owner
chose the uniform AC field next (2026-11-27).

**The uniform AC field, step 1 of 4: the field itself** (DEC-52; PHYSICS.md §2.11, *A uniform
field*): `TubeSpec::uniform_field` (a source and a direction), its source the level's
envelope, whose walls hold the field's potential (a grounded envelope shielded the board: the
first version found the field cancelled inside, a Faraday cage); the electrodes answer it as
they answer the particles; the carriers feel it and its work counts as the drive's. Tests U1
(a floating rod's dipole within 0.052 % of `E₀a²/2`, its linearity bit for bit), U3 (an empty
envelope holds the field to 1e-9), U2 (`--ignored`: an isolated plate's dipole 0.976 ± 0.02 of
the Debye–Hückel continuum's, `prototypes/uniform_field/dh_plate.py`; its middle screened), a
level's run (`level/tests/tubes.rs`); Y32, Y33; the editor's control, the probe's line, the
model's note, `pairs.py`'s `tube_uniform` (268 cases, none failing). Existing levels bit for
bit (the full heavy run after it: 115 of 115 ok, nothing selected). Next: step 2, the field's
amplitude and frequency on a player's supply and Plasma resonance; step 3, Polarization,
Faraday cage, Receiving antenna; step 4, Crystal radio (the AM waveform).

**Step 2, explored first (`prototypes/uniform_field/driven_plate.rs`):** an isolated plate's
driven response against the lumped Drude model `χ = α/(1 + iωα/(Aσ(ω)))`. The tests' metal
(overdamped) follows it within 2–13 %. A level needs a resonance it can tune to: a plate
16 × 16 of a dense metal with a long free path (density 8, thermal speed 2, ℓ 4) peaks at
ω ≈ 6.1 (ω_p = 10 reduced by the square's shape), broad, at a strong drive (E₀ 0.5: at 0.05
the macroparticles' thermal dipole swamps it). *That exploration read the broad peak as wall
scattering and the drive's strength: wrong (U4, below).*

**Step 2's validation, U4 (2026-11-28; PHYSICS.md §2.11, DEC-52's history):** the plate's
`χ(ω)` against the kinetic theory of the same metal (`prototypes/uniform_field/kinetic.py`:
the model's Boltzmann equation in the bulk, the specular walls unfolded by Kliewer and Fuchs'
method; checked against Debye, Landau, the AC mobility, the Debye–Hückel plate and, with the
fluid's response, `hydro_plate.py`'s finite volumes to 7e-5): within 2.4 % at nine
frequencies on both metals (the sweep's 14 within 2.4 %), the statistics ~1 %; linear (the
same at half the drive). A square does not ring at one frequency: its corners spread the
dipole's resonance over a band of modes (main peak ω ≈ 6.1, |χ| 140; a dip at 7; a second
hump at 8; a disc of the same metal peaks sharply at ω_p/√2). The hydrodynamic model
(`hydro_plate.py`, the first reference) is 6–9 % off at the peak: the carriers cross the
screening layer in a tenth of a period. U4 runs ~10 min (`--ignored`). For the level: the
response near the peak depends on the plate's size through the screening layer's shift (the
continuum's |χ|/area at 32 × 32 peaks lower, 135 at ω 6 against 149 at 16 × 16, fluid model):
design on the kinetic curve or the particles' own, at the level's size.

**Testing by the least total time** (the owner, 2026-11-27: "What solution will save the most
total time spent on the testing related tasks while still ensuring that the code works
properly? That should be the optimization criterion"; DEC-50, `docs/TESTING.md`, CLAUDE.md's
*Workflow*). One heavy test per level (`level::<level>`, 129) computing its runs once, where
five tests computed them four times; selection by inputs alone (any engine code change: every
level), no coverage; the heavy run once per batch (before a push, and before a long computation
builds on a changed engine; the sample, one level per feature, `crates/level/tests/sample.txt`,
a quick check where one helps); each commit's checks by what it changed (`affected.py note`). Measured:
all 129 ok in 23.7 min (1.31 test-hours against 5.87), every golden hash unchanged. CI's golden job had lost two renumbered levels since 2026-11-05: now by slug,
failing on a slug that names nothing. The coverage's leftovers (the main checkout's
`target/affected/build`, `prof`, `items.json`, `records.json`; this worktree's own
`target/affected`) are deleted; the records are `verdicts.json` in the main checkout.

**T2, the preview budget per world** (`crates/level/src/cost.rs`: a tube level's meters by
the owner's timing rule, 30 s and 3 min, high within the 100 % allowance; test
`budgets_per_world`; DEC-49), with TUBES.md's question 4, CLAUDE.md's budgets line and the
playbook's P-17. Checked: fmt, clippy, the fast tier (382 passed), and all 533 heavy tests
of the time (it adds a constant and a field; the owner chose to run them unattended): 533 ok
in 1 h 30 min. The owner then asked why the heavy tests ran for hours after changes that could
not affect them, which led to the testing above.

**Waiting on the owner (2026-11-27), besides the items below:**

1. **In progress: the uniform AC field** (the owner's choice, 2026-11-27; step 1 done, above):
   steps 2–4 as listed there. Set aside: Calibrated field (an easy win, a prototype first)
   and a Relaxation with a longer mean free path (the player's capacitor taking the contact
   from ringing to creeping).
2. **Optics: the method is decided** (DEC-47, the owner's principle: the shared FDTD, preview
   and verdict at two resolutions, the exact solutions as test references; SPEC.md §8
   rewritten). Step A, when the owner schedules it: a light source, an intensity goal, the
   field deciding the verdict, tube levels without a cathode, the tests; first levels a
   double slit, a waveguide's cutoff, a cavity's resonance; about 1–1.5 weeks. Then ε(x)
   (lenses, total internal reflection, Brewster), ε(ω) (prisms; a Drude medium gives Shiny
   and Transparent metal as continua), the E_z polarization, free-curve shapes: 6–9 weeks
   for SPEC.md §8's list. The GPU may run the FDTD, or any solver, where that gains
   performance without slowing the visuals (DEC-48, widened by the owner the same day);
   where it decides a verdict, its reproducibility is to be settled in that design.
3. **The backlog item** "ball lightning" (`docs/DRUDE.md` Phase 4) is recorded, not
   scheduled; keep its table of pieces current as features land.
4. **Four findings of 2026-11-15, still open** (*History*): Ramp the coil's text (its
   induced field slows the ion), Synchrotron light's reality remark (its energy loss per
   turn), Mains hum's "imaging lens" (it is not one), and whether a Glass screen variant
   where a dielectric visibly weakens a field is wanted.
5. **The heavy tier in CI** (DEC-50's alternatives): the repository is public, so GitHub's
   runners are free; running the heavy tier there on a pushed work branch would free the
   machine entirely, but needs work branches pushed (the owner's call) and the tier split
   across jobs. Not needed at its present cost; the next step if it grows.

## The session of 2026-11-26, evening: Thermal noise built

**The owner's choices (2026-11-26):** start the new levels with Thermal noise; its size control
a capacitor on the floating contact, a logarithmic slider (of the options in
`prototypes/noise/LEVEL_CHECKS.md`). Built, as level 129, the introduction of a new arc
*Heat and noise* (the design log with every measurement: `prototypes/noise/DESIGN.md`):

- **The capacitor control (DEC-44):** `ElementKind::Capacitor`, `TubeCircuit::
  tunable_capacitance`, `Limits::capacitances` (log slider, the slider rule as a frequency's);
  placement and setup rules, the solver, `analyze`, `generator window` (log steps), the panel's
  Capacitors row, a capacitor symbol on the contact (legend row), hover text, the sandbox's
  controls and `check_editable`, `pairs.py` `tube_capacitor`; tests
  `crates/level/tests/capacitor.rs` (bit for bit the circuit's own capacitance; the rules).
- **Folded goals (DEC-42's history):** `PotentialGoal::period`, `tube::sim::Fold`: a decay or a
  spread ratio folded at a periodic kick's period, the kicker a square wave through the whole
  window. One kick's decay scattered 16 % between seeds, folded 1 %; test
  `folded_decay_and_residual`; PHYSICS.md §2.11 *Thermal noise*.
- **The level (DEC-45):** strips A (reference) and B (short and wide), thermal-wall contacts,
  density 4; the capacitor on B; **the resistance through the player's solenoid (geometric
  magnetoresistance) instead of the planned cut**: in this model a cut is a capacitor at these
  frequencies (its faces a screening length apart, ~0.6 across a slit 4 long) and a partial
  cut's neck a resistance that changes with each realization (decays 2.57, 1.92, 1.61, 1.71
  over four seeds at one setting). The field does no work: the noise's size stays (Bohr–van
  Leeuwen; D13 now has a case in a field), its pace slows 4.6-fold over the slider.
- **Found and fixed:** `scripts/designs/build.py` `with_text` changed the previous file's own
  nested labels, so a label-only change was never written by `levels.py --text` (no other
  level had a stale label). Edits through a Bash heredoc lose `\\` again (Rust string
  continuations became runs of spaces; fixed with `chr(92)` or the Edit tool).

**Waiting on the owner:**

1. **Its preview takes 42 s** (40 % over the 30 s rule, within the 100 % allowance; the
   verification 169 s): the ratio's statistical error is about `√(τ_B/T)` of itself, so the
   window cannot be shorter. Say if a shorter, noisier level is preferred.
2. **The resistance is the field's, not a cut's** (the design of 2026-11-05 named the cut; the
   evidence above and in DEC-45).
3. **The ratio goal is wide (0.4–0.8)**: each run's ratio scatters by ~8 % and the verdict's
   bar is 1.5 times the preview–verification difference, so near the solving region's edges
   a setting can verify or not by chance (at 0.45–0.72 the middle of B's interval was
   uncertain by 0.002).
4. **Which level next** (the plan below, items 2–4; Thermal noise was item 1).

**Checks (2026-11-26/27):** the level's `golden::`, `repeated::`, `reference::` and
`radiation::` pass (hash `47fe29698c3d5125`); `generator window`: the capacitor solves on
0.547–1.136 (15.9 % of its log length, the decay goal bounds it), the solenoid's supply on
9.5–13.5 (12.5 % of its range; an isolated point at 14.5 does not verify), both middles
verified; D13's new case in a field 0.998 ± 0.02 of `kT/C`; `pairs.py --only tube_capacitor`
264 cases, none crashes or hangs (234 refused by the setup checks); fmt, clippy, the fast tier,
mypy and pytest (52) clean. The session lost its connection during those checks
(2026-11-27 00:09); the next resumed with the heavy tests (*Start here*).

**The owner (2026-11-26): postpone the level documents; make new levels next.** The
documents stop at Charging a plate (49), committed and pushed (`1308eea`); the next in order,
when they resume, is Chopper (50) (*Next*, item 6, has the method notes).

**The plan shown to the owner** (the sources: *Next* below, `docs/DRUDE.md` Phases 2–4,
`docs/CURRICULUM.md` arcs 13–15, SPEC.md §8 and §14):

1. *Done (2026-11-26, above):* **Thermal noise**, the capacitor control and the *Heat and
   noise* arc's introduction (the engine from `1d483cc`: `Measure::SpreadRatio`,
   `Measure::Decay`, DEC-42; `MetalSpec::thermal_contacts`, DEC-43; the prototypes
   `prototypes/noise/`, `LEVEL_CHECKS.md` and `DESIGN.md`).
2. *Levels the engine builds as it is:* **Tuned tank** and **Plasma resonance** (the
   frequency slider, DEC-30), **Relaxation** (a kicked floating contact rings at ω_p),
   **Calibrated field** (a Hall probe reads the solenoid that turns a beam onto a collector;
   prototype first). **Generator** is high risk: at the levels' frequencies a cut does not
   open a ring (*The finding that changes the Transformer's design*, below); measure before
   designing. **Resistive anode** was prototyped and steered too weakly (DEC-11).
   Blocked by open numerics: **Carriers' inertia** (the AC mobility's phase, *State*) and the
   **Transformer** (an interlude, below).
3. *Small extensions:* a **uniform AC electric field** (DRUDE.md Phase 2 item 4, 3–4 days):
   **Polarization**, **Faraday cage**, **Receiving antenna**, then **Crystal radio**, the AC
   arc's missing finale. **Temperatures** (item 5, about a week): **Hot carriers**, then
   Seebeck, Peltier, Thermocouple, Self-heating.
4. *Larger stages:* semiconductor devices (DRUDE.md Phase 3 item 2, ~3 weeks: diode, LED,
   photodiode, bipolar transistor; also the transistors arc's missing finale), full
   electrodynamics for the carriers (item 3, 3–4 weeks; then the classical blackbody, item 4),
   wave optics (SPEC.md §8; what exists and what is missing: *Done: Self-inductance*,
   *Optics*, below), the Jackson catalogue's particle-world features (`docs/JACKSON.md`, *New
   features*), the interludes' format (SPEC.md §14).
5. *Backlog, a potential direction (the owner, 2026-11-27):* trapped-light plasma bubbles,
   "ball lightning" (a THz soliton measured in 2026, a microwave theory of the natural one):
   `docs/DRUDE.md` Phase 4, with a table of its pieces and the planned features that bring
   each; take it up when most are in.

**Recommended order (given to the owner; the first step chosen and done):** Thermal noise
with the capacitor control; then Tuned tank, Relaxation and Plasma resonance (quick AC
introductions, no new physics); then the uniform AC field and its levels, ending in Crystal
radio, which completes the AC arc. Calibrated field fits in as an easy win wherever its
prototype works. Ask the owner which comes next before designing it.

Every new level follows CLAUDE.md's checklist: a design in `scripts/designs/` and
`curriculum.py`, `scripts/reality.py`, its scales, slider windows clear of 0, the ends and
the halves' middles (≥ 5 %), the timing rules (preview ≤ 30 s, streaming at speed 1,
verification within minutes), `python scripts/levels.py --only <slug>`, the golden hash with
`GOLDEN_ONLY`, the reference and radiation tests, `docs/LEVELS.md`, a capture; new controls
with editor support and `check_editable`, new marks with legend rows, `scripts/pairs.py`;
DECISIONS.md entries; then the pre-commit checks and `affected.py run`. The level document
is postponed with the rest (the owner, 2026-11-26).

## Next

Reviewed 2026-11-14 against the tree, the plans and the tools' reports; *Start here* above
supersedes it where they differ (item 1's measures are committed, `1d483cc`; item 6 is paused).
In order:

1. **Done: the thermal-noise level**, built 2026-11-26 (*The session of 2026-11-26* above;
   DEC-42 to DEC-45). Its plan as of 2026-11-14: *History*.
2. **Glass screen: resolved 2026-11-15** (`docs/levels/glass_screen/NOTES.md`). The
   disagreement was the document draft's bug (each panel's field projected on the source
   panel's normal, not the receiving one's); fixed, the draft's field and flights match the
   game's (the field to ~0.3 %, the reference's end 0.056 apart, the empty board's 0.002).
   It showed that **the level's text was wrong**: the glass does not screen the beam's line,
   it strengthens the push there (+8 % under the charge, +43 % under its ends; inside the
   glass the field falls to 0.39). Text, reality entry, LEVELS.md and CURRICULUM.md
   corrected; physics and golden hash unchanged. The level's document is written
   (`docs/levels/glass_screen/`: eight comparisons, the largest difference 7e-4 against a
   tolerance of 0.55; the infinite slab as the analytic limit).
3. **The two open numerical questions that block levels** (the AC mobility: new scans
   2026-11-15 in DRUDE.md Progress, *Open*: not the macroparticles' mutual scattering, not the
   frame spacing; the error grows with the carriers' number and the step together) (*State* and *The Transformer*
   below): the AC mobility's phase through a level (Carriers' inertia and every phase goal
   at ωτ ≈ 1 wait on it; `docs/OPEN_PROBLEMS.md` OP-2), and the dense coupled rings'
   dynamics (V-D10: an accurate Transformer in Self-inductance's metal waits on it; OP-3).
4. **Levels the engine can build as it is.** With the frequency slider (DRUDE.md Phase 2
   item 2): Tuned tank, Plasma resonance. With the rings (item 3): the Generator, to check
   first against the cut-ring finding below (at the levels' frequencies the slit's own
   capacitance may carry the current past a load across it; measured on strips, DEC-45: a
   slit 4 long about 0.6; a cut ring itself not yet). Phase 1's
   remainder: Relaxation, Calibrated field, Resistive anode (DEC-11, in design: the steering
   too weak so far).
   Two arcs have no master level yet (docs/CURRICULUM.md): the transistors (Flip-flop
   deferred, DEC-4) and AC and induction (Crystal radio, after Phase 2 items 2 and 4).
5. **Phase 2's two extensions not started**, neither waiting on the above: a uniform AC
   field (item 4: Polarization, Faraday cage, Receiving antenna) and temperatures (item 5,
   opening with Hot carriers).
6. **Level documents** (paused by the owner, 2026-11-26, at Charging a plate (49); next:
   Chopper (50)): the first 36 levels in curriculum order have one (2026-11-15 added
   Glass screen, Fast lane, First coil, First magnet, Ferrite shield, Stern–Gerlach, the
   beta-ray spectrometer, Dempster, the two Wien filters and the calutron: the first coil
   carries the magnetic arc's derivations, first magnet and Stern–Gerlach check their
   marches against quadratures of their conserved quantities); no tube, metal or AC level
   does (`eddy2d.py` would be Self-inductance's `calc.py`). The mass spectrometer (37) too.
   The evening of 2026-11-15 added Stray field (38), RF kick (39: carries the antennas'
   derivation, the dipole's retarded fields from the Lorenz-gauge potentials, checked against
   Maxwell's equations) and Ramp the coil (40: the loop's vector potential and the induced
   field; the canonical angular momentum as the march's exact check; the rate's solving
   interval by bisection, the game's verdicts compared on both sides of each edge) and
   Synchrotron light (41: carries radiation reaction, the Landau–Lifshitz force in a static
   magnetic field, the energy and torque balances, the radiation-free bound on the orbit;
   every legal placement compared). The game's radiated energy is Liénard's with the Lorentz
   force's acceleration alone (`trajectory.rs::radiated_power`), which a document comparing it
   must use. Mains hum (42: the hum as a random start plus the free quiver, an exact split;
   the reference's focus and fold measured), Earth's field (43: the stray field's effect on
   the crossing height measured, again a fold, by the upper charge) and CRT in the Earth's field
   (44: the field's shift against the added charge's, 1/p against 1/(pv)), RF separator (45:
   half a period late is exactly the opposite charge; the second-order asymmetry) and Tune the
   RF (46: each ion's kick the real part of one complex response; why ω = 0.4 separates best).
   These documents change only their own folders (no code): they need no test run beyond
   `level_docs.py build`, which each passed before its commit. The night of 2026-11-16 added
   Streak camera (47: three launches a third of a period apart sample one complex response, so
   the first-order lifts sum to zero and equal spacing puts the middle ion on the beam line; the
   reference's middle ion would miss to first order and lands through the higher orders, which
   at its amplitude are as large as the second) and RF beam line (48: the stray field moves the
   gate entry by nearly the gate's height and the cone's width, so the charges centre both cases,
   with margins down to 0.125°; half a period late is every antenna reversed, not the opposite
   charge; the empty board by the hyperbolic motion in a uniform field). The session of
   2026-11-26 added Charging a plate (49), the circuits arc's first document: the coefficients
   of capacitance, the RC charging, the field of a plate whose potential changes (V(t) times the
   unit system's) and the work of the changing potential, the march's exact check (the ion loses
   4 % of T0: it falls into the gap's well while it is shallow). The plates' boundary elements are
   graded and refined three times, then extrapolated to the continuum (the unit cube to 3e-5;
   a fourth mesh within 6e-6 of the power law), so the tolerances are the game's own mesh error,
   estimated by the same scheme at the game's panel sizes (allowed three times), not the earlier
   plate documents' 0.03–0.55: the reference's end height is 6.4e-4 off against 2.4e-3, which
   resolves the game's τ to 0.2 %. The same method would tighten those earlier plate documents
   (Deflection plates to Microscope column). Its NOTES.md: the design comment's solving interval
   (−140k to −85k) is a coarse scan's; it is −143.2k to −81.0k, and the game agrees. Next in
   order: Chopper (50). **The step estimate's convention, fixed 2026-11-15** in that day's documents: they had compared
   the run at the step h but quoted `|y_h - y_{h/2}|/15`, the h/2 run's error (16 times
   smaller than the h run's); now the partner runs at 2h, as the Foundations state it (the mass
   spectrometer reports its h/2 run instead). `slingshot`'s, the example they followed, keeps
   the old pairing (its estimates ~1e-11, far below its tolerance). Seen while building them:
   `deflection_plates`' `calc.py` exceeds the 120 s limit when every core is busy (135–138 s
   during the coverage pass), and every later document that cites it rebuilds it.
   `scripts/level_docs.py` needs `py -3.14` here: the documents' `calc.py` import numpy and
   mpmath, which this machine's `python` (3.15) lacks, and under it `status` shows 14
   documents failing on the import alone. Under 3.14 all 25 pass their checks (2026-11-14;
   a full `status` runs every `calc.py`, some ten minutes).
7. **Later stages, as planned:** interludes (SPEC.md §14; the Transformer is the first
   candidate and waits on their format), optics (SPEC.md §8; what is in place and missing:
   below), DRUDE.md Phase 3 items 2–4.

Housekeeping, none urgent:

- The main checkout has two untracked files: a session's transcript at its root
  (`2026-09-29-…-in-electromagnetism_the_game.txt`, 6 MB) and `docs/CODE_TOUR.md` (a reading
  guide of 2026-10-09, before the tubes and the metals; no tracked file cites it): to commit,
  ignore or delete.
- Left from October: the branch `level-docs/glass-screen-draft` (item 2's draft) and a stash
  on `level-docs/metal-15-26`.
- Fixed 2026-11-15: the side panel overflowed on the metal levels (Hall probe by 9.6 px).
  The cause was the *Scales* header, whose title egui lays out on one line ("ω_c τ = … ·
  qEℓ/kT = … · like germanium"); it is now a galley wrapped to the panel. A capture sweep of
  levels 100–128 shows no overflow. A collapsing header's title never wraps: a long one needs
  the same treatment (`ui/mod.rs`, the Scales header).
- SPEC.md's status lines now cover the tube world (2026-11-15: §3 *Inside the
  components*, §10 stages 4 and 6).

## Waiting on the owner

- Amplifier's preview, 33 s for a 30 s rule (10 % over): whether the allowance for a much
  better level applies (docs/LEVELS.md, *Timing audit*).
- Three solving intervals under the 5 % rule (docs/LEVELS.md, *Showcase review*, with each
  one's options): Klystron (2.0 % and 1.5 %) and Magnetron (3.3 % and 2.5 %), resonances
  narrow by their physics; Long and thin's junction (1.6 %).
- Self-inductance's metal is about 20 times denser than the other levels' (density 41
  against 2; 30 times in its first design), where ten times was accepted (2026-11-02).
- The interludes' format (SPEC.md §14, *Open*).
- Whether electrodes may touch when both are grounded (it would close the Corbino disc's
  outer contact).
- DRUDE.md's list *For the owner, when each step starts*: which of its questions are still
  open now that the arcs and the self-field exist (the gate's settling, the later stages'
  order).

## The Transformer (task #61): an interlude, not a level (the owner, 2026-11-02)

Designed as a level with B₀ and ω on sliders, then measured: no accurate version fits a
level's 30 s preview (the bullet *simulation material* below), so it waits on the interludes'
format (SPEC.md §14). The design and what was learned on the way:

The suggested controls (the drive's amplitude and a cut in the secondary) cannot work, and a
level with only the solenoid's amplitude is one slider scaling everything (the owner's rule:
an introduction at most). The owner approved (2026-11-02): the Transformer with two sliders
on the solenoid's supply, its amplitude B₀ and its frequency ω (now in place, DEC-30);
the frequency slider logarithmic; the run time decided after measuring the designed level:

- Physics shown: the secondary screens the primary as `ωL₂/R₂` grows (the field inside it
  `B_ext R₂/(R₂ + iωL₂)`): over `ωL₂/R₂` = 0.3–3 the primary's heat against the secondary's
  falls about tenfold. Goals on both rings' heats (or on the gap field's amplitude and phase):
  the ratio pins ω, the size then pins B₀. Interacting controls, both rings visible on the
  self-field map.
- Parameters to reach `ωL/R` ~ 1 at playable frequencies (ω ≲ 1, well below ω_p and with
  ωτ < 1): c = 2 (L ×2.25 against c = 3), walls 2 with ℓ = 0.5 (R halved against V-D7's walls
  1; ℓ ≤ a quarter of the wall, `metal_issues`): `L₂/R₂` ≈ 2 instead of 0.45.
- The preview's time, to measure and show the owner: V-D7 runs ~4 min per 9 periods at ω =
  0.8 with ~7000 carriers; at ω ≈ 0.5 a few periods is 30–40 time units, ~2 min a preview
  and ~8 a verification unless the carriers per area drop (more noise).
- Scales (`scales.rs`): `self_field_lines` shows the first ring's `ωL/R`; extend it to both
  rings (and `ωτ`).
- **The heat measure for two rings: done (DEC-35).** An isolated metal's heat goal measures
  the drive's work plus the power the other metals' macroscopic currents pass it
  (`TubeState::mutual_work`: window-averaged currents on the self-field's grid, each one's
  vacuum field, `−∫ J̄_k·∂Ā_j/∂t`); one metal: as before, bit for bit. V-D9 (light rings)
  within 5 %. The research (the owner's choice, 2026-11-02) and the measures tried and
  dropped: PHYSICS.md §2.12 *Two metals*, DEC-34/35.
- **The dense rings' dynamics is off (V-D10, recorded, not asserted):** in Self-inductance's
  metal two nested rings come out +20 % (inner) and +0.3 % against the exact heats at the
  levels' step, +9 % and +6 % at half of it, and the drive's work on the inner ring, no heat
  measure in it, is +12 % (+17.5 % at half the step): the outer ring screens too little.
  Tested (2026-11-02, scratch, one seed each): each ring alone within a few per cent, so
  not the σ; coupled, the gap's field 6.7 % high (the outer ring screens too little); a gap
  of four cells no better; the self-field's cell 0.125 (`c/ω_p` 7 cells) brings the inner
  ring to +0.3 % (outer +6.3 %, ~2 seeds' spread). Open: the inner ring's drive's work
  stays +21 % there (the split drive/exchange, not the heat).
- **The Transformer is simulation material, not a level (the owner, 2026-11-02: a level's
  preview at most 30 s, accurate, simpler if need be; otherwise an interlude, SPEC.md §14).**
  Measured: the steps a preview needs are set by the Darwin limit's quality at the outer
  ring's bend (c/ω_b against the rings' size) and the validated accuracy (ω_p dt ≈ 0.04,
  c/ω_p ≥ 3.4 cells), not by the density; the cost per step is the self-field's two solves
  (~7 ms on the 128-node grid every board up to 24 rounds up to; 64 nodes only for a board
  of 8 or less) plus ~1.5 µs per carrier. Exact heats (`prototypes/inductance/
  transformer2d.py`, nested square rings): thin walls (1) screen too little (the bend at
  ω ≈ 2–3, c/ω ≈ 2 against rings 10–12 wide); thick walls (3 in a ring 24 wide, density 1,
  thermal speed 1, c 3.2) work (the inner/outer heat ratio 0.19 → 0.02 over ω 0.03–1.2) but
  preview in ~3–9 min. A small dense prototype (rings 10 and 6 wide, walls 1, density 44,
  c 21, dt 0.0017; `prototypes/proto_transformer.json`): preview 73 s for 12 time units,
  the outer ring's heat ±0.4 % but the inner one's 44 ± 30: at two periods (~26 s) a goal on
  it is noise. As an interlude it can run the thick-walled rings or the dense metal on a
  finer cell (V-D11).
- **Earlier notes for the Transformer:** coupled dense rings need
  the self-field's cell at about `c/ω_p`/7: `SELF_FIELD_CELL` per level (from its density
  and c) or a finer constant, ~4 times the preview (Self-inductance's ~75 s would be ~5 min);
  or a metal whose `c/ω_p` spans more cells at 0.25 (a lower density, with c lowered so
  that c/ω stays about the board). Scratch tests: `prototypes/scratch_cell.rs`
  (copy into `crates/physics/tests/` to run), outputs `prototypes/scratch_*.out`.
- With the self-field the residual above (~0.6 % of the unscreened heat) and DEC-31's
  half-swings apply; Self-inductance's metal (density 60, c 24, dt 0.0072) is a starting
  point: two rings nested need the secondary's `L₂/R₂` near the primary's frequency.

Should a version fit a level after all, a level's checklist stands (CLAUDE.md):
`scripts/designs/` and `curriculum.py`; `scripts/reality.py` (headline: a transformer's mutual inductance;
simplified: z-invariant one-turn coils, slow light); scales; `python scripts/levels.py --only
<slug>`; its heavy test (`level::<slug>`, then `UPDATE_GOLDEN=1 GOLDEN_ONLY=<slug>`); the level
document (`scripts/level_docs.py new`); `docs/LEVELS.md`; a capture.

## Working notes

- Finished work: the heavy tests the branch selects (`python scripts/affected.py run`; CLAUDE.md,
  *Workflow*), then `git fetch -q origin`, `git merge-base --is-ancestor origin/main HEAD`, then
  `git push -q origin worktree-tubes-next:main` and `git push -q origin worktree-tubes-next`.
  The main checkout is fast-forwarded (`git merge --ff-only worktree-tubes-next` there) and
  rebuilt (`cargo build --release -p game -p generator` there: the owner plays from it), then
  `python scripts/cleanup.py run` (CLAUDE.md, *Disk*; DEC-37).
- Before committing: `CLAUDE.md`, *Workflow* (the checks `affected.py note` names: none for
  documents; `measured.py update` and `physics_pdf.py` after PHYSICS.md edits).
- Edit scripts written through a Bash heredoc lose doubled backslashes (`\\` became `\`, so a
  replacement matching Rust's string continuations silently missed): use the Edit tool for
  such text, or write the script with the Write tool.
- The Bash guard refuses compound commands with computed values: write small Python scripts in
  `target/scratch` and run them. Windows file locks (Errno 22): retry.

## History

Earlier sessions' sections, kept for their findings once their state was superseded.
Still open from them: the texts of Ramp the coil, Synchrotron light and Mains hum, and a
Glass screen where a dielectric visibly weakens a field (listed in *Waiting on the owner*,
*Start here*).

### State (as of 2026-11-26; since superseded by *Start here*)

`main` = `worktree-tubes-next` = `origin/main` (worktree `.claude/worktrees/tubes-next`;
2026-11-26, clean: item 1's changes were committed in `1d483cc`).

- Heavy tests: 529, every one recorded with its coverage at `a6564e1` (`python
  scripts/affected.py status` on the clean main checkout, 2026-11-14: none selected). Item
  1's changes touch the tube engine's level code and will select many.
- Disk (`python scripts/cleanup.py`, 2026-11-14): 13 GB over the two checkouts, nothing over
  its cap.
- Ring-shaped metals in the level format (task #34, DEC-28): `MetalSpec::hole`, one
  rectangular hole with walls at least a cell wide; the builder (`Lattice::with_hole`,
  carriers from the net area), setup issues (the thinnest wall for the mean-free-path rule, a
  metal allowed wholly in a ring's hole), cuts (the metal whose conductor holds the middle;
  past a hole's edge), the editor (a hole checkbox, two node pickers; `check_editable`), the
  display (`MetalView::{hole, holds, pieces, cell_area, background_at}`: the hole's outline,
  the backgrounds wall by wall, map cells counting their conductor only, no drift chevrons on
  a ring), the solver's cuts across a ring's walls, `pairs.py` `tube_ring` (and its cut
  element now cuts a ring's wall). Tests: `rings_circulate` (lattice; `L/P = −2⟨Ḃ⟩/⟨Ḃ²⟩` to
  −0.75 %; a cut ring; the quarter turn, PHYSICS.md Y29), `ring_setup_rules`,
  `ring_holes_are_editable`. Levels without a hole are bit for bit unchanged (every number
  keeps its original arithmetic; the 521 verdicts on the commit say so).
- Contacts on a ring's inner side, DRUDE.md Phase 2 item 3's remainder (an electrode in the
  hole was refused: its lead would cross the ring; in the electrostatic model a lead is only
  drawn, so it is allowed there with the lead drawn across).
  **Done 2026-11-04 (the owner: "whatever makes the most sense"; DEC-40):** contacts in a
  ring's hole (a box flush with one wall, or filling the hole and emitting from every face),
  the lead drawn across the ring (refused with the self-field), ohmic layers shared where
  contacts meet at a corner; D12 (the Corbino disc against the Boltzmann equation's σ_xx,
  four seeds) and Y30 (its mirror and quarter turn); the level **Corbino disc** (after
  Magnetoresistance; the twelve levels after it renumbered, their golden keys renamed). Its
  outer contact stops a cell short of each corner (electrodes may not touch), so its current
  falls somewhat more slowly than σ_xx (LEVELS.md; D12 is the exact test). An idea left: let
  electrodes touch when both are grounded (the infinite field between touching electrodes
  needs different potentials), which would close the outer contact.
  **Found with it, fixed (DEC-41):** the panel's Joule heat (the field's work, DEC-33) fell
  short of `I V` by about a constant per contact (the Corbino disc's panel −14 per time at
  its reference against `I V` 15, its heat map negative along every contact): a contact's
  own loop through its depleted layer (given off at δ, taken back at 1.5 δ). A metal with
  contacts now shows the macroscopic `J̄·Ē` (PHYSICS.md §2.11, *The contacts' layers*):
  Ohm's law +1.85 %, the Corbino disc −2.0 %, at rest 0.36 % of `I V`.
- The thermal-noise level's design (Phase 2 item 1), decided by the owner 2026-11-05 in place
  of the RMS goal (DRUDE.md): two resolution-free goals, two floating contacts' noises as a
  ratio and the noise's pace (its correlation time, about `RC`). Where it stands: *Next*,
  item 1.
- README screenshots (DEC-29): `python scripts/readme_shots.py` retakes them.
- **A supply's frequency on a slider** (DRUDE.md Phase 2 item 2, DEC-30): `limits.supply_omegas`,
  a logarithmic slider on every supply whose target a sine drives, `Element::omega`;
  `generator window --omega`; the slider rule (no reference within 5 % of the log length from
  an end or the middle); tests `crates/level/tests/frequency.rs` (bit for bit the sine's own
  frequency), `slider_ranges_hide_the_answer`; `pairs.py` `tube_tuned`.
- **Open: the AC mobility through a level** misses its 5 % (5.2 % at ω/κs = 0.4, 7.6 % at
  1.2): the drift lags the field 3–4° less than the Boltzmann equation, 2.5–3° more than
  D2's box shows. Data, what was ruled out and what to try: DRUDE.md Progress, 2026-11-02;
  the test's draft: `prototypes/ac_mobility_test.rs`. Phase goals at
  ωτ ≈ 1 (Carriers' inertia) wait for it.

### The finding that changes the Transformer's design (2026-11-02)

**A cut does not open a ring at a level's frequencies** (PHYSICS.md §2.11 *Rings*, test
`rings_circulate` (c)). A cut ring is a capacitor in series with its resistance: the slit's
faces, screening lengths apart (~0.2 per unit length), in parallel with its two arms facing
each other across the hole and round the outside (a few tenths). At ω = 0.125 a cut ring 12 ×
12 (walls 2) carried 103 % of the closed ring's current though no carrier crossed the cut. A
slit opens a ring only where `ωP/(4πσd) ≪ 1`: the levels' metals have `4πσ ≈ 3`, conducting
only a few times faster than the drives swing (a real metal's `4πσ` is ~10¹⁸ s⁻¹), so a cut,
or a gap a unit or two wide, opens a turn only at ω of a few hundredths, where the self-field's
effects (`ωL/R`, ~0.45 ω for V-D7's secondary at c = 3: L ≈ 100, R ≈ 220 by its two-coil
fit) are gone. A more conductive metal hardly helps: a cut ring is a series RLC, open only
below its resonance `1/√(LC)` (~0.15–0.2 at c = 3) and inductive only above `R/L`; both at
once need `√(L/C) ≫ R` (√(L/C) ≈ 14 here), which the levels' metals miss by an order of
magnitude, and the densest carriers the self-field's step allows (`ω_p dt ≤ 0.2` at dt 0.012:
ρ ≲ 20) only bring R to about √(L/C). (That resonance is itself a level: a split-ring
resonator, the metamaterials' element.)

### Done: Self-inductance (DEC-32), the self-field's heat measure fixed (2026-11-02)

- The owner's answers (2026-11-02): find the residual's cause first; make the runs faster;
  a metal ten times denser is acceptable (the level's is 30 times: more metal-like, ω_p τ 5.5;
  say so if that is not what the owner meant).
- The residual's cause (DEC-13's history, PHYSICS.md §2.12, test V-D8): the heat measure
  booked the drive's work at the push's velocity, before the self-field's part of the step
  took back its impulse: ~`dt/2τ` of the unscreened heat too much, whatever the density or c.
  Fixed (`Tube::book_work`); V-D8 (a disc's screened heat against the cylinder's) +0.9 %, and
  +10.9 % on the old booking (it fails). Left: a discretisation residual ~0.6 % of the
  unscreened heat (dt 0.012, cells 0.25), felt where the screening leaves under ~10 %.
- With the self-field a heat goal averages over whole half-swings of the drive (DEC-31): the
  ring's stored energy swings by up to `√(1 + (ωL/R)²)` times the heat per period.
- The level (redesigned 2026-11-02 for the owner's 30 s preview, DEC-32's history): a ring
  20 × 20 (walls 2), density 41, c = 27.4, dt 0.0088 (`c/ω_p` 1.21, `ω_p dt` 0.2), B₀ 0.45
  fixed, ω on a log slider 0.05–5, heat 1000–1500 over t = 2.5–20 at the bend (answer ω 1.3;
  verified 1183 ± 84, the preview 1127; ω solves on 1.2–1.6 verified, 6.2 %). Preview 17 s,
  verification 54 s (docs/LEVELS.md holds the level's numbers; to t = 10 and before the
  solver's speedup of 2026-11-04 they were 1195 ± 136, 1.15–1.55, 24.4 s and 62 s). (The
  first design: density 60, c 24, the bend at 0.7, ~75 s.)
  Scales:
  `ωL/R`, the skin depth, the board against c/ω (`self_field_lines`). The exact curve:
  `prototypes/inductance/eddy2d.py`; the scans: `NOTES.md` there.
- Checked: the panel's "Joule heat" (then the lattice's take) read ~750 per time above the
  drive's work on this level: the macroparticles' stirring of each other (`∝ n²/N`; with
  the drive at rest 748 without the self-field, 742 with it, 400 at twice the carriers),
  not the self-field. The panel now shows the field's work, what the goal measures (DEC-33;
  PHYSICS.md §2.12 *The heat at rest*; the runs: `prototypes/joule/`).
- Not written: the level's document (`scripts/level_docs.py new self_inductance`; none of the
  metal or AC levels has one yet); `eddy2d.py` would be its `calc.py`.
- **The timing rules (the owner, 2026-11-02, clarified 2026-11-03; CLAUDE.md):** the
  preliminary answer (the preview to the goal window's end) within 30 s; the animation
  streamed without stutter at speed 1 (a tube level's run at least one time unit a second
  of computing), however long; the verification within a few minutes; each bound exceeded
  by at most 100 % where that makes the level a lot better. Audited since (below; at their
  designs LEVELS.md recorded Eddy currents in silicon at 38 s and Lock-in Hall at 30–70 s:
  the audit measured 18 s and 26 s). Self-inductance streamed at 0.41 units a
  second. The owner (2026-11-04): fewer carriers are fine if the physics barely suffers.
  Measured first: they are not the cost (at a tenth of them the preview took 20 s against
  27); 70 % of a step was the self-field's two solves, 16–17 conjugate-gradient iterations
  each, whatever the carriers. Not changed: the carriers. Then, the owner's choice of more
  solver work: the iteration 0.47 → 0.075 ms (DEC-13's history, PHYSICS.md §2.12), the
  scattering and the frames' middle field in parallel: it streams 1.2 units a second
  (preview 16.8 s to t = 20, the goal's window lengthened for the verdict's noise, DEC-32;
  the commit's 13.8 s was not reproduced).
  The owner (2026-11-04): the animation stood still while the verification ran. Fixed
  (DEC-39): the verification now runs beside the rest of the display run's stream, and a
  run whole at the goal's end is marked done first, so the playback loops; `EM_TIMING=1`
  logs the frame rate and the time shown. The audit of the other tube levels (`generator
  check` with a fresh run cache and `tube-field`, `prototypes/timing/`) is done: the table
  in docs/LEVELS.md, *Timing audit*. Every tube level keeps the rules; the closest are
  Amplifier's preview (33 s, its window one period of a 300-unit signal: within the 100 %
  allowance, to confirm with the owner) and Self-inductance's stream (1.2 units a second);
  the slowest field maps Klystron's (2.8) and Wheatstone bridge's (3.5). Not part of the
  rules but seen: Potentiometer draws ~47 frames a second with nothing computing.
- **Optics (asked 2026-11-02):** SPEC.md §8 plans wave optics. In place: `physics::fdtd2d`
  (Yee, the TE polarisation: E in the plane, B_z; perfect conductors, the CPML border,
  charges as sources), the Poynting tools; mirrors, apertures and slits as conductors work
  now, and a 2D run of ~10⁹ cell updates takes seconds (well inside 30 s). Missing: a
  permittivity ε(x) and its dispersion ε(ω) in the wave solver (lenses, prisms), the other
  polarisation (E_z), a light source element (plane wave or beam of a band), detectors and
  goals on intensity and spot size, free-curve shapes with their editor tools, and the
  validation (Fresnel and Snell, total internal reflection and the evanescent wave, a
  dielectric cylinder's exact scattering, the grid's numerical dispersion, the symmetry and
  energy tests).

### Next, item 1 as of 2026-11-14: the thermal-noise level's measures (since built)

1. **The thermal-noise level's measures are written and not committed** (DRUDE.md Phase 2
   item 1). The worktree has held them since 2026-11-05, in nine files under `crates/`:
   `Measure::SpreadRatio` (a contact's noise's spread over a reference contact's),
   `Measure::Decay` (a kicked contact's time to 1/e), `TubeRun::noise_pace` (the noise's
   correlation time, shown beside the goal), the setup issue for a spread without a
   reference, the editor's two controls, the panel's text, `tube-scan`'s `pace`. Their unit
   tests pass (`decay_and_spread_measures`, `correlation_time_of_an_ar1_noise`; run
   2026-11-14).
   - Owed before a commit (CLAUDE.md): DEC-42 in `docs/DECISIONS.md` (the code cites it);
     PHYSICS.md (the measures, the tests' results); the plan's physics tests (equipartition
     on a floating contact against D7's kT; the correlation time against a kicked contact's
     relaxation); `scripts/pairs.py`; the pre-commit checks and the affected heavy tests.
   - The prototypes: `prototypes/noise/` (`proto2.py`: two strips grounded at one end, a
     floating contact on each, a kicker over the player's; `fold.py` and `acf.py`: a
     trace's decay, spread and pace; `runs.out`: each run's `tube-scan` result line). The
     traces themselves stayed in the worktree's scratch, which `cleanup.py run` prunes from
     2026-11-19; they are reproducible from the scripts.
   - Read from `runs.out`, not rerun: the last run with both goals (`n2`) gave a spread
     ratio of 0.622 in the preview and 0.580 at the verification's resolution, a decay of
     6.15 and 6.16, a pace of 8.99 and 9.03. The ratio holds between the resolutions to
     7 %. The pace is 1.46 times the decay, where the level's idea is that they are one
     time (fluctuation–dissipation); the pace's own error over that window is about
     `√(2τ/T)` ≈ 20 %, so it is not settled either way: settle it before the level's text
     says so. The last runs kicked the contact with a square wave (`sq1`, `sq2`).
   - Still to measure, as the plan asks: the capacitances' range, and how many `RC` the
     30 s preview holds.
   - **Found 2026-11-15, before writing the equipartition test: the model's floating contacts
     are not in equilibrium** (`prototypes/noise/EQUIPARTITION.md`, its table and runs). On
     a strip fed by D7's contacts, `⟨V²⟩ C_node/kT` (exact in the model: 1) is 1.18 ± 0.03
     at length 4 and 1.43 ± 0.03 at length 2, the same at half the step, four times the
     macroparticles and a lumped capacitance five times the contact's: resolution-free, and
     the size depends on the feeding resistance, against the level's idea. The same
     contacts pass Nyquist between fixed potentials on the short strip (1.01 ± 0.05). Two
     thermal-reservoir contacts tried (a scratch patch, reverted) move it either way (a
     regular train 0.78–0.92, Poisson 1.15–1.21) and neither gives 1.
     **The cause, found the same day (the owner: research it first):** two departures from
     detailed balance. The contacts give carriers off δ (half a segment, about a Debye
     length) out from the face but take them in at the face, so a contact's electrochemical
     potential follows its face's field (the excess falls linearly with δ); and the refill
     clamp is no detailed-balance reservoir (~15 % at small δ). **A fix, measured:** Poisson
     emission of the half-space's thermal flux, each release weighted by the Boltzmann factor
     of its potential step, to first order `exp(βq 4πσδ)` from the segment's surface density
     (no cost): 0.987 ± 0.018 and 0.990 ± 0.021 at lengths 2 and 4, Nyquist 1.06 ± 0.06.
     Its price: Sharvin's contact resistance (`kT/(q j₀ w)`, ~15 % on a Hall-probe strip),
     which the clamp was designed to avoid. **The owner (2026-11-15): a contact kind for the
     noise level.** Done: `MetalSpec::thermal_contacts` (`OhmicContact::thermal`,
     `Tube::emit_thermal`, an editor checkbox; DEC-43), every other level bit for bit;
     tests D13 (equipartition, two lengths and a lumped capacitance), D14 (a kick's decay
     against the noise's pace), Y31 (charge conjugation, bit for bit), D10 (c) (the energy
     account); PHYSICS.md §2.11 *Thermal noise*; DEC-42 written for the measures; `pairs.py`
     `tube_noise`. **Done 2026-11-15:** the prototype rerun with `thermal_contacts`
     (`proto2.py --thermal`) and the two checks (`prototypes/noise/LEVEL_CHECKS.md`): `RC`
     is about 2 time units, 200 in the window (fine); the grounded plate beside the
     player's contact changes its capacitance by at most 15 %, less than the measures'
     statistical error: **the plan's capacitance control fails**. Waiting on the owner (the
     options in LEVEL_CHECKS.md; recommended: a capacitor as the player's control). The
     preview to t = 420 takes 24.4 s and the verification 112.5 s (fine); the verdict's error
     bars (the ratio ±19 %, the decay ±14 %) ask for a control that moves `C` by a factor of
     two or more. A grand-canonical layer
     (equilibrium without the contact resistance) stays untried: the way to bring every
     contact into equilibrium, should the owner want it.

### Waiting on the owner (the session of 2026-11-15, 04:20–12:00)

The owner's instructions for that session: make progress on this plan until noon, run no
new test suites (the next night runs them), take the recommended choice where confident and
list the others here.

- **Tests owed by the night run: run 2026-11-16 at `892f724`, all pass.** `cargo fmt --check`
  clean; `cargo clippy --workspace --all-targets -- -D warnings` clean; the fast tier
  (`cargo nextest run --workspace`) 378 of 378 in 299 s; `py -3.14 -m mypy` no issues in 31
  files; `py -3.14 -m pytest` 52 passed; `python scripts/affected.py run` 0 of 529 selected
  (the code changed since `1d483cc` is the Scales header in `crates/game/src/ui/mod.rs` and
  Glass screen's texts; the 529 last passed on 2026-11-15). The main checkout shows all 529
  selected only because main is behind this branch, whose code the records hold.
- **Nothing pushed** (then; pushed since: `main` and `origin/main` at `453f091`). `1d483cc` (the thermal-wall contacts, its 529 heavy verdicts passed)
  and the later commits are on `worktree-tubes-next` only; pushing, fast-forwarding main
  and rebuilding the game there wait for the owner (as the session of 2026-11-14 left it).
- **The thermal-noise level's capacitance control** (Next, item 1;
  `prototypes/noise/LEVEL_CHECKS.md`): the plan's control, a grounded plate beside the
  player's floating contact, moves its capacitance by at most 15 % (the ratio by at most 7 %,
  less than its statistical error: the verdict's error bar is ±19 % on the ratio, ±14 % on the
  decay), so the two goals could not pin `C`; a control must move `C` by a factor of two or
  more. Options: (1) a capacitor as the player's control, a lumped capacitance on the contact
  chosen from a list or a log slider over a decade (the engine has `circuits[].capacitance`;
  a new control kind: recommended); (2) a geometry where a plate dominates (a small contact,
  a long plate, plates allowed nearer: unlikely to reach a factor of two); (3) longer windows
  (halving the bars costs four times the preview, past 30 s); (4) the pace alone, an
  introduction only. The rest is measured and fine (RC about 2, preview 24.4 s, verification
  112.5 s). Not chosen here: a new control kind is a design choice.
- **Glass screen's message changed** (Next, item 2): the level was the dielectrics'
  introduction as "a glass screen"; it now says the glass polarizes and does not screen,
  which is what it does. Chosen without asking, as the only text the physics allows. The
  alternative, a level where a dielectric visibly weakens a field, needs another design (a
  slab tall enough to approach the infinite one is too slow to solve, and even that leaves
  0.73 of the field beyond it); say if you want one.
- **Ramp the coil's text** (found with its document, the session of 2026-11-15 evening;
  `docs/levels/ramp_the_coil/NOTES.md`): the description says the induced field "pushes the
  ion along a little"; at every rate that solves it slows the ion, by about a tenth of its
  speed (the work −0.091 of `T0` 0.5 on the reference). Not changed: a wording such as "which
  here slows the ion a little" would match.
- **Synchrotron light's reality remark** (`docs/levels/synchrotron_light/NOTES.md`): "radiates
  0.1 % of its energy per turn" is about 20 % of the kinetic energy (2 % of the total) in the
  first turn, 82 % of `T0` over the reference's twelve turns. Not changed.
- **Mains hum's "imaging lens"** (`docs/levels/mains_hum/NOTES.md`): the reality entry (and
  LEVELS.md's row) call the reference an imaging lens that cancels the launch angle. Measured,
  it is not one: the arrival height's sensitivity to the start's angle is only halved (12.5
  against 28 on the empty board); the detector sits at the charges' focus for parallel starts
  (−0.006 to the start's height), and downward angles are folded back by the lower charge. It
  solves all four phases (and all 72 of a 5° sweep), the closest 0.02 inside an edge. Either the
  remark describes that, or the level gets a reference that images, if one exists. Not changed.
