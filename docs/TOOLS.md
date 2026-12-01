# Tools: the game's capture mode, the generator, level texts

The reference for the development tools. The rules that use them are in `CLAUDE.md`; the
tests and their selection in `docs/TESTING.md`; long runs in `docs/PROGRESS.md`; the level
documents' tools in `docs/levels/README.md`.

## The game's capture mode (visual checks)

Visual checks never touch the desktop (no clicks or keys sent to it): the game opens a level
in its own window, saves a screenshot of it and exits.

    EM_CAPTURE=out.png EM_LEVEL=<1-based> [EM_LEVEL_FILE=<level.json>] [EM_SANDBOX=1]
      [EM_SHOT=<1-based>] [EM_DISTURBANCE=<1-based>]
      [EM_MAP=potential|magnetic|waves|particle|total|electric|energy|current|heat|off]
      [EM_QUANTITY=E|S] [EM_PART=total|own|exchange|external] [EM_TRACERS=1] [EM_AVERAGE=0]
      [EM_RANGE=<decades>] [EM_GAIN=<decades>] [EM_ZOOM=<0.1-1>] [EM_FOCUS=<supply number>]
      [EM_GRID=<1-4>] [EM_PLACE=reference|<json>] [EM_CURSOR=<x,y>] [EM_TIME=<t>|verify]
      [EM_RAD_ONLY=1] [EM_LINES=1] [EM_HARDCORE=1] [EM_TAU=<τ>] [EM_HOVER=<x,y>] [EM_PROBE=1]
      [EM_MAP_AT=<frame:map,...>] [EM_LEVEL_AT=<frame:level,...>] [EM_MINIMIZE=1]
      [EM_FRAME=<n>] [EM_WAIT=1] [EM_SPHERE_TEST=1] [EM_MODEL=1] [EM_REALITY=1] [EM_SCALES=1]
      [EM_TIMING=1] [EM_AUDIT=<report.json>] [EM_AUDIT_PIXELS=<n>] [EM_AUDIT_KEEP=1]
      [EM_MAPS=<map,...>] [EM_TIMES=<fraction,...>] [EM_AUDIT_SCALE=<factor>]
      [EM_AUDIT_METER_LAST=<n>]
      target/.../game

The screenshot is taken at frame `EM_FRAME` (default 120; the game runs at several hundred
frames per second), or with `EM_WAIT=1` at the first frame from then on where the verdicts
are in.

| Variable | Effect |
|---|---|
| `EM_GAIN` | a tube map's gain |
| `EM_ZOOM` | a tube level's zoom on the board's centre |
| `EM_FOCUS` | holds a supply in focus (its electrodes outlined, as when its slider is hovered) |
| `EM_CURSOR` | puts the editor's cursor on a node (`scripts/readme_shots.py`, which takes the README's screenshots, keeps it in a corner) |
| `EM_SPHERE_TEST` | adds a metal sphere at frame 10 and removes it at frame 60 (regression check that stale computations are abandoned) |
| `EM_MODEL=1`, `EM_REALITY=1`, `EM_SCALES=1` | open the "Physics model and its limits" section, the level's "How real" remarks, the "Scales" one |
| `EM_TAU` | the maps' time average (a meter's time constant) |
| `EM_HOVER` | the inspection tooltip of the board point x,y (with `EM_PROBE=1` the probe's, as the I key holds it: every registered source's values there, `probe.rs`) |
| `EM_MAP_AT` | switches the map at the given frames (a regression check of the field maps' playback) |
| `EM_LEVEL_AT` | selects the given 1-based levels at the given frames (a check that no view of one level stays over the next) |
| `EM_MINIMIZE=1` | minimizes the capture's own window at frame 20 and restores it at frame 40 (a check that minimizing does not crash) |
| `EM_TIMING=1` | prints the frame rate, the longest frame and the time shown each second on stderr (a check that the animation plays on while a tube level verifies, DEC-39) |

### The display audit (`EM_AUDIT`, DEC-58)

`EM_AUDIT=<report.json>` (with `EM_CAPTURE`, `EM_TIME` and `EM_WAIT=1`) checks a field view
(waves, particle field, total) as the GPU drew it against the CPU's f64 field, in 8-bit steps
of what shows (`crates/game/src/audit.rs`). Once the capture has settled it takes three
screenshots of the same state: the view's quad in an opaque probe colour (the pixels nothing
else covers; repeated until the shader's pipeline has compiled), the view as shown (saved to
`EM_CAPTURE`), and the view not drawn (what lies under it). At every uncovered pixel
(`EM_AUDIT_PIXELS=<n>` only about n of them: a sample misses a defect confined to a few
pixels, DEC-58's history) the CPU's colour (`radiation::shown_colour`: `sample` or
`flow_at`, the colour scale and the shader's last lines in f64) is blended over what lies
under as the GPU blends (linear light into the 8-bit sRGB target), at the pixel's centre and,
unless the shown pixel is within a step of that, a 4 × 4 grid of points within 0.45 pixels
of it (the undrawn colour added where the signed value changes sign among them); the shown
pixel must lie within one step of their range (the rounding, half a step, and the GPU's blend
and encoding). A magnitude (|E|, the flow) vanishes at isolated points the grid passes by,
where its logarithmic colour dips to the undrawn one: for a pixel still beyond the range,
Newton's method on the CPU's vector looks for its null inside the pixel, and the colours at
its steps within 0.45 pixels join the range. The report counts the pixels beyond
by kind (the colour; drawn where the CPU draws nothing; undrawn where it draws) with the worst
of each, the pixels within the range only through a null (`within_by_a_null`), the bias and
spread of the colours where both draw, and `<report>.png` marks those
pixels over the dimmed view (red, yellow, blue). `EM_AUDIT_KEEP=1` keeps the other two
screenshots and every checked pixel (`<report>.csv`).

With a particle level's potential or magnetic map (`EM_MAP=potential` or `magnetic`) it
checks the map's sums instead, in the GPU's own arithmetic: a probe pass marks the pixels
the map shows, then the shader writes the raw f32 values its colours come from (the
potential and B_z / b_ref) into two textures (`params.average.w`, `potential.wgsl`), which
are read back (Bevy's `Readback`) and compared at every pixel shown with the CPU's f64
field the map was drawn from (`Game::map_shown`), in units of what shows
(`potential::shows_at`: a contour or the turning line a pixel off, a speckle, a quarter of a
colour step; the neighbours to the right and below give the pixel-to-pixel change; the
GPU's sample point taken anywhere within 1/512 of a pixel of the centre, `RASTER_SNAP`: its
rasterizer snaps the vertices to 1/256 of a pixel). The pixel's centre in the world is the
exact f64 pre-image of the GPU's f32 matrices (Bevy's `viewport_to_world_2d` inverts them
in f32). The report (`"kind": "map"`) gives the pixels that show (1 or more), the worst with
the raw values there and at its two neighbours (GPU, CPU), and the quantiles.
`EM_AUDIT_SCALE=<factor>` scales the CPU's values by it: a check that the comparison fails
where it should (1.01 flags most of a map).

A tube level's maps are checked the same way, all of them in one capture
(`EM_MAPS=potential,electric,magnetic,energy[,current,heat]`, the preview run once; each
map's report at `EM_AUDIT` and its picture at `EM_CAPTURE` with `{map}` replaced by the
map's name), at `EM_TIME=verify` (the verification window's end, the run at its fullest; the
audit neither waits for the verification nor runs it), and with `EM_TIMES=<fraction,...>` at
each of those fractions of it in turn, every map at the first, then every map at the next
(`{time}` in the paths replaced by the fraction as written; best in increasing order: the
electromagnetic maps' field runs on from one time to the next, and starts again from t = 0
for an earlier one). The shader writes the potential and
E, on a grid map its sample (the electromagnetic field's B_z and Poynting vector, the
metals' current and heat), and the glow's sums. The reference: the run's own field at the
picture shown (`TubeRun::field_at`, as the probe sums it: every segment and every particle
directly, 2 to 8 s a map on 16 threads), the grid's samples interpolated bilinearly in f64,
each glowing particle's Gaussian. The electric map is measured on its own colour scale (linear
in log |E| over its decades, `potential::Shade::Log`), a grid map by its colour
(`potential::grid_shows`), the glow by its mix (`glow_shows`). With the meter on
(`EM_TAU=<τ>`, the potential and electric maps) the audit first steps it: it holds the time
at `t − 3h`, `t − 2h`, `t − h`, `t` (`h` = τ/2; the first going back restarts the meter), one
picture each, which `update_map` records with their weights (`Game::meter_steps`), then reads
the meter's own textures back against the same recursion over the same pictures in f64.
`EM_AUDIT_METER_LAST=<n>` takes only the last n of them (1: the instant alone), to show the
comparison tells the meter's average from it.

`python scripts/display_audit.py run [--only <part of a name>] [--time T]` runs it on every
particle level's views (each map with B_z, |E| and, at finite c, the energy flow; the
radiation alone; a beam's part left out by the model) and its potential and magnetic maps
(`--only=-map` those and the tube levels' maps), and every tube level's maps at a third, two
thirds and the whole of its verification window's end (one capture a level, `EM_TIMES`;
`--only=tube-maps` those alone) and its meter's (`tube-meter`, τ = 2; `--only=-m` every map
and meter), through `runner.py` (job
`display-audit`; a rerun after a change runs only the views whose game or level changed),
the display kept on (a display that powered off closed the captures' windows, and they
exited without a report). Measured at 4 at a time (2026-12-01, the runner's ledger): a
particle level's view or map 2 to 9 s (an electrode level's total view about 20; mean 5 s),
a tube level's maps at its three times about 4 min (up to 10, Few or many) and its meter
about 3.5 (up to 10); the particle levels' 841 views and maps about 18 min, `--only=-map`
about 40, `--only=tube-maps` about 35, `--only=-m` about 65 (the captures' times summed over
4), the whole sweep (907 captures) 1 h 35 min with the game's build; `display_audit.py report [--all]` summarises the reports
in `target/display_audit/`, each taken only from its capture's last passing run with the
current game (the runner's ledger; else listed as an error, and a capture that passed
without its reports runs again). Run it after a change to `radiation.rs` or `radiation.wgsl`.

`python scripts/pairs.py [--gui] [--only <element>] [--separations 1 2]` puts every element
next to every other (far to overlapping, Newtonian and relativistic) and runs each case
through the game's worker (`--gui`: also the game itself in capture mode, which catches
render-thread panics and panel overflows). Run it after adding an element kind or level
feature, and add the feature to its `ELEMENTS`.

## The generator

`cargo run --release -p generator -- <command>`:

- `solve`, `check`, `normalize`, `analyze` (difficulty: `analyze levels/[0-9]*.json`, kept in
  `docs/LEVELS.md`). `analyze` logs progress and slow evaluations to stderr: read it before
  assuming a long run is just slow. `check` prints the cost meters (`crates/level/src/
  cost.rs`); `check --json` and `window --json` print their results as JSON.
- `trace <level> [--flight N] [--every N]` prints a reference flight (t, x, y, |p|).
- `scan <level> [placements.json] [--samples]` prints, for each placement (default: the
  reference), every flight's outcome, verification status and end state (t, x, p) as JSON
  at full precision (tube and beam levels: their goals' values and error bars): the game's
  numbers for the level documents.
- `tube-scan <level> <placements.json> [--refine N]` (tube levels) prints, for each
  placement in the file (a list of placements, each a list of elements), the preview's
  current into every electrode over the goal's window, what left the board, the potential
  goals' measures, where each projectile ended, and the macroparticles in flight with their
  weights: the tool for designing tube levels (then `check` the chosen reference).
  `--refine 2` runs at the verification's resolution, higher values check convergence;
  `--particles F`, `--softening F` and `--emitter F` scale one resolution alone; `--trace E`
  also prints electrode E's (1-based) potential every step (`trace t V`: a tank's
  oscillation).
- `tube-field <level> [--every T] [--end T]` (tube levels) runs the electromagnetic field of
  the reference's preview (`level::tube_em`) and prints the power radiated out of the board
  against an output's load R⟨I²⟩ (the magnetron's antenna was sized with it), and the
  field's energy with its magnetic part, the field's own and the maps' (a closed box's
  smoothed).
- `window <level> [--steps N] [--element K] [--from V] [--to V] [--omega]` prints, for each
  power supply and plate of the reference (or its Kth element alone: run the sliders in
  parallel), the intervals of its potential that solve the level, each evaluation logged to
  stderr. The default (240 steps over the whole slider) takes many hours on a metal's tube
  level, where a run takes 20 s to minutes and a supply far off (its current or Hall voltage
  reversed, the field at the slider's end) the longest: scan each slider alone over the half
  that can solve, with steps landing on the slider rule's points (0, the ends, the halves'
  middles) and the 5 % about them (e.g. `--element 3 --from -24 --to -2 --steps 11` on a
  ±40 slider). `--omega` scans a supply's frequency in equal logarithmic steps.

**The run cache.** The generator caches tube runs, hash-locked (`level::run_cache`): each
record is stored under the hash of the level's physics (all of it but its texts:
`Level::physics_json`), the placement, the resolution and the run's end, and the
generator's own executable (a rebuild is another engine), in `target/run-cache` (or
`EM_RUN_CACHE`). The runs are deterministic, so a record is bit for bit the run's.
`--no-cache` (or `EM_NO_CACHE=1`) computes every run; `--verify-cache` reruns every hit and
stops on any difference. A level's timing is measured with `check --no-cache`.

## Level texts: formulas

Level descriptions may contain LaTeX between `$...$` (in `scripts/designs/`' Python strings,
double the backslashes). `python scripts/levels.py` renders every formula once with
MathJax (`scripts/math/render.mjs`; needs Node.js and, once, `npm install` in
`scripts/math`) to SVGs in `levels/math/`, which are committed. The game rasterizes each SVG
with resvg at exactly the size it is shown, sized to the interface font's x-height
(`math.rs`: 0.52 em; if the font changes, measure it again) and coloured like the text, so
formulas stay sharp at any font size or UI scale. A formula that has not been rendered
(e.g. typed into a sandbox level) shows its LaTeX source until the levels are rebuilt.

A formula is never broken across lines (it wraps as a whole, like a word): write a long
relation as several `$...$` pieces split at its relation signs. `levels.py` warns about
formulas over 30 ex (about 60 % of the panel), and the game shrinks a formula wider than
the panel to fit.
