# Design decisions

Every design choice made in building the game: the model, algorithm or design taken, its
purpose, what else was considered and why not, and where it lives. When a choice is changed,
its entry is not rewritten: the change is appended to its history with the reasons, so that
the log shows how the game got where it is (the owner, 2026-10-26: "make a note of every design
choice and every time you change it ... append this note with the same info and reasons for
change").

Scope: features, models and algorithms (physics, numerics, display, tools), and the main
choices behind each level's design (the full measurements stay in the designs' comments,
`scripts/designs/`, and `docs/LEVELS.md`). The physics' models and their validation are in `PHYSICS.md`,
whose sections also record their own earlier versions; plans in `docs/TUBES.md` and
`docs/DRUDE.md`. Choices made before this log began (2026-10-26) are recorded there and are
added here when they are next touched.

Entry format:

```markdown
## DEC-<n>: <short title>

- **Status:** in use | replaced by DEC-<m> | deferred | dropped (since <date>)
- **Area:** physics | numerics | display | interface | tools | level design | process
- **Choice:** <the model, algorithm or design, precisely>
- **Purpose:** <what it is for>
- **Alternatives:** <what else was considered, and why not>
- **Where:** <files, functions, tests, docs>
- **History:**
  - <date>: chosen. <the reasons, the measurements that decided it>
  - <date>: changed from <a> to <b>. <why: what was found inappropriate, the evidence>
```

Entries are numbered in order and never renumbered.

## DEC-1: Carriers taken and given off by a metal's contacts between display frames

- **Status:** in use (since 2026-10-26)
- **Area:** display
- **Choice:** between two stored frames (`TubeRun::frame_between`), a metal's carrier that a
  contact takes before the next frame goes into it, and one a contact gives off after the
  frame comes out of it. A carrier in the per-step sample (`TubeFrame::paths`, every traced
  one) follows its recorded steps up to its last step before being taken, or from its first
  step after being given off. Any other moves in a straight line to (or from) the nearest
  point of its metal's contact faces (`MetalView::contacts`, `Level::contact_faces`) at the
  carriers' mean speed `√(π/2)·σ` (a 2D Maxwellian's), arriving by the next frame at the
  latest. Particles outside metals keep the old rule (their frames are steps).
- **Purpose:** a smooth picture by the contacts. Before, a taken carrier stood still at its
  last frame's position until the next frame and then vanished, and the given-off ones
  appeared all at once with the next frame; where carriers come and go constantly (a
  contact's neutral layer) the dots looked "locked" and moved "in bursts" (the owner,
  2026-10-26, in the Inverter and the Amplifier, whose frames are 0.4 and 0.74 apart within
  `FRAME_BUDGET`; Gate's 0.16 hid it).
- **Alternatives:** (1) record every absorption and emission (time, place) in the frames:
  exact, but ~2000 carriers a time unit cross the Amplifier's contacts, 15–30 MB over a run;
  (2) store frames more often: the budget ×5 (~340 MB) for Gate's spacing; (3) fade the
  carriers in and out where they are: they would still stand still. The sampled carriers'
  paths already hold the exact answer for the traced ones (the ones with trails, which the
  eye follows); the others' straight-line guess is the same kind of approximation as their
  straight-line motion between frames.
- **Where:** `crates/level/src/tube/run.rs` (`frame_between`, `taken`, `given_off`,
  `nearest_contact`), `crates/level/src/tube/geometry.rs` (`contact_faces`); test `contacts_take_and_give_off_carriers_between_frames`.
- **History:**
  - 2026-10-26: chosen, replacing "stays where it was / appears with the next frame".

## DEC-2: The field driving a metal's carriers in the Scales (qEℓ/kT)

- **Status:** in use (since 2026-10-26)
- **Area:** interface
- **Choice:** a metal's driving field is the largest voltage between two of its contacts
  over the distance between their faces' middles, from the run's mean electrode potentials
  over the later half of its frames so far; for each material the largest over its metals.
  Before a run, the player's largest supply over the metal's longer side; a swinging
  solenoid's induced field at the edge as before.
- **Purpose:** the qEℓ/kT ratio (whether the carriers warm, Ohm's law holds) must use the
  voltage actually across the metal.
- **Alternatives:** the circuits' source levels (static, an upper bound: 120 for the
  Amplifier's drain, which sits near 45 behind its load); the latest frame's potentials
  (they flicker with the noise and the signal); the mean over all frames (biased by a
  supply's start-up, the Amplifier's drain settling from 120).
- **Where:** `crates/game/src/scales.rs` (`drive_field`), `crates/game/src/ui/results.rs` (the mean
  potentials).
- **History:**
  - before 2026-10-26: the player's largest supply over the metal's longer side. Wrong where
    a supply is fixed in a circuit (the Wheatstone bridge read 0), across a wide strip (its
    10 instead of the 4 between its contacts), and on the transistors, where the player's
    supply is the gate: Gate read 0.28 from its gate's 18 instead of 0.156 from its drain's
    10.
  - 2026-10-26: changed to the contacts' potentials from the run, for those reasons.

## DEC-3: The tube runs' particle caps

- **Status:** in use, unchanged (`physics::tube::MAX_PARTICLES` 20 000, the metals' share
  `MAX_METAL_CARRIERS` 15 000 in the verification)
- **Area:** numerics
- **Choice:** keep the caps. A run stops emitting at the cap (its verdict uncertain, never a
  crash); a level whose metals hold more in the verification is refused.
- **Purpose:** a guard against a degenerate macroparticle weight (one once asked for ~1e300
  particles) and a bound on memory and run time.
- **Alternatives:** doubling both (tried for the Flip-flop, DEC-4: it ran, but the cell
  latched too slowly to make a level, so there was no reason to keep it).
- **Where:** `crates/physics/src/tube/`, `crates/level/src/tube/`; PHYSICS.md §2.9, §2.11.
- **History:**
  - 2026-10-26: doubling considered and reverted (DEC-4).

## DEC-4: Flip-flop (the transistors' master)

- **Status:** deferred (since 2026-10-26)
- **Area:** level design
- **Choice:** two of Gate's transistors, each pair of gates wired to the other's drain
  through a level-shifting source −S (a branch ending on the other drain: `return_to`; a
  depletion gate needs ~−70 to switch off while a drain sits at 20–80), each drain fed from
  120 through 200; reset and set by dropping a drain's supply to 0 for ~40.
- **Purpose:** a bit of memory: a bistable cell holding its state after a pulse.
- **Alternatives:** 4-long channels (fit the particle cap but do not switch: at V_DD 60,
  0.73 off against 1.32 on); fewer carriers per area (the depletion is then an artefact, at
  200 per area Gate's current plateaued from −10); gates shorter than the channel by the
  source (less gate capacitance, a drift region shielding them) — not yet tried.
- **Where:** `prototypes/ff_proto.py`; docs/DRUDE.md (Phase 1, item 3).
- **History:**
  - 2026-10-26: deferred. Two 8-long channels need 25 600 carriers in the verification
    (DEC-3); with the caps doubled the cell latched too slowly: each drain carries the other
    transistor's gates (~0.6, more through the Miller effect) through its load, a time
    constant of ~200–400, so after a reset at S = 70 the drains crept back toward the
    symmetric point (A 50, B 54) and a set separated them by only ~7 by t = 300. A level
    would need runs of ~600–1000 (previews of minutes).

## DEC-5: Amplifier (level 123): channel, signal and supply

- **Status:** in use (since 2026-10-26)
- **Area:** level design
- **Choice:** Gate's 8-long channel; a sine of amplitude 3 and period 300 on both gates
  around the player's bias; the drain fed from 120 through 200; the goal the drain's
  oscillation amplitude 4.5–7 (a gain of at least 1.5) over one period from t = 150.
- **Purpose:** voltage gain, and the bias point's role (pinched: no gain; strongly on: the
  channel a plain resistor).
- **Alternatives:** shorter channels (faster but less gain: L 4 gained 0.7); a period of 100
  or 200 (the drain's capacitance through the load, g_m/C ~ 0.06, left gains of 1.1–1.4);
  400 (gain ~2, runs ~50 % longer); a load of 300 (no more gain at period 300: the
  gain-bandwidth limit); V_DD 100 (the window −20 to −13, 6 %, against −20 to −5, 12.5 %, at
  120: a higher drain stays saturated to higher biases).
- **Where:** `scripts/designs/components.py` (`amplifier`, its comment holds the scans), docs/LEVELS.md.
- **History:**
  - 2026-10-26: chosen. The window's lower edge is set by the preview's unconverged
    pinch-off (the verdict's error is 1.5 × the runs' difference: at −22 the verification
    gains 1.61, the preview 0.92).
  - 2026-11-27: the level is now number 124 (levels added before it moved it; the title
    keeps the number it had when written; audit X1).

## DEC-6: Wheatstone bridge (level 116): a half bridge of two strips and two resistors

- **Status:** in use (since 2026-10-26)
- **Area:** level design
- **Choice:** Magnetoresistance's two strips on one fixed supply of 12, each far end to
  ground through an ideal resistor (5 and 1.5), a voltmeter between the far ends; the
  player's solenoid; the goal the voltmeter within ±0.3 over t = 10–150.
- **Purpose:** a magnetoresistor read by a bridge: a balance on a ratio, a field sensor.
- **Alternatives:** four strips (over the particle cap, DEC-3; two arms ideal resistors is
  also how real sensor half bridges are built); resistors 10 and 2.8 with a supply of 10 and
  t = 10–80 (the output moved ~0.17 per unit of B against error bars up to 0.19: noisy; the
  noise of a strip's end grows with the resistor behind it, so the resistors were halved,
  the supply raised and the window lengthened).
- **Where:** `scripts/designs/components.py` (`wheatstone_bridge`), docs/LEVELS.md.
- **History:**
  - 2026-10-26: chosen.
  - 2026-11-27: the level is now number 117 (levels added before it moved it; the title
    keeps the number it had when written; audit X1).

## DEC-7: Ringing tank (level 124, the AC and induction arc's first)

- **Status:** in use (since 2026-10-26)
- **Area:** level design
- **Choice:** a parallel tank: a strip's left contact fed by the player's step at t = 5
  through a coil L = 7.5 with no series resistance, a capacitor C = 1.5 from it to ground,
  the strip's right contact grounded; the goal the ringing's amplitude 4.5–9 at its observed
  frequency (2π/23) over three whole periods (t = 5–74); the step's slider ±50.
- **Purpose:** the strip as a circuit's resistor: its collisions set the tank's Q. An
  introduction (the slider scales the ringing in proportion); the arc's next level gives the
  player the Q itself (the solenoid on a magnetoresistive strip).
- **Alternatives:** a series resistance 0.5 in the coil's branch (it shared the damping: Q
  2.4 instead of ~6; removed so that the strip alone damps); the goal at the ideal 1/√(LC)
  (the strip and its contact add ~0.3 to C: the tank rings at period ~23, not 21); a
  non-whole number of periods (leaks the step into the Fourier amplitude); a ±40 slider (the
  window would have reached the guessable 18–22).
- **Where:** `scripts/designs/components.py` (`ringing_tank`), `prototypes/rlc_proto.py`.
- **History:**
  - 2026-10-26: designed. The reference 14 verified 6.57 ± 0.29; the step solves on about
    10.5–18.5 (9.5–10 too, 10.25 uncertain at the goal's edge; an isolated 19.5) and −18 to
    −14 at least (−10 not), 8–9 % of ±50.
  - 2026-11-27: the level is now number 125 (levels added before it moved it; the title
    keeps the number it had when written; audit X1).

## DEC-8: The design-decision log itself

- **Status:** in use (since 2026-10-26)
- **Area:** process
- **Choice:** this file, append-only per entry; CLAUDE.md requires an entry with every
  choice and a history line with every change.
- **Purpose:** the owner wants to see each model and algorithm chosen, why, and why it was
  changed when it was.
- **Where:** `docs/DECISIONS.md`, CLAUDE.md (Workflow).
- **History:**
  - 2026-10-26: started, with this session's choices; older ones are added when touched.

## DEC-9: Field-tuned damping (level 125, the AC arc's first intermediate)

- **Status:** in use (since 2026-10-26)
- **Area:** level design
- **Choice:** Ringing tank's parallel tank (L 6, C 1.5, no series resistance) with
  Magnetoresistance's short wide strip as its resistor, in the player's solenoid; a fixed
  step of 10 at t = 5; the goal the ringing's amplitude 2.15–3 at its observed frequency
  (2π/20) over three periods (t = 5–65); the strip at 100 carriers per area (twice the
  levels' metal).
- **Purpose:** the player sets a tank's Q with a field: from shorted out (Q ~0.5) to ringing
  (~3), a magnetoresistor as a contactless variable resistor.
- **Alternatives:** the step 6 or 8 at 50 per area (error bars up to 0.48 against a slope of
  ~0.17 per unit of B: the strip's thermal noise rings the tank, the more the higher its Q;
  more carriers and a larger step halved it); a goal from 2.0 (its window would have reached
  the slider's guessable 7.2–8.8).
- **Where:** `scripts/designs/components.py` (`field_tuned_damping`), `prototypes/ftd_proto.py`.
- **History:**
  - 2026-10-26: designed. The reference 11 verified 2.42 ± 0.04; B solves on 9.5–13
    (10.9 % of ±16) and −13 to −11 (−9 not).
  - 2026-11-27: the level is now number 127 (levels added before it moved it; the title
    keeps the number it had when written; audit X1).

## DEC-10: Lock-in Hall (level 126, the AC arc's second intermediate)

- **Status:** in use (since 2026-10-26)
- **Area:** level design
- **Choice:** Hall probe's strip (100 carriers per area, floating side contacts) with a
  steady current from the player's supply, in the player's solenoid swinging as
  B₀ sin(0.125 t); two goals on the top contact against the bottom one at the field's
  frequency over two whole periods from t = 10: its amplitude 4.9–7 and its phase −60° to
  30° (in step with the field). The reference (supply −30, B₀ 5).
- **Purpose:** lock-in detection: a signal's amplitude and phase at one frequency, out of
  the noise and the strip's other responses (the magnetoresistance at 2ω); the phase gives
  the current's (and the carriers') sign, so the supply's sign matters.
- **Alternatives:** an amplitude goal alone (any sign of the current would solve: the phase
  is the lock-in's other half and makes the sign a choice); goals of 3.5–6 or 3.2–6.3 (the
  voltage goes as I·B₀, so one ratio sets both sliders' windows: the supply's would have
  reached its end, 38–40, or its middle, 18–22, and the field's 7.2–8.8, where the Hall
  voltage turns sublinear); the supply in its lower half (a smaller signal against the
  same noise); a slower swing (twice the run time).
- **Where:** `scripts/designs/components.py` (`lock_in_hall`), `prototypes/lockin_proto.py`.
- **History:**
  - 2026-10-26: designed. The phase lags the ideal by ~17° for either sign of the current:
    the contacts' capacitance charging through the strip (an inductive pickup would shift
    the two signs opposite ways); kept and explained, as in a real lock-in. The reference
    verified 5.81 ± 0.24 at −18.0° ± 2.5°.
  - 2026-10-26: changed from two periods and the goal 4.9–7 to three periods and 4.7–7: B₀
    had solved on 4.5–6.0 only (4.7 %, under the 5 % the windows need; the supply −36 to
    −26). Three periods shrink the error bars (~0.8 times) for runs 1.4 times longer; the
    lower bound gives the field's window its lower part while the supply's stays above the
    guessable 22. Now B₀ 4.0–6.5 (7.8 %), the supply −36 to −24 (15 %).
  - 2026-11-27: the level is now number 128 (levels added before it moved it; the title
    keeps the number it had when written; audit X1).

## DEC-11: Resistive anode (Phase 1.6, a combination of the tubes and the metals)

- **Status:** in design (prototype, 2026-10-26)
- **Area:** level design
- **Choice:** a temperature-limited cathode's beam lands on a metal strip whose two ends are
  grounded contacts; the beam's current divides between the ends as the strip's resistances
  either side of the landing point (charge division); the player steers the beam (a pair of
  deflection plates, one on the supply) to make the current divide in a given ratio.
- **Purpose:** the first level joining the tubes' beams and the metals' carriers, as a real
  device: the resistive-anode position-sensitive detector (imaging detectors read where a
  particle lands from how its charge divides).
- **Alternatives:** the plan's first idea, the strip's heat and IR drop where a beam lands
  (the heat goal measures the field's work on the carriers inside the metal, not the energy
  a beam brings in: it read −3.6, the wrong measure); steering with the player's solenoid
  (it also acts on the strip: Hall and magnetoresistance in the anode).
- **Where:** `prototypes/anode_proto.py`.
- **History:**
  - 2026-10-26: prototype. The engine joins them as it is: a beam electron (q/m −1, the
    metal's carriers' too) inside a metal at a step's start scatters off its cores and walls
    like the metal's own carriers and leaves by a contact. A beam of 0.4 at the middle of a
    16 × 4 strip divided 0.217 / 0.200 (52 %). Steering: plates 4 apart took part of the
    beam (the strip collected ~0.2 of 0.4); 8 apart around a 40 V beam the left end's share
    went only 0.51 → 0.63 over the supply 0 → 40 (a shift of ~2 of the strip's 16): a slower
    beam or another geometry needed before a level.

## DEC-12: A switched-off supply drives nothing

- **Status:** in use (since 2026-10-26)
- **Area:** level design, tests
- **Choice:** a player-tunable electrode's circuit (or driven plate's chain) carries, in
  the level, a source at rest: a DC source at 0, a sine with no swing (no offset where the
  supply sets the offset), a pulse whose top is its rest; the player's supply sets its
  level. Switched on, a supply starts at 0, which the slider rule keeps out of every
  solving window. Test `switched_off_supplies_drive_nothing`.
- **Purpose:** a level must not solve, or half solve, with nothing done (the owner,
  2026-10-26: "the winning conditions are trivial as it solves with the initial setting").
- **Alternatives:** a source's level anywhere outside the solving window (an arbitrary
  number the "off" hover would still show, and a test could not tell from a giveaway).
- **Where:** `scripts/designs/components.py` (rectifier, klystron, inverter, ringing_tank),
  `crates/level/tests/levels.rs`.
- **History:**
  - 2026-10-26: chosen. Ringing tank's step (14), the Inverter's pulse top (−10) and the
    Rectifier's anodes' swing (30) were their references, the Klystron's buncher swing
    (11) inside its window: they solved, or half solved, with the supplies off. Now each
    fails with everything off (`prototypes/check_off.py`).

## DEC-13: The carriers' own magnetic field: the Darwin limit, canonical momenta

- **Status:** in use (since 2026-11-02, Self-inductance; designed 2026-10-26, docs/DARWIN.md)
- **Area:** physics, numerics
- **Choice:** the magnetoquasistatic (Darwin) limit in the z-invariant tube world: currents
  in the plane make B_z, its change the transverse E_T. Particles carry canonical momenta
  P = mv + qA_T; A_T (as a stream function χ, B_z = −∇²χ) solves
  (−∇² + μ₀β)A_T = μ₀[J_P]_T on a board grid each step by conjugate gradients, β the
  carriers' q²/m per area. Collisions redraw v (P follows). A finite speed of light per
  level, none by default (existing levels unchanged). Electrodes transparent to E_T at
  first; circuits' leads as current sources and their EMF in the branch equations.
- **Purpose:** the owner chose this stage first (2026-10-26) to see whole circuits and the
  fields they make: inductance from geometry, transformers, skin effect, shielding.
- **Alternatives:** explicit Darwin (E_T from the last steps' dJ/dt: unstable once a metal
  is larger than its skin depth c/ω_p, the regime that shows the effects); full
  electrodynamics (FDTD acting on the particles, Phase 3.3: a time step bound by c/h, far
  costlier, and radiation not needed at these sizes); lumped coils driving local solenoids
  (the owner preferred the full field); drawing the circuits as symbols only (no fields).
- **Where:** docs/DARWIN.md (plan), `physics::darwin2d` (to come).
- **History:**
  - 2026-10-26: designed (docs/DARWIN.md), tests written first (V-D1–V-D7, energy,
    symmetries).
  - 2026-10-26: the field solver (`physics::darwin2d`): V-D1–V-D3 exact to the solver's
    tolerance (a loop is exactly a curl on the staggered grid), V-D4 0.61 % in 9 CG
    iterations. V-D4 changed from a slab to a disc: in a slab that ends the screening
    current −βA had nowhere to close (the field at its faces came out 0.4 B₀), as nothing
    in the field solver alone conserves charge; the electrostatic field will close it in
    the full model.
  - 2026-10-26: in the tube engine (canonical velocities `u = v + (q/m)A`, the solve after
    the push, collisions changing `u` by their `Δv`), metals with holes (rings). V-D5, a
    ring's current rising at L/R: the measured rise (less the carriers' own inertia) 2.095
    against L/R 2.125 over three seeds, the final current unchanged. The measurement
    changed twice: from one arm's carriers' velocities (noisy, and `dt/τ` below the drift the
    field sees, the splitting's first-order lag) to the field in the hole, `B/μ₀`; and R from
    the external field's work instead of the Joule heat (10 % scatter against 1 %).
  - 2026-10-26: V-D6 (the skin effect) changed from a slab to a disc (round metals, DEC-14).
    The slab 40 × 6 at ω = 1 did not follow the slab formula even at weak coupling (its
    middle's field 1.03 of the drive's at c = 10 against 0.96): the formula assumes a good
    conductor (`4πσ/ω` ≫ 1; here 2.7) without charges, and in a long slab the charges that
    close the eddy loops, and the Coulomb displacement current the Darwin limit keeps, make
    fields of their own (PHYSICS.md §2.12). A disc needs no charge (its eddy current runs
    along the induced field) and has the exact cylinder solution: worst 0.041 against 0.05.
  - 2026-10-26: the canonical kick `(q/m) dt ∇(v·A)` moved after the solve, from the field
    solved at the same positions: taken from the last step's field (solved a move before),
    each particle's own vector potential dragged it (the energy test Y25: a closed
    collisionless disc lost 0.35 per time unit at dt 0.02, 0.77 on a grid twice as fine;
    0.18 and 0.21 after, the rest the walls' impulses below and the macroparticles' own
    field; V-D6's worst 0.041 became 0.027). Two limits found and kept for now: the scheme is first order (time reversal 6.1 %
    of the self-field's effect at dt 0.02, 3.1 % at 0.01: levels with the self-field step at
    most ~0.015 until an implicit-midpoint scheme); collisions and walls lose the carrier's
    electromagnetic mass (`½q²|Δv|²Γ` per impulse; the lattice's heat is not the Joule heat
    under the self-field until impulses carry it: `Δu = Δv/(1 − q²Γ/m)`, to come). The same
    test found the backgrounds counted twice below 2000 particles (PHYSICS.md §2.11), a bug
    of the metals from before this stage, fixed. It had shaped one shipped level: Inverter's
    contacts empty its metals below 2000 particles while its gate is off (457 in the
    preview); its golden hash changed, its reference still solves (the drain off 24.97
    against 24.47 before, on 17.45 unchanged).
  - 2026-10-26: V-D5 changed from a ramp's rise time to the impedance at one frequency
    (lock-in), on a thin ring (wall 1, a lumped inductor). The rise-time integral carried the
    ring's thermal current long after the rise: ±1 a seed on τ ≈ 2, so nine seeds under either
    kick order could not decide (1.18 against 2.00 with the new, a three-seed 2.89 against 2.35
    with the old). The impedance gives L/R from the phases within 0.3 % of L from the field's
    energy over R from the drive's work. Lesson kept in the test: a mean square of a measured
    current holds its thermal part (`kT/L`), so powers and energies divide by the driven
    amplitude's `|I_ω|²/2`.
  - 2026-10-27: a tube level turns the self-field on by its speed of light
    (`TubeSpec::speed_of_light`; absent, the electrostatic model and every level file
    unchanged). Its grid: 0.25 apart as validated (V-D4–V-D6), the board and 4 round it, sides
    rounded up to powers of two, centred (`self_field_grid`; a 40 × 20 board 255 × 127 nodes);
    the verification's refinement keeps it. The level's issues hold its step to 0.015 (first
    order: Y24's 5 % from there), its speed to 0.5–10⁴ (the editor's range) and its grid to 511
    nodes a side. The sandbox edits it (the tube's section).
  - 2026-10-27: drawn on the magnetic map from the engine itself: each frame samples `B_z`
    on the board 0.5 apart (`TubeFrame::self_b`, 13 KB a frame on a 40 × 20 board), which the
    map interpolates and averages as the frames' other fields, converted to the maps' Gaussian
    units (`c` times the engine's). The alternative, `tube_em`'s one-way FDTD field, would show
    a second model of the same field; the energy flow, which needs E with B, stays `tube_em`'s.
  - 2026-10-27: the solver's preconditioner faster, bit for bit the same: its factor per sine
    mode computed once with the grid, and the rows' and the columns' transforms in parallel
    (rayon; each row the same arithmetic on any thread). Measured: the transforms were 78 % of
    a self-field run; their time halved (Ohm's law's strip, 6 time units: 42 s → 25 s on a
    loaded machine). The operator's stencils in parallel were slower (rows too short); two
    rows packed in one complex transform (another 2×, the rounding changed) left for later.
  - 2026-10-27: the step limit 0.015 → 0.012 (`SELF_FIELD_MAX_STEP`). With the impulses'
    currents fixed (DEC-25) the start takes the drawn velocities as the carriers' currents, and
    Y24's return error became 4.0 % at dt 0.01 and 7.8 % at 0.02 (3.1 % and 6.1 % before): the
    5 % target holds up to dt ≈ 0.0125.
  - 2026-11-02: the field's work on a metal's carriers (`field_work`, `induced_work`: a heat
    goal's measure) booked with the step's velocity after the self-field's part
    (`Tube::book_work`), not the push's. The push's velocity still held the impulse the
    induction then takes back (all of it in a screened metal), and booked
    `(q²/2m) E·(∂A/∂t) dt` too much per carrier and time, ~`dt/2τ` of a screened conductor's
    unscreened Joule heat, whatever its density or c. Found by the self-inductance ring's
    scans (HANDOFF.md): beyond `ωL/R` ≈ 2 its heat kept ~8 % of the unscreened one where the
    exact eddy currents (a finite-difference solution with the Boltzmann σ(ω)) leave 2 %. The
    energy's account was right (the self-field's part booked the excess back); only the
    measure was off. New test V-D8 (a disc's screened heat against the cylinder's, at the
    levels' step): +0.9 % (seeds +0.9 % and +1.0 %; on the old booking +10.9 %, which fails it). No shipped level
    has the self-field. What remains in the ring is the discretisation's, ~0.6 % of the
    unscreened heat at dt 0.012 and cells of 0.25, shrinking with either (PHYSICS.md §2.12):
    felt only where the screening leaves under ~10 %, so a level's heat goals stay above
    that; a second-order step (DARWIN.md) would cut it.
  - 2026-11-04: the solver's iteration 2.3 times cheaper (Self-inductance, 127 × 127 nodes:
    0.47 → 0.20 ms; PHYSICS.md §2.12), for the owner's streaming rule (CLAUDE.md: the level
    streamed 0.41 time units a second, 70 % of its step in the two solves, which the
    carriers' count barely changes). Bit for bit: the columns' transforms without
    transposes, the operator on a framed copy in two parallel passes, the step's
    per-carrier loops in parallel. Then the sine transform through a complex FFT of
    (n + 1)/2 points (Numerical Recipes' `sinft`), a third of the time, its rounding alone
    changed: the level's golden hash rewritten, its verdict another realisation of its noise
    (1190 ± 24 against 1195 ± 136; ω solves on 1.22–1.55 against 1.15–1.55), Y26 3.5e-4
    against 7.4e-4. Tried and dropped: a start extrapolated from the last steps (no
    iteration saved). The looser tolerance and the uniform β̄ stay rejected (2026-10-27).
  - 2026-11-04: then (the owner's choice among a prebuffer in the game, a longer step and
    more solver work: the last) each solve on a thread pool of its own, one thread a
    physical core (1.6 ms a solve against 2.05 on all 16 logical threads), the vector
    updates and the dot products inside the parallel passes (the products summed by rows or
    blocks in order: deterministic whatever the threads, the rounding changed again):
    0.075 ms an iteration. With the metals' scattering and the frames' middle field in
    parallel (bit for bit), Self-inductance's step 23 → ~6.5 ms, its preview to t = 10
    24.2 → 7.4 s (1.35 time units a second). Y26 1.9e-5, a third realisation.
  - 2026-11-14: the status corrected from "in design (2026-10-26; docs/DARWIN.md)": a
    shipped level has run on it since Self-inductance (DEC-32, 2026-11-02). Nothing else
    changed.

## DEC-14: Round metals: a polygon of walls with the disc's area, the disc's exact background

- **Status:** in use (2026-10-26; tests only so far: V-D6)
- **Area:** physics
- **Choice:** `Lattice::with_disc(center, radius)` cuts a rectangular lattice (its bounding
  square) to a disc: the outline a regular polygon of 96 walls (`DISC_SIDES`) whose area
  is the disc's (vertices at `R √(θ/sin θ)`, θ = 2π/96: 0.036 % beyond the radius), the
  cores centred outside it removed, no carriers put outside it, and the background the
  uniform disc's in closed form (`disc_integrals`), not the polygon's.
- **Purpose:** a conductor with no surface charge under a field about its centre: the skin
  effect against an exact solution (V-D6); later round metals in levels (Corbino disc,
  rotating fields; task 34).
- **Alternatives:** a true circular wall (a new kind of wall in the engine's reflection loop,
  which handles straight segments only); the polygon's own background (the integrals of a
  uniformly charged polygon, a sum over its sides: exact for the walls, but the disc's is
  simpler and the two differ only in slivers 0.002 thick at R = 6, alternating in sign);
  a staircase of rectangles (holes) cut from the square (rough edges at any cost).
- **Where:** `crates/physics/src/lattice.rs` (`with_disc`, `outside`, `disc_integrals`);
  tests `disc_background_is_the_disc`, `disc_lattice_stays_inside`, V-D6 in
  `crates/physics/tests/darwin.rs`.
- **History:**
  - 2026-10-26: introduced for V-D6. With it, a carrier drawn into a core that straddles a
    hole's edge or the outline is put on the core's inner side (it had been pushed outward,
    into the hole or out of the metal); levels have neither, so none changes.

## DEC-15: Build speed: the default linker and no compiler cache (both measured)

- **Status:** decided (2026-10-26)
- **Area:** tooling
- **Choice:** keep the MSVC linker and build without a compiler cache.
- **Purpose:** the owner asked for faster builds (2026-10-26); two established tools were
  measured first.
- **Alternatives (measured on this machine):**
  - `rust-lld` as the linker (`target.x86_64-pc-windows-msvc.linker`): the generator's
    release rebuild after a touched file 12.7 s with either (thin LTO and one codegen unit:
    the time is code generation, not linking); the game's development rebuild 4.8 s with
    MSVC's linker, 4.5 s with `rust-lld`. Changing the linker also recompiles everything once
    (4 min 20 s). Not worth it.
  - `sccache` as `rustc-wrapper`, to share compiled dependencies between worktrees and build
    directories: two release builds of the generator in fresh directories, cold then warm,
    40 s and 37 s with 0 hits out of 92 compiles (the arguments it hashes carry each build
    directory's absolute paths, so another directory never hits without path remapping), and
    the generator's dependencies build in under a minute anyway. Not adopted; uninstalled.
- **Where:** nothing configured (no `.cargo/config.toml`).
- **History:**
  - 2026-10-26: measured and decided. What costs time is the heavy per-level tests, which
    test selection (DEC-16, to come) addresses.

## DEC-16: Tests in two tiers; the heavy ones one per check and level, selected by what they executed

- **Status:** replaced by DEC-50 (since 2026-11-27): the two tiers stay; the heavy tests are one
  per level, selected by their inputs alone, and run once per batch
- **Area:** tooling, tests
- **Choice:** two tiers. The fast tier (every unit and integration test that runs in seconds
  to minutes) runs whole before every commit and in CI (`cargo test --workspace`).
  The heavy tier is one test per check and level in `crates/level/tests/per_level.rs`
  (`golden::`, `repeated::`, `reference::`, `radiation::`, `needs_radiation::<level>`: 521
  tests), data-driven through `libtest-mimic` (`harness = false`) and ignored by default, so
  that any of them runs by name (`-- --ignored <part of a name>`, or nextest's filters), each
  reported as it finishes, four at a time (they share the process's rayon threads;
  `.config/nextest.toml` reserves four threads each). The pass records
  (`level::run_cache::TestPasses`) stay, so an interrupted run resumes; the golden check
  compares a recorded hash with the golden file all the same. `UPDATE_GOLDEN=1` is a mode of
  the same program, writing the file once. Selection: `scripts/affected.py` keeps, for each
  heavy test, the source files its last run executed (LLVM source-based coverage of an
  instrumented build, one process per test) with their hashes, and the inputs that are not
  code (the level's physics, its golden entry, `Cargo.lock`, the toolchain); it runs every
  test whose recorded inputs differ from the working tree's (instrumented, refreshing its
  record) and writes the commit's change note (files changed, what they affect, tests run,
  results). The runs are deterministic, so a test whose inputs are bit for bit unchanged can
  only give its recorded result.
- **Purpose:** the owner (2026-10-26): the per-level checks had grown to ~1.5 h and reran in
  full after any change to the engine's or the levels' code (the pass records are keyed on the
  test program as a whole); test only what a change affects, note per change what it
  affects, and run everything when a bug escapes the selection. Their progress was counted
  per test binary, one of which held an hour of levels ("hangs on one item for several
  hours"): one test per check and level makes it linear.
- **Alternatives:** static selection from the module graph (STARTS-like: cheaper, but trait
  impls, macros and generics make Rust's graph unsafe to under-approximate); a hand-written
  map from level kinds to modules (goes stale silently); selection per crate (cargo's
  granularity: any change to `physics` reruns everything); predictive (learned) selection
  (needs a history this project does not have); Bazel (a migration out of proportion);
  per-level loops inside one test each (the status quo before: correct but coarse and opaque);
  nextest alone without `libtest-mimic` (it runs tests, it cannot make one per level).
- **Full runs:** when a global input changes (the toolchain, `Cargo.lock`, the build profile:
  every record then differs), on request, and when a bug escapes the selected tests (logged
  with the dependency the records missed). No fixed cadence (the owner, 2026-10-26: "every
  few levels" may be superseded by a better alternative). CI checks the golden hashes of one
  level per feature on Linux (T11 across platforms).
- **Where:** `crates/level/tests/per_level.rs`, `.config/nextest.toml`,
  `.github/workflows/ci.yml`, `scripts/affected.py`, `docs/TESTING.md`; CLAUDE.md § Workflow.
- **History:**
  - 2026-10-26: chosen with the owner (Ekstazi, Gligoric et al., ISSTA 2015; Microsoft's Test
    Impact Analysis).
  - 2026-10-27: the per-level tests (from `levels.rs`'s and `determinism.rs`'s loops, bodies
    unchanged); found while testing them that skipping a golden check on its pass record would
    no longer compare the hash with the golden file (a planted wrong entry passed): the
    record now stands in for the computation only.
  - 2026-10-27: the selection (`scripts/affected.py`). Its first rule (a test depends on the
    files it executed, plus those without any code region) missed constants: `reference::`
    reads `level::cost::STEPS_LIMIT` without executing a function of `cost.rs`, as constants
    are folded in at compile time. Replaced by declarations against bodies: a change outside
    the functions' bodies (and in `const fn` bodies) selects every test, a body only the
    tests that executed its file; the unit tests' files are left out (not in the program).
    Measured on two levels (`docs/TESTING.md`): each kind of change selected what it should.
    Coverage costs: with every crate instrumented, 6.5 times the plain build's time on one
    thread (a tube level 38 s against 5.8 s); with the workspace's crates alone
    (`RUSTC_WORKSPACE_WRAPPER`: the dependencies' inner loops, glam's and libm's, without
    counters) 2.5 times (14 s); more on several threads, the counters being shared memory
    (23 s at 4), so each instrumented test gets one thread and the machine's threads run as
    many tests. Two
    platform details: the merge-pool profile pattern `%m` writes nothing on Windows (`%p`
    used), and `libtest-mimic`'s `exit()` skips the exit handlers that write the profile (the
    program returns its exit code instead).
  - 2026-10-27: verdicts and coverage taken apart. The first recording, in chunks by check,
    would have taken about ten hours instead of the one or two estimated: each chunk ended
    with a few metal tube levels running on one instrumented thread each (tens of minutes)
    while the other cores waited, and every selected run would have cost 2.5 times the plain
    one. Now `run` gives the verdicts with the plain program at full speed, then takes the
    coverage, the longest tests first over every core (`--no-coverage` defers it to
    `refresh`); a test whose coverage is older than its verdict depends on every engine file
    until refreshed, which keeps the selection sound.
  - 2026-10-27: `repeated::` takes `golden::`'s coverage. The first finished test of the
    recording, `repeated::109_ohms_law`, took 34 minutes on one instrumented thread (57 times
    its plain run at full speed), putting the whole recording at 3.5 to 4 hours. It computes
    `golden::`'s hash twice on the same level, the runs deterministic, so it executes the
    same files: measured identical on 39 and 99, whose two checks had been recorded
    independently. It now needs only its plain verdict, and its coverage follows its
    source's when both are of the same snapshot (else it runs instrumented).
  - 2026-10-27: the records shared by every checkout, in the main one's
    `target/affected/records.json` (`EM_AFFECTED_RECORDS` to name another): each worktree
    had its own, so a recording made in one (10 h for all the heavy tests' coverage) was
    unknown to the next, which selected every test again. Builds stay per checkout (each
    compiles its own sources). A checkout's own records are read once where the shared file
    is missing. One heavy run at a time (two would lose one's writes). `refresh_coverage.py`
    (and `.cmd`) runs `affected.py run` unattended, keeping Windows awake.
  - 2026-11-03: a `golden::` test's estimate (its order and its hang limit, four times it)
    is at least half its level's `repeated::` plain time. The overnight refresh of 2026-11-02
    killed `golden::125_self_inductance` as hung at 600 s: its plain verdict had taken the
    hash `UPDATE_GOLDEN` recorded (0.2 s, an estimate of 2 s), while the instrumented run
    computes it (`EM_TEST_FULL`; `golden::124`'s took 30 minutes), and the stop interrupted
    the five tests still running (up to 80 minutes in). A plain run that took a pass record
    ("passed before") no longer overwrites the recorded time, and a timeout no longer reports
    "a result that depends on the build".
  - 2026-11-03: the instrumented estimate is the plain time times the level's measured
    slowdown (the highest of its tests' records), and 32 for a level with none, instead of a
    fixed 10. The rerun's Lock-in Hall tests took 27 times their plain runs (9147 s), two
    thirds of their limit. Over the 66 records with both times (plain over 2 s), the
    slowdown is 4–32, alike within a level (`golden::` and `reference::` within 15 %) but not
    by kind: the metal tubes 17–32 (median 27), the vacuum tubes median 5.6, the ion diode 31.
    A factor per kind was considered and dropped, since the ion diode would have kept a 1.27×
    margin. Estimated without their own instrumented time, four tests came within 2–22 %
    (Lock-in Hall 9374 s against 9147, the ion diode 1558 against 1597, the magnetron 371
    against 304, Self-inductance 2199 against 2157).
  - 2026-11-04: records follow a renumbered level by its slug (`all_tests`, `renamed`:
    `check::NN_slug` to the one listed `check::MM_slug`), where they had been dropped; and a
    `repeated::` test without a plain time of its own is estimated at twice its level's
    `golden::` (`plain_seconds`). The Corbino disc, inserted before twelve levels, renamed
    their tests: the run dropped their records, and Wheatstone bridge's `repeated::`
    (about 700 s, twice its `golden::`'s 347), guessed at 120 s, was killed as hung at
    600 s, stopping the job after 115 tests. That run went on with the golden verdicts first.
  - 2026-11-27: a test with no record at all (a new level's) takes the guess by its level's
    kind as its plain estimate, not a tenth of it. Thermal noise's tests were new: its
    `repeated::`, guessed at 120 s (a metal level's 1200 / 10), got the 600 s floor and was
    killed as hung, its `golden::` having taken 552 s; run by name it passed (5081 s beside
    the coverage run). A new metal level's verdicts now get hang limits of 2400 s
    (`golden::`, `reference::`) and 4800 s (`repeated::`).
  - 2026-11-27: declarations followed item by item, and coverage carried over. The owner
    asked why the heavy tests ran for hours after changes that could not affect them. T2
    (two constants and a field in `level/src/cost.rs`, a file none of the 533 tests executes)
    had selected all 533 by the declaration rule: 1 h 30 min of verdicts, then 404
    instrumented runs (about 6 h more, 88 % of it the 15 metal levels'), though nothing a test
    ran had changed. Now a changed declaration selects the tests that executed a file naming
    it, directly or through a declaration naming it (`parse`, `changes`: items hashed one by
    one, the names followed to a fixed point; by identifier, so it over-selects); a change to
    a file's unit tests alone selects nothing; and a test whose verdict is rerun while nothing
    it executed changed (nor its level's file, nor the build) keeps its coverage without an
    instrumented run (`carry_coverage`). T2's 533 instrumented runs carried over in 2 s; the
    records' coverage-time level hashes (`cov_level`, new) were set for that once by hand,
    each level file checked unchanged since `e9e2d13`, before that coverage was taken.
    Measured limit (`prototypes/affected/replay.py`, the month's 20 engine commits with the
    current coverage): 18 selected all 533 under the old rule, 16 under the new (one 293, T2
    none). Coverage is by file, and `level/src/tube/mod.rs`, executed by every test, names
    nearly every tube item; coverage by function would narrow those, at the cost of one full
    instrumented run (proposed to the owner, not built).
  - 2026-11-27: replaced by DEC-50, the owner's criterion of the least total time spent on
    testing. Coverage cost about four times the verdicts it spared (100.5 h instrumented
    against 5.87 test-hours of verdicts, stale in full after most engine changes) and spared
    little (16 of the month's 20 engine commits selected every test); a level's five tests
    computed its runs four times. Now one test per level, its runs computed once, selected by
    the engine's code, the build, its physics and its golden entry, run once per batch.

## DEC-17: A pinned toolchain and CI's hygiene checks

- **Status:** in use (2026-10-26)
- **Area:** tooling
- **Choice:** `rust-toolchain.toml` pins Rust 1.98.1 (with rustfmt, clippy and the LLVM tools
  for coverage), and CI installs that toolchain instead of the moving `stable`. A CI job
  `hygiene` (Linux) runs cargo-deny (`deny.toml`: permissive licences only, the security
  advisories, the sources), cargo-machete (unused dependencies) and the documentation with
  warnings as errors.
- **Purpose:** the owner (2026-10-26): reproducible builds and a CI that checks what matters.
  The golden hashes, the run cache and test selection (DEC-16) assume the compiler does not
  change under them; an upgrade is a deliberate bump followed by every test.
- **Alternatives:** `stable` in CI (results could change with a release, unnoticed until a
  golden hash moved); a nightly pin (needed by nothing here).
- **Where:** `rust-toolchain.toml`, `deny.toml`, `.github/workflows/ci.yml`.
- **History:**
  - 2026-10-26: introduced. cargo-deny found, all through Bevy and egui, a decompression bomb
    in `ruzstd` 0.8 (RUSTSEC-2026-0344; the fix, 0.9.1, needs a Bevy upgrade; the game decodes
    only its own bundled assets) and three unmaintained crates (`paste`, `rustybuzz`,
    `ttf-parser`), ignored with those reasons, and two yanked ones, updated (`yoke-derive`
    0.8.4, `clipboard-win` 5.4.3). cargo-machete found no unused dependency; the documentation
    builds without warnings. CI's test job still runs every per-level check (hours on its
    runners); the per-level harness (DEC-16) makes them selectable and its sampled golden
    hashes on Linux the cross-platform check.

## DEC-18: Engine structure for safety (one force pipeline, a Tube builder, a named Material)

- **Status:** in use (2026-10-26)
- **Area:** code structure (physics, tests)
- **Choice:** (1) the tube step's fields come from one place: `charges_fields` (the trees or
  the direct sums, neither with the backgrounds) and `with_external` (the backgrounds and a
  changing field's induced part) for the push and the display alike, with test
  `trees_and_direct_sums_agree`; (2) `Tube::new(electrodes, softening, dt)` with every
  optional part empty, literals naming only what they set (`..Tube::new(...)`); (3)
  `lattice::Material` names the four numbers of a conductor's make-up in `Lattice::new`;
  (4) the metal tests share `tests/common` (their metal, the small floating electrode, the
  Boltzmann mobility, libm complex helpers on num-complex).
- **Purpose:** the owner (2026-10-26) approved the refactors after this session's bugs:
  the doubled background came from the fields being assembled in two places; the Darwin
  field needed 18 literals edited; nine positional arguments of four alike floats invited
  swaps; the mobility had been copied between test files.
- **Alternatives:** leaving them (each bug class stays possible); a full builder type with a
  method per field for `Tube` (more code than the struct update syntax for the same safety).
- **Where:** `crates/physics/src/tube/` (`fields.rs`: the pipeline; `mod.rs`: `Tube::new`),
  `crates/physics/src/lattice.rs`, `crates/physics/tests/common/mod.rs`.
- **History:**
  - 2026-10-26: done in four commits, each bit for bit (golden hashes of representative
    levels, the shared helpers against the old ones bit for bit). The consistency test's
    threshold came from `tree2d`'s documented truncation (5e-7 a node), after a comment in the
    step claiming ~1e-11 proved wrong (measured 1.2e-8 of the largest field).

## DEC-19: The largest engine files split into modules by concern

- **Status:** in use (2026-10-27)
- **Area:** code structure (physics, level)
- **Choice:** the three largest engine files became directories of modules: the types and
  the main loop stay in the parent (`mod.rs`, `lib.rs`), each concern's methods and helpers
  move to a child module. `physics/src/tube/`: `circuits`, `fields`, `emission`, `metals`,
  `darwin` (`mod.rs` keeps the types, `Tube::new`, `state` and `step`). `level/src/tube/`:
  `frames`, `run`, `sim`, `verdict`, `geometry`, `build`, `verify`, `issues`, `tests`.
  `level/src/`: `geometry`, `placement`, `issues`, `drives`, `fields`, `scenarios`, and the
  unit tests in `tests`, `flight_tests`, `model_tests`. Pure moves: a private item takes
  `pub(super)` (exactly its old visibility: the old module and its descendants), the parent
  re-exports what was public, so every path stays.
- **Purpose:** test selection by coverage (DEC-16) works per file: a test depends on the
  files it executes, so a 4000-line file made every test depend on any change in it. The
  files had also become hard to find one's way in. Approved by the owner (2026-10-26).
- **Alternatives:** selection per function (the coverage maps report line regions, which
  shift with every edit; per-file hashes are robust); new crates (separate compilation would
  help incremental builds, but the level crate's types and methods are interlocked, and a
  crate boundary changes privacy, which a pure move must not).
- **Where:** the directories above. `physics/src/beam.rs` (2850 lines) was left whole: half
  of it is one function, which only a change of code, not a move, could split, and only beam
  levels execute it.
- **History:**
  - 2026-10-27: moved bit for bit (golden hashes of representative levels, the tests); the
    level crate's split made by a mover that lexes Rust (strings, raw strings, chars,
    comments) and checks that the files after hold the lines before.
  - 2026-10-27: the game's three largest files too, by the same mover: `ui.rs` (3986 lines)
    into `ui/` (`format`, `tooltips`, `labels`, `results`, `controls`, `views`, `plots`,
    `tests`; the 1300-line `contents` stays whole in `mod.rs`: splitting a function is a
    change of code, not a move), `level_editor.rs` (3500) into `level_editor/` (`inputs`,
    `circuits`, `shots`, `bodies`, `tube`, `limits`, `check`, `tests`), `main.rs` (2739,
    now 983) with `capture`, `keys`, `maps`, `physics_sync`, `tube_views`, `camera`,
    `metal_maps` beside it.

## DEC-20: The level designs as a package by arc

- **Status:** in use (2026-10-27)
- **Area:** code structure (level designs)
- **Choice:** `scripts/levels.py` (4858 lines) became the package `scripts/designs/`:
  `common` (units, particles, elements, `Auto` detectors, helpers, running the generator),
  one module per group of arcs (`charges`, `fields`, `matter`, `instruments`, `jackson`,
  `components`), `curriculum` (`ARCS`, `LEVELS`) and `build` (detector placement, solving
  and checking references, writing levels and their texts, the formulas). `scripts/levels.py`
  stays the entry point, with its commands unchanged. Statements moved whole with their
  comments; each module's imports were computed from its global names (Python's `symtable`,
  exact about scopes). Three deliberate edits: `ROOT` one directory up, `run_generator` into
  `common` (two arcs call it), and the real instruments' one use of `LEVELS` imported in its
  function (the curriculum imports that module).
- **Purpose:** approved by the owner (2026-10-26) with the other refactors: one arc's design
  is found and edited in its own file, and a change to one arc reads as such in a diff.
- **Alternatives:** star imports between the modules (shorter, but hides where a helper comes
  from); one module per level (126 files for designs that share helpers by arc).
- **Where:** `scripts/designs/`, `scripts/levels.py`.
- **History:**
  - 2026-10-27: every level built by the old module and by the package (text-only, nothing
    run) and compared in full: 126 alike, the 15 arcs alike; `python scripts/levels.py --text`
    rewrote no level file and rendered the 95 formulas identically; every module's global
    names resolve.

## DEC-21: The scripts type-checked and tested

- **Status:** in use (2026-10-27)
- **Area:** tooling (Python scripts)
- **Choice:** `python -m mypy` (`mypy.ini`: mypy's defaults, which check the bodies of
  annotated functions; imports resolved from `scripts/`) and `python -m pytest` (`pytest.ini`,
  tests in `scripts/tests/`) on every script, locally and in CI's `python` job. The tests cover
  what could go wrong silently: `affected.py`'s view of Rust (a body against declarations,
  `const fn`, comments and layout, braces in strings and chars, lifetimes, nested comments,
  every engine file parsing) and the designs (each builds without running anything, the
  built files follow the curriculum's order, `curriculum.json` is current).
- **Purpose:** approved by the owner (2026-10-26) with the other improvements: the scripts
  had grown to 9300 lines (the levels' single source of truth among them) with no checks, and
  the test selection now depends on one of them.
- **Alternatives:** strict mypy (thousands of annotations to add to designs that are data);
  pyright (equivalent here, one more tool); ruff for style (not asked; the code is consistent).
- **Where:** `mypy.ini`, `pytest.ini`, `scripts/tests/`, `.github/workflows/ci.yml`.
- **History:**
  - 2026-10-27: mypy found five things, none a bug: three missing annotations in
    `gen_dop853_coefficients.py` (its output could not be regenerated to compare: the source's
    server refused the download; the edits are annotations and an assert on a match every
    coefficient name makes), a reused exception variable's name in `level_docs.py`, and
    `ARCS`'s type, now written out.

## DEC-22: Measured values written into the documents by the tests that measure them

- **Status:** in use (2026-10-27), for V-D5 and V-D6 first
- **Area:** documentation, tests
- **Choice:** a test records each number a document quotes (`measured(id, value, digits)`,
  `crates/physics/tests/common`: the value to its significant digits in `target/measured/<id>`);
  the document marks the quote, `<!--m:<id>-->0.027<!--/m-->` (invisible on GitHub and in the
  PDF); `python scripts/measured.py update` writes the recorded values in, `check` lists the
  quotes that differ. The prose around the numbers stays written by hand.
- **Purpose:** approved by the owner (2026-10-26) with the other improvements: the numbers in
  PHYSICS.md's tables were copied from test output by hand, and drifted (this session's V-D5
  and V-D6 rows were rewritten twice as the method changed).
- **Alternatives:** generating whole tables (the rows' setups and references are prose that
  no test knows); the tests asserting the documented numbers (a test would then fail on a
  documentation lag, not on physics); splitting PHYSICS.md into chapters (proposed with this;
  not done: 325 references cite its sections by number from the code and documents, and a
  generated PHYSICS.md would stop being the source the rules name).
- **Where:** `scripts/measured.py`, `crates/physics/tests/common/mod.rs` (`measured`,
  `significant`), the markers in PHYSICS.md (§2.12: V-D5, V-D6), `scripts/tests/test_measured.py`.
- **History:**
  - 2026-10-27: introduced on V-D5 and V-D6; the other tables move over as their tests are
    next run.

## DEC-23: Long runs of independent items under one controllable runner

- **Status:** in use (2026-10-27)
- **Area:** tooling
- **Choice:** `scripts/runner.py`, a library and a command line for any run of independent
  items (tests, scans, design runs): each item its own process, N at a time; a ledger per job
  (`target/progress/<job>.ledger.jsonl`) taking each outcome as it comes, keyed by the item's
  fingerprint (its command and the contents of its declared inputs); controls while it runs
  (`runner.py ctl <job> pause|resume|stop|skip ITEM|jobs N`); an item past four times its
  expected time is hung: by default the job stops there (the next items may hang too), the
  incident log names the item, its time against its limit and its output's end; run again
  after the fix, the stopping item runs first, finished items whose fingerprint still matches
  are not rerun, and those the fix changed are; `state --save/--load` keeps and restores a
  ledger. `affected.py` runs its tests through it (jobs `affected-verdicts`,
  `affected-coverage`; its coverage records, finer than file hashes, stay its validity);
  `progress.py` shows its jobs as its own.
- **Purpose:** the owner (2026-10-27): a run where one item hangs or fails had to be killed
  whole and redone (this session's recordings twice); skip, pause, resume, save and load at run
  time, nothing finished lost, a hang stopping the run with a record of where, and the reruns
  after a fix redoing only what the fix affects; reusable for anything new of this kind.
- **Alternatives:** nextest alone (per-test processes and timeouts, but no ledger across runs
  nor validity by inputs, and tests only); GNU parallel and job queues (not on this Windows
  machine, no fingerprints); a skip that goes on past a hang by default (the owner: the next
  items may hang too, wasted time).
- **Where:** `scripts/runner.py`, `scripts/tests/test_runner.py`, `scripts/affected.py`;
  docs/PROGRESS.md; CLAUDE.md (long computations).
- **History:**
  - 2026-10-27: introduced, a hang stopping the job by default (the owner's revision of a first
    design that skipped it and went on).
  - 2026-11-05: items timed by the machine's awake time (`runner.awake`: Windows' unbiased
    interrupt time), no longer the wall clock; `progress.py run` and `chain` keep Windows from
    sleeping when idle unless `--allow-sleep` (until now only `refresh_coverage.py` did). The
    machine slept from 04:02 to 10:44 ("Application API", the system log) during a coverage
    refresh launched by `progress.py chain`: on waking, the wall clock put
    `reference::113_positive_carriers` at 29 031 s against its limit of 20 876 s, and the
    stop interrupted its 15 neighbours after up to 9.4 h each. A sleep the user asks for
    still happens; it no longer counts as a hang, nor in the recorded times that set the
    limits.
  - 2026-11-27: `affected.py` runs one job, `affected` (the coverage job went with the
    coverage, DEC-50), its items sorted the longest first (the runner keeps the order it is
    given: the first run of the merged tests, in name order, left the metal levels to the
    end).

## DEC-24: A carrier's impulses carry its own inductance on the grid

- **Status:** superseded by DEC-25 (2026-10-27)
- **Area:** physics, numerics (the self-field, DEC-13)
- **Choice:** when a collision or a wall changes a carrier's velocity by Δv, its canonical
  velocity takes `Δu = Δv + q(q/m) g Δv`, `g` the 2×2 self-response of the field solver at the
  carrier (its own vector potential per unit of its canonical current, through the deposit's
  and the interpolation's stencil, screened by the other carriers): so its next velocity,
  `u − (q/m)A`, has the jump whole. `g` comes from two solves per metal at its carriers'
  response per area (a unit current on one x-edge and one y-edge at the grid's centre), read
  at any carrier by translation (`darwin2d::SelfResponse`, held in `TubeState::self_response`).
- **Purpose:** with `Δu = Δv` the solve realised only `(I + q(q/m)g)⁻¹ Δv`, and each jump lost
  `½q²Δv·gΔv` to the macroparticle's own field: a self-energy of the macroparticle (its charge
  that of many electrons, which jump independently) that the electrons do not have. The
  walled disc of Y25 lost 14.6 % of the field's energy per time unit, the carriers ~2 % of
  their kinetic energy, and the lattice's heat was not the Joule heat. In a one-carrier model of
  the solver's functional the energy is `(m + q²g)v²/2`, which the corrected reversal keeps.
- **Alternatives:** removing each carrier's own field from its velocity (`v = u − (q/m)(A −
  A_self)`: breaks the scheme's variational structure, whose energy the tests check); a solve
  per carrier for an exact `g` (thousands a step); the bulk `β` including the carrier's own
  (taken: its share of the screening over a skin depth is ~0.5 %).
- **Where:** `crates/physics/src/darwin2d.rs` (`SelfResponse`, `Darwin2d::self_response`),
  `crates/physics/src/tube/metals.rs` (`scatter`), `crates/physics/src/tube/mod.rs` (`state`);
  tests `self_response_matches_a_direct_solve`, Y25; PHYSICS.md §2.12.
- **History:**
  - 2026-10-27: Y25's walled disc 14.6 % → 4.6 % of U per time unit, the closed disc 3.5 % →
    2.1 % (its core collisions too). What remains fits `α dt + β/N` (α ≈ 82 % of U per time per
    unit dt, β ≈ 720 % from ~2800): the step's first-order error now dominates at dt 0.02, so
    Y25's criterion of 1.6× with four times the carriers became 1.6× with the step halved as
    well (measured 2.41×).
  - 2026-10-27: a particle given off (a contact's carrier, an emitter's electron) carries its
    own inductance from the start too, `u = v + q(q/m) g v + (q/m)A` (its metal's g, else the
    vacuum's, a third solve with β = 0; the kernels made before the metals are filled): its
    current appears at once as an impulse's. Found by the heat a strip with its supply off
    booked under the self-field (−6 to −12 per time unit against −3 without), which it
    reduced only partly: an excess of ~3–5, `∝ 1/c²`, not following the step, remains
    unexplained (PHYSICS.md §2.12). Y25 2.3 % and 0.95 % refined (2.7×), walled 4.5 %.
  - 2026-10-27: superseded by DEC-25. The kernel's uniform medium screens a carrier's field
    everywhere, but a metal ends at its edges: against direct solves with the carriers' own
    response, the true `g` is 1.13 times the kernel's on average in Y25's disc at c = 3 (1.25
    at its rim, 1.05 at its centre; 1.07 at c = 10). Each collision lost the difference: the
    disc with its cores lost 5.1e-3 of its kinetic energy per time unit, a loss linear in a
    factor on `g` and zero at 1.13, and Ohm's law's strip at rest booked −8.4 of heat per time
    unit at c = 3 against −3.3 without the self-field, the excess the last entry had left
    unexplained. A kernel for the actual medium would depend on the position (hundreds of
    solves per metal) and still miss the carriers' own fluctuations.

## DEC-25: A velocity set at once enters the next field solve as a fixed current

- **Status:** in use (2026-10-27)
- **Area:** physics, numerics (the self-field, DEC-13)
- **Choice:** each particle records what set its velocity since the last solve
  (`TubeState::set`, `VelocitySet`): nothing, given off (a contact's carrier, an emitter's
  electron, a metal's carriers at the start), or a jump Δv (a collision, a wall), its `u` kept
  from before it. The next solve takes such a particle's current fixed, without its response
  `q²/m`, the other carriers responding to it, and sets its `u` from the solution,
  `u = v + (q/m)A(x)`: a given-off one at the velocity it was given; a jumped one at the
  velocity it would have had without the jump, `u − (q/m)A⁽⁰⁾`, plus the jump, `A⁽⁰⁾` from a
  first solve with every carrier responding (`darwin_step`: two solves in a step with any
  jump).
- **Purpose:** a velocity jump realised exactly, the induction kept. On the grid a carrier's
  own field acts as an inductance: a change of `u` moves `v = u − (q/m)A` by only
  `(I + q(q/m)g)⁻¹` of it, and the part not realised is energy lost to the macroparticle's own
  field, a self-energy the electrons it stands for do not have. Fixing the current realises the
  jump to the solve's tolerance, with the real medium's screening (its edges, the carriers'
  own fluctuations); the first solve gives the jumped particle the induction of the other
  carriers' changing current (an inductor's back-EMF) as every carrier feels it. The disc of
  Y26 with its cores keeps its energy and booked heat within 7.4e-4 of its kinetic energy per
  time unit at dt 0.02 (5.1e-3 with DEC-24's kernel), Y25's drift no longer depends on the
  carriers' count (the walled disc 0.19 %, 4.5 % before), V-D5's L/R by the phases is +4.6 %
  of the one by the energy, its R the same with and without the self-field within 0.5 %
  (5.6 % before), and Ohm's law's strip at rest books the same heat with the self-field as
  without, within the runs' spread.
- **Alternatives:** DEC-24's uniform medium's kernel (13 % short at a metal's edges); a kernel
  for each metal's actual medium (position-dependent: hundreds of solves per metal, and still
  blind to the fluctuations); a first-order (Born) correction of the uniform kernel for the
  medium's edges (approximate where the correction is large); the fixed current at the drawn
  velocity alone, one solve (measured: the jumped particles miss a step of induction, a
  fraction `ν dt` at every step, and V-D5's inductance by the phases came out 13.1 % low);
  that with the induction of the particle's last step added, the change of A along its path
  (free, but the change holds its own field's, which varies as it crosses the cells: Y26
  failed, 1.5e-3). The cost: a second solve as long as the first (13 and 14 iterations to
  1e-10), the self-field's time doubled (Ohm's law's strip at c = 3: 92 s for 20 time units
  against 50 s with one solve, 7 s without the self-field); to be won back in the solver
  (its tolerance, its preconditioner).
- **Where:** `crates/physics/src/tube/darwin.rs` (`darwin_step`, `deposit`),
  `crates/physics/src/tube/metals.rs` (`scatter`), `crates/physics/src/tube/emission.rs`
  (`add`), `crates/physics/src/tube/mod.rs` (`VelocitySet`, `TubeState::set`); tests Y25, Y26,
  V-D5; PHYSICS.md §2.12.
- **History:**
  - 2026-10-27: chosen, replacing DEC-24; `darwin2d::SelfResponse` and its test removed. The
    one-solve form came first and V-D5 found its missing induction; the two-solve form
    replaced it before the commit.
  - 2026-10-27: the solve's tolerance kept at 1e-10. At 1e-6 the two solves take 8–9
    iterations against 13–14, and Y21–Y26 do not change (nor at 1e-4), but V-D5's driven ring
    fails: its R with the self-field 1.195 times the one without, its magnitudes 1.137 times
    its phases', its heat/work 1.095 times (bounds 15 %, 5 %, 5 %; 1.005, 0.959, 0.984 at
    1e-10). The relative residual weighs the ring's large-scale current little against its
    error. The second solve's time is to be won back by a preconditioner with the carriers'
    screening (#55).
  - 2026-10-27: nor a preconditioner with the carriers' screening: a uniform `β̄`
    (`μ₀/(λ(λ + μ₀β̄))`, from half to eight times the grid's mean β) takes 14.5 to 21.4
    iterations against the vacuum's 13.5 (Y26's disc). The time is in each iteration's own
    cost (#55).

## DEC-26: Leads and straps routed as circuit wiring, the level's geometry

- **Status:** in use (2026-10-27)
- **Area:** display, the tube field (`tube_em`), level geometry
- **Choice:** every lead (the path of an electrode's circuit current, from its enclosing
  grounded ring or the board's border) and every strap (between a floating circuit's
  electrodes) is routed once per placement by `level::leads` (`Level::tube_leads`, carried by
  `TubeRun::leads`): on a grid half a cell apart over the board, a shortest-path search in
  whole steps where a bend costs 4, a stub meeting its surface on a slant 2, each step off a
  box's face's middle 1 and a node another wire took 60 (a box met on its face, never at a
  corner); a node within 0.3 of an electrode or a metal is closed to every wire but those
  ending on it; straps first, then the leads, the shortest first; integer costs and ties by
  index (deterministic). `tube_em` drives the leads' currents along these polylines (each end
  snapped to a node of its metal); the game draws leads and straps in every view, beads on the
  leads in the magnetic and energy-flow maps.
- **Purpose:** the owner (2026-10-27): the cables were drawn only in the magnetic and energy
  views; they should be drawn throughout, not overlap, and run along x and y with right-angle
  bends unless there is a reason otherwise, as in circuit diagrams. One routing for the field
  and the drawing keeps the wire drawn the one whose current the field shows.
- **Alternatives:** the straight shortest segment (before: drawn only where the field ran,
  lines at any angle, crossing one another); a channel or visibility-graph router (finer on
  crowded boards, much more code; the grid search wires every shipped level without a shared
  node in under 10 ms); routing in the game alone (the field would carry the currents along
  other paths than those drawn).
- **Where:** `crates/level/src/leads.rs` (tests in `leads/tests.rs`:
  `every_shipped_tube_level_is_wired`, `a_free_electrode_gets_a_straight_lead`,
  `leads_go_round_what_is_in_the_way`), `crates/level/src/tube_em.rs`,
  `crates/game/src/draw.rs` (`draw_leads`, `draw_straps`), `crates/game/src/legend.rs`.
- **History:**
  - 2026-10-27: chosen. The first tie-break (by index) put Magnetron's antenna feed half a
    node off its axis, slanted onto the ring and the rod (`magnetron_feed_field_is_smooth`
    found the field's jump off the line it reads across): the slant's cost now keeps a wire
    on a round electrode's axis where it can. The first captures showed leads meeting boxes
    at their corners and running on along their edges (Positive carriers' end contacts'
    leads continued the strips' bottom edges across the board, one line with them): a wire
    now meets a box's face clear of its corners (by the clearance, or half a face shorter
    than twice that) and pays a step for every grid step off the face's middle.
  - 2026-10-28: the beads in every view (the owner: the leads were shown in every view but
    without the charge moving through them, as the magnetic and energy maps show it). The
    leads' charge accounting moved out of `TubeEm` into `LeadAccounts`, shared by the field
    (bit for bit as before) and `LeadFlow`, which reckons each lead's charge frame by frame
    without the field, as far as the playback has reached; the field maps keep the field's
    own currents, in step with the field they show.

## DEC-27: The leads' circuits under the self-field, closed along the envelope

- **Status:** in use (2026-10-27)
- **Area:** physics (the tube engine's circuits and the Darwin field), level geometry, display
- **Choice:** with the carriers' own field, every electrode with a lead from the border and a
  supply to ground is a circuit node whose branch runs through the supply (its circuit, or
  its fixed potential as an ideal source) and along the lead; the lead's current is a source
  of the field, and the field's EMF along the lead, `−dΛ/dt`, `Λ = ∫ A·dl`, is in the branch's
  trapezoidal equation: the leads' own inductances `Mᵢⱼ` (one solve per lead at the start,
  the metals' carriers screening as in the steps' solves) implicit with the circuits, the
  rest of the flux along each lead (the carriers' currents') from the last solve, a step
  behind (`physics::tube` `leads.rs`). Every circuit is closed: each lead returns along the
  grounded envelope's inner face, the shorter way round, to a ground terminal below the
  middle of the board's lower edge (`LeadPlan::ground`, `returns`, `circuit_paths`), drawn
  with a ground symbol and in the legend. A lead from a ring, a circuit between two
  electrodes and a strap are refused with the self-field until modelled.
- **Purpose:** DARWIN.md §2.3 and step 4 (the owner's "how the whole circuit works at once and
  what field it emits", 2026-10-26): a circuit's inductance from its geometry, its leads'
  field acting on the carriers and theirs on it. The closure is what makes that inductance
  physical: an open lead's current comes from nowhere, its field falls as 1/r and its
  energy grows with the log of the grid's frame's distance (16.5 in a frame 6 away, 148 at
  50, for the same lead), so a circuit closed only through infinity (Ohm's law's leads from
  opposite sides) would have had a numerical parameter for its inductance. The envelope is
  the electrostatics' ground already (every tube level's, `ENVELOPE_MARGIN`), so the return
  runs where the ground conductor is.
- **Alternatives:** open leads (the display's convention, `tube_em`; box-dependent, above);
  the EMF explicit from the last steps (unstable: a loop's L/R of ~100 against a step of
  0.01); the carriers' flux implicit too (a joint solve of the circuits and the field,
  coupling the dense node system to the conjugate gradients; Y27 shows the lag's cost
  unmeasurable, 0.004 % of the field's energy per time unit); the leads to one common terminal
  routed by the router (tidier loops, but the routing of every level changes; the returns
  keep DEC-26's leads as they are); the return along the board's edge rather than the
  envelope (half a cell inside the conductor that carries it); a perfectly conducting
  boundary for the field at the board's edge (the solver's sine transforms need the frame's
  `χ = 0, B_z = 0`).
- **Where:** `crates/physics/src/tube/leads.rs` (tests there: `two_leads_make_the_loop_inductance`
  against `scripts/wolfram/d8_two_leads.wls`, `leads_inductance_is_the_field_energy`,
  `a_lead_makes_an_rlc_circuit`, `a_lead_lc_keeps_its_energy_and_runs_back`,
  `a_lead_field_is_odd_under_a_mirror`), `tube/circuits.rs`, `tube/darwin.rs`;
  `crates/physics/tests/darwin.rs` (Y27); `crates/level/src/leads.rs` (`border_path`,
  `returns`, `circuit_paths`; tests `returns_go_round_the_border_the_short_way`,
  `self_field_circuits_return_to_the_ground_terminal`), `tube/build.rs`, `tube/issues.rs`
  (test `self_field_tube_takes_the_paths`); `crates/game/src/draw.rs` (`draw_returns`),
  `legend.rs`.
- **History:**
  - 2026-10-27: chosen. Y27's first setup had no envelope and ran away (both electrodes'
    potentials falling as their currents rose: the open world's negative capacitance for
    a common charge, OP-1); with the envelope every level has, it held.
  - 2026-10-28: approved by the owner ("whatever is more accurate"): the closure is the
    accurate one, a circuit's inductance then the drawn loop's (two leads' within 0.52 % of
    the closed form), not the grid's frame's distance.

## DEC-28: Ring-shaped metals in the level format: one rectangular hole

- **Status:** in use (2026-10-28)
- **Area:** level format, level geometry, display
- **Choice:** a tube level's metal may have one rectangular hole (`MetalSpec::hole`: two grid
  corners inside the metal, walls at least a cell wide), built as the physics' ring
  (`Lattice::with_hole`): the cores drawn over the whole rectangle at its density and those
  centred in the hole removed, the carriers counted from the conductor's area alone. The
  mean free path rule and the contacts' neutral layer take the thinnest wall; contacts lie
  along the outer sides; another metal may lie wholly in the hole, but no electrode,
  projectile or free charge. Cuts belong to the metal whose conductor holds their middle, and
  reach past a hole's edge as past the outer one. The leads' router keeps the whole rectangle
  as its obstacle (nothing in a hole has a lead). The display (`MetalView::hole`) builds the
  background wall by wall (`pieces`), counts each map cell's conductor only (`cell_area`),
  draws the hole's outline and no drift chevrons on a ring.
- **Purpose:** the Transformer level (V-D7's nested rings) and any inductor's turn in a level
  (docs/DRUDE.md Phase 2, "ring shapes"; the handoff's task #34); the physics had rings
  since the Darwin stage, the format did not.
- **Alternatives:** several holes per metal (no level needs them; the walls' decomposition
  into rectangles, `pieces`, is then a general one); a ring as four strip metals touching at
  the corners (four lattices, carriers unable to pass between them: not one conductor);
  round rings (`Lattice::with_disc` with a hole: the board's grid and the cells are
  rectangular, and nothing asks for one); electrodes in a hole (a contact on a ring's inner
  side, a rod inside a ring): its lead would have to cross the ring, which the router cannot
  and the self-field's circuits do not model (DEC-27), so refused until a level needs it.
- **Where:** `crates/level/src/tube/mod.rs` (`MetalSpec::hole`, `MetalView::hole`),
  `geometry.rs` (`metal_hole`, `metal_width`, `metal_area`, `metal_holds`, `cut_metal`),
  `build.rs`, `issues.rs`, `frames.rs` (`MetalView::{holds, pieces, cell_area,
  background_at}`), `run.rs`, `tube_em.rs`, `solve.rs` (cuts across a ring's walls);
  `crates/game/src/level_editor/{tube,check}.rs`, `draw.rs`, `legend.rs`, `potential.rs`,
  `metal_maps.rs`, `tube_views.rs`, `inspect.rs`, `probe.rs`, `scales.rs`; tests
  `rings_circulate`, `ring_setup_rules` (`crates/level/tests/tubes.rs`),
  `ring_holes_are_editable` (the editor), `scripts/pairs.py` `tube_ring`.
- **History:**
  - 2026-10-28: chosen. Found in testing it: a cut does not open a ring at the levels'
    frequencies. The cut ring is a capacitor (the slit's faces screening lengths apart,
    ~0.2 per unit length, and its two arms facing each other across the hole and round the
    outside, a few tenths) in series with its resistance (~85): at ω = 0.125 it passes the
    closed ring's current (measured 103 %, no carrier crossing the cut; test
    `rings_circulate`, PHYSICS.md §2.11 *Rings*). A slit opens
    a ring only where `ωP/(4πσd) ≪ 1`: the levels' metals (`4πσ ≈ 3`) conduct only a few
    times faster than their drives swing, so neither a cut nor a gap of a unit or two opens a
    turn at a level's frequencies, and a transformer level cannot use a cut to open its
    secondary.
  - 2026-11-04: contacts on a ring's inner side, the part of DRUDE.md Phase 2 item 3 left
    out (an electrode in the hole had been refused): DEC-40.

## DEC-29: The README's screenshots taken by the game's capture mode, stored as WebP

- **Status:** in use (since 2026-11-02)
- **Area:** tools
- **Choice:** `scripts/readme_shots.py` opens each pictured level (named by slug) with its
  reference placement in the game's capture mode (`EM_CAPTURE`, `EM_WAIT=1`, the editor's
  cursor parked on node 0,0 by `EM_CURSOR`), and ImageMagick writes each window as
  `docs/screenshots/<name>.webp` (quality 90, method 6). Six levels across the arcs:
  hemispherical analyzer, synchrotron light, calutron at full current, klystron, magnetron,
  magnetoresistance.
- **Purpose:** the README shows what the game looks like, and the pictures can be retaken
  in one command whenever the interface changes.
- **Alternatives:** PNG (lossless, but 0.3–0.8 MB a shot, four times the WebP, and every
  retake adds that to the history); JPEG (not tried: WebP is smaller at the same quality,
  and GitHub shows both); screenshots taken by hand (not reproducible, and the cursor sat in the board's
  middle).
- **Where:** `scripts/readme_shots.py`, `crates/game/src/capture.rs` (`EM_CURSOR`),
  `docs/screenshots/`, `README.md`.
- **History:**
  - 2026-11-02: chosen. At 1400 × 860 the six WebP files total 0.87 MB against 3.4 MB as
    PNG, and they cannot be told from the PNGs at full size.

## DEC-30: A power supply's frequency on a logarithmic slider

- **Status:** in use (since 2026-11-02)
- **Area:** level format, interface, tools
- **Choice:** a level may list frequencies (`Limits::supply_omegas`, positive); every player
  supply whose target a sine drives (a tube circuit on a tunable electrode, an electrode's
  or a driven coil's drive, a swinging solenoid: `Level::supply_source`) then has a second
  slider, logarithmic over the list's range (`Level::supply_frequencies`), stored in the
  supply's `Element::omega` (`None`: the sine's own ω, where the slider starts). One rule
  applies the supply everywhere: `Source::supplied` (level and frequency),
  `TubeCircuit::source_with` (with `supply_offset`, the offset and the frequency), the
  solenoid's wave. The slider rule (the owner, 2026-11-02): no reference frequency within
  5 % of the slider's logarithmic length from either end or its middle
  (`slider_ranges_hide_the_answer`, `common.py` `omega_slider`/`guessable_omega`);
  `generator window --omega` scans a supply's frequency in equal logarithmic steps; the
  solver and `analyze` try the listed frequencies. The EM field's grid takes the sliders' top
  frequency (`tube_em::fastest_frequency`), so that it does not move with the slider.
- **Purpose:** DRUDE.md Phase 2 item 2: AC levels whose answer is a frequency (the
  carriers' inertia at ωτ ≈ 1, a tank's resonance, the plasma frequency) and the
  Transformer's second control (its secondary screens the primary as `ωL₂/R₂` grows).
- **Alternatives:** a linear slider from 0 (DC at its start, as the potentials' halves; but
  the physics goes by ratios, ωτ and ωL/R over a decade or two, which a linear slider
  crowds into its first tenth); a linear slider between two positive frequencies (the same
  crowding); a frequency as a separate element kind (a second element on the same node,
  with its own placement rules, for what is one supply's setting); the frequency in the
  level's own sine, edited by the level only (no player control).
- **Where:** `crates/level/src/lib.rs` (`Limits::supply_omegas`, `Source::with_omega`,
  `Source::supplied`, `log_slider_value`, `log_slider_position`), `placement.rs`
  (`supply_source`, `supply_frequencies`, `check_supplies`), `issues.rs` (positive,
  set on a sine, the sine's own ω on its slider), `drives.rs`, `tube/build.rs`,
  `tube/mod.rs` (`TubeCircuit::source_with`), `tube_em.rs`, `solve.rs`, `analysis.rs`;
  `crates/generator/src/main.rs` (`window --omega`); `crates/game/src/ui/controls.rs`
  (the slider), `editor.rs` (`supply_omega`, `set_supply_omega`), `inspect.rs`,
  `level_editor/{limits,check}.rs`, `sandbox.rs`; tests `crates/level/tests/frequency.rs`,
  `slider_ranges_hide_the_answer`; `scripts/designs/common.py`; `scripts/pairs.py`
  `tube_tuned`.
- **History:**
  - 2026-11-02: chosen (the owner chose the logarithmic slider). A frequency set on the
    slider runs bit for bit as the same frequency written into the level's sine (Rectifier,
    Triode with `supply_offset`, Eddy currents' solenoid). The AC response through a
    level's metal against D2's Boltzmann mobility did not meet its 5 % (DRUDE.md
    Progress, 2026-11-02): left open, not committed as a test.
  - 2026-11-02: extended: a supply that sets only a frequency (`Level::frequency_only`): a
    player's swinging solenoid whose level lists no fields but frequencies. On, the sine's
    own amplitude at the supply's ω; off, the level's `b_z` (every shipped solenoid's is 0,
    now asserted by `switched_off_supplies_drive_nothing`); its value 0. For the
    self-inductance introduction (the owner: B₀ fixed, ω on the slider). Electrodes and
    coils have none: their sources run with the supply off (DEC-12). Test
    `a_frequency_only_supply_sets_the_swings_frequency` (bit for bit a supply setting the
    same amplitude and frequency; off, no field).

## DEC-31: With the self-field, a heat goal averages over whole half-swings of the drive

- **Status:** in use (since 2026-11-02)
- **Area:** physics measures, levels
- **Choice:** in a level with the carriers' own field (`speed_of_light`) and a swinging
  drive, a heat goal's mean is taken from its window's start over as many whole half-periods
  `π/ω` of the actual drive (the player's frequency, DEC-30) as fit before its end
  (`HeatGoal::window`, used by `TubeSim::heat_goals`); a window shorter than one half-period
  stays as it is. Without the self-field the window is the level's.
- **Purpose:** the drive's work on a ring swings at 2ω round its mean, by up to
  `√(1 + (ωL/R)²)` times it (the energy its own field stores and returns), and a part of a
  half-period leaves up to `√(1 + (ωL/R)²)/(ωT)` of the heat in the mean: the
  self-inductance ring's heat wobbled by ±20 % from one frequency to the next over a window
  of 16, which no goal could pin. Whole half-swings average a steady state exactly.
- **Alternatives:** long windows (a factor 10 in run time for 2 %); the window rounded by the
  level's designer for one frequency (the player's frequency moves); subtracting the
  self-field's energy change (the whole board's: no share per metal, and the carriers'
  kinetic part left, `L_k/L` ~10 %); rounding without the self-field too (the stored energy
  is small there, and Eddy currents' and laminations' verdicts would move for nothing).
- **Where:** `crates/level/src/tube/mod.rs` (`HeatGoal::window`), `tube/sim.rs`
  (`heat_goals`); the results panel's hover text; PHYSICS.md §2.12 (*Heat goals*).
- **History:**
  - 2026-11-02: chosen with the self-inductance introduction.

## DEC-32: Self-inductance, the AC arc's introduction to the carriers' own field

- **Status:** in use (since 2026-11-02)
- **Area:** level design
- **Choice:** a closed metal ring 20 × 20 with walls 2 (a one-turn solenoid along z) alone in
  the player's solenoid, which swings at a fixed amplitude (B₀ 0.45); the player's supply
  sets only the frequency (DEC-30's frequency-only supply), on a logarithmic slider
  0.03–3. The ring's heat grows as ω² until `ωL/R` ≈ 1 (L/R ≈ 1.4), then levels off as its
  own field cancels the drive's in its hole. The goal (heat 360–650 over t = 4–24, whole
  half-swings, DEC-31) sits at the bend, where the heat is about half what ω² from slow
  swings predicts: the answer ω ≈ 0.67. The metal: density 60 (30 times the other levels'),
  ℓ 0.5, thermal speed 2, 35 carriers per area; c = 24; the step 0.0072.
- **Purpose:** the owner (2026-11-02): an introduction before the Transformer, the first level
  with the carriers' own field and a frequency slider. The parameters follow from three
  conditions: the inertial skin depth `c/ω_p` over three of the self-field's cells (0.87;
  `L/R = τ(Aw/P)/(c/ω_p)²` then fixes the bend near 0.7), `ω_p dt` ≤ 0.2, and c/ω about the
  board at the answer (the Darwin limit's condition, stretched: the level says so). The
  owner asked for faster runs: a preview ~75 s against ~6 min for the first candidate
  (c 7.3, the bend at 0.2), whose answer needed windows three times longer.
- **Alternatives:** the goal on the plateau (too flat: a preview's ±5–8 % spans the plateau
  from ω 1.2 to the slider's top, which the slider rule forbids); on the steep rise below
  the bend (pinned, but no inductance in play); the first candidate (density 20, c 7.3: valid
  Darwin limit at its bend, but ~6 min previews and an under-resolved `c/ω_p` 0.46); a
  smaller ring (`ωτ` near 1 at the bend: the carriers' inertia, not the ring's inductance,
  would set the curve); B₀ 0.15 (the previews scattered ±15 %: the thermal current's work
  against the drive grows as B₀, the heat as B₀², so the interval came out 3.8 %; at 0.45 the
  carriers' drift is still ~6 % of their thermal speed at the bend, and above it the ring's
  own field cancels most of the drive).
- **Where:** `scripts/designs/components.py` (`self_inductance`), `scripts/reality.py`,
  `crates/game/src/scales.rs` (`self_field_lines`: `ωL/R`, the skin depth, the board
  against c/ω); `prototypes/inductance/` (the scans, `eddy2d.py`).
- **History:**
  - 2026-11-02: chosen. Verified 490 ± 46 (preview 521) at ω 0.67; ω solves on 0.58–0.8
    verified, 0.52 and 0.9 uncertain (7.0–10 % of the slider), 409 at 0.58 and 597 at 0.8
    against the exact curve's ~414 and ~579. At B₀ 0.15 with the goal 45–65 the reference
    was uncertain (56.4 ± 9.4), with 40–72 the interval 3.8 %.
  - 2026-11-02: redesigned under the owner's limit of 30 s a preview (the first design's
    took ~75 s): density 41 and c = 27.4 (`c/ω_p` 1.21, 4.8 cells; `ω_p dt` 0.2 at dt
    0.0088), the bend at ω ≈ 1.3 instead of 0.7, so a run to t = 10 holds three half-swings
    at the answer after the ring's settling. The goal 1000–1500 over t = 2.5–10, the slider
    0.05–5 (log), the answer 1.3: verified 1195 ± 136 (preview 1105), ω solves on 1.15–1.55
    verified (6.5 % of the slider; 1.13 and 1.6 uncertain, 1.1 missed). Against the exact
    curve +0.2 % at ω 1.0, +4.3 % at 1.3, +5.1 % at 1.7 (the self-field's residual). Preview
    24.4 s, verification 62 s. With the goal 1000–1400, 1.15–1.4 verified (4 %); with two
    half-swings (to t = 8, 19 s) the answer's bar was ±225. c/ω at the answer ≈ 21, the
    ring's size.
  - 2026-11-04: the goal's window to t = 20 (seven half-swings at the answer; t_max 20).
    The self-field solver's speedup (DEC-13) made the preview to t = 10 7.4 s, and its
    rounding drew another realisation of the noise in which the reference was uncertain
    (1196 ± 204, the preview 1059). Over the metal's seeds 21–28 at ω 1.3 the previews
    scattered by 52 (standard deviation) and one in eight failed; to t = 20 by 14, every
    seed verified, the error bars at most 93 against the goal's ~180 margin. Verified
    1183 ± 84 (preview 1127); ω solves on 1.2–1.6 verified (6.2 % of the slider; 1.13 and
    1.15 too, 1.18 uncertain at 1020 ± 120; 1.1 missed, 1.65–1.75 uncertain). Preview
    13.8 s (1.45 time units a second), verification 46 s.
  - 2026-11-04 (the timing audit, docs/LEVELS.md): preview 16.7–17.2 s over five runs
    (`generator check` with a fresh run cache, the machine idle, the commit's build and an
    earlier one alike), verification 52–54 s: it streams 1.2 time units a second, the rule's
    1 with a 16 % margin. The 13.8 s above was not reproduced.

## DEC-33: The panel's Joule heat is the field's work on the carriers, not the lattice's tally

- **Status:** in use (since 2026-11-02) for metals without contacts (their induced fields'
  work, DEC-34); replaced for metals with contacts by the macroscopic `J̄·Ē` (DEC-41,
  2026-11-04)
- **Area:** interface, physics measures
- **Choice:** the results panel's "Joule heat" line shows the power the field gives the
  metals' carriers over the last 10 time units, summed over their cells (`MetalCells::work`:
  the field's work, in a metal without contacts the induced field's alone): what a heat
  goal measures. Until now it showed the heat the lattices booked at the collisions
  (`TubeFrame::heat`).
- **Purpose:** the lattice's tally also holds the macroparticles' stirring of each other:
  each stands for many electrons, so the fields they feel from each other jitter far more
  than a real metal's, they gain energy from that jitter even with no field applied, and the
  collisions hand it to the lattice. The rate grows as the charge per macroparticle, `∝
  n²/N` (density squared over carriers per area). In Self-inductance's ring (density 60, 35
  carriers per area) it is ~750 per time unit with the drive at rest, with or without the
  self-field (748 and 742 over t = 4–24; 400 with 70 carriers per area, and the start's
  transient also halves), beside the drive's ~520 at the answer: the panel read ~1210 while
  the goal measured 521. The lattice's heat less that rest heat is the drive's work to the
  runs' noise (832 against 889 without the self-field, 469 against 521 with it), so nothing
  in the energy budget is missing. In the other metal levels (density 1–8, 50–400 carriers
  per area) the rest heat is ~10³ times smaller.
- **Alternatives:** the lattice's tally less the rest heat (it would need a second run with
  the field off, and the jitter's share changes with the drive); more macroparticles in
  Self-inductance (twice the run time to halve it, still ~400); the lattice's tally with a
  note (the panel would show a number that disagrees with the goal's by more than the goal's
  width); leaving it (the HANDOFF's check, which found it).
- **Where:** `crates/game/src/ui/results.rs` (the Joule heat line and its hover text);
  PHYSICS.md §2.12 (*The heat at rest*).
- **History:**
  - 2026-11-02: chosen. Measured with the level's reference run and the drive at rest (ω
    0.03), with and without the self-field, and with 70 carriers per area
    (`prototypes/joule/`).
  - 2026-11-04: found wrong at a low supply in a metal with contacts (status unchanged,
    the fix to come). The field's work falls short of the electrical power `Σ φ I` (which
    a static field's work must equal) by about a constant per emitting contact, whatever
    the supply: Ohm's law 86.1 against `I V` 90.1 at 30, −2.57 against 1.82 at 4; the
    Corbino disc (40 units of grounded contact) 8.2 against 38 at B = 0 and −14.4 against
    15.2 at its reference. Its cells' map puts the deficit wholly in the cells along the
    emitting contacts (`prototypes/joule/low_voltage_work.rs`). Likely the booking
    `½ dt q E·(v_old + v_new)` across a contact layer's steep field, its bias times the
    contacts' thermal traffic (some 20 times the net current), which at Ohm's law's 30 is
    the hover text's "about a tenth of I V". Heat goals (isolated metals) are untouched. To
    try: the work as `q Δφ` (exact for a static field), or the bias measured and removed.
  - 2026-11-04: replaced in metals with contacts by the macroscopic `J̄·Ē` (DEC-41; the
    owner: "let's fix it first"). The deficit is a contact's own loop through its depleted
    layer (given off at δ, taken back at 1.5 δ), not the booking's: neither `q Δφ` nor a
    measured bias would leave the heat map right cell by cell.

- **Status:** in use in the engine (since 2026-11-02); not a level's measure yet
- **Area:** physics measures
- **Choice:** the engine books per metal `TubeState::inductive_work` (and per cell,
  `CellAccounts::inductive`): per carrier and step the drive's induced field's work at the
  push, `(q dt/2) E_ind·(v_old + v_push)`, plus the kinetic energy the self-field's part of
  the step adds, `½ m (v_new² − v_push²)` (`Tube::book_work`). Without the self-field it is
  `induced_work`, bit for bit. A level's heat goal on a metal without contacts stays the
  drive's work (`induced_work`, `TubeSim::metal_work`).
- **Purpose:** the Transformer (#61). A metal beside another takes the power the other's
  current brings it through their mutual induction, which the drive's work alone misses
  (V-D9: a ring inside another 37 % low, the outer one 13 % high). The self-field's work
  holds it, and a metal's own field's work on itself only stores and returns energy. The two
  parts together are the carriers' energy gained from the induced fields, to round-off,
  without the electrostatic field's numerical heating (DEC-33).
- **Alternatives:** the lattice's heat (it holds the macroparticles' stirring, DEC-33);
  `field_work` (the electrostatic field's numerical heating, the same); the self-field's
  work as `(q dt/2) E_self·(v_old + v_new)` with `E_self` from the change of A at each
  carrier (another interpolation per carrier, and the canonical kick's part left out); the
  self-field's kinetic part added to `induced_work` as booked since the V-D8 fix, with
  `v_new` (the sum then misses `½ m δv²` per step, δv the push's impulse the induction
  takes back: a bias as large as the one that fix removed). As every isolated metal's heat
  goal (tried 2026-11-02, see History): its self-field part holds a numerical cooling in a
  dense metal of heavy macroparticles. The work of the fields induced by all but the metal
  itself, the drive's and each other metal's (each one's physical current alone in the
  vacuum, `L²χ = μ₀ curlᵀ J`, exact to 1e-13 against the solve's `A`; tried 2026-11-02):
  V-D9's rings +165 % and +75 %. Each ring's thermal current noise kicks the other's
  carriers, `(q²/2m)|ΔA|²` per step, a heating that in the whole self-field each ring's own
  field's drag balances (the fluctuations' and the dissipation's two sides); without its
  own field only the heating is left. Light macroparticles (V-D9's) do not fit a level:
  the Darwin limit wants c/ω about the board, which with `c/ω_p` over three cells needs
  Self-inductance's density.
- **Where:** `crates/physics/src/tube/mod.rs` (`TubeState::inductive_work`,
  `CellAccounts::inductive`), `tube/darwin.rs` (`PendingWork`, `book_work`),
  `crates/physics/src/lattice.rs` (`with_round_hole`, for V-D9); tests V-D8, V-D9
  (`concentric_rings_heats_are_exact`), D9 (`d9_cell_accounts_add_up`),
  `annulus_lattice_stays_between_its_outlines`; PHYSICS.md §2.12 (*Two metals*).
- **History:**
  - 2026-11-02: chosen. V-D8 +0.9 % by it (+0.9 % by the drive's work alone); V-D9 +3 % and
    −3 % (the drive's work alone −37 % and +13 %). Tried as every isolated metal's heat
    goal: Self-inductance's reference became uncertain, 428 ± 258 (preview 256) instead of
    490 ± 46 (preview 521), every ω from 0.52 to 0.9 uncertain. With the drive at rest it
    read −251 per time at the preview's resolution and −61 at the verification's (four
    times the macroparticles, the ring's 35 per area at density 60; V-D8's and V-D9's 106 at
    density 1 show none): a numerical cooling in the self-field's part of the step, growing
    with the charge per macroparticle. The level measure stays the drive's work. The work
    of the fields of all but the metal itself, tried next, failed V-D9 (+165 % and +75 %):
    see Alternatives.
  - 2026-11-02: the cooling's cause found (the owner: research the heat measure): the
    self-field step's first-order energy error on each heavy macroparticle's own field and
    its screening, `∝ q dt` (PHYSICS.md §2.12, *Two metals*). `inductive_work` stays in the
    engine (V-D9 checks it); a level's isolated metal now measures DEC-35's.

## DEC-35: An isolated metal's heat: the drive's work and the power the other metals' currents pass it

- **Status:** in use (since 2026-11-02)
- **Area:** physics measures, levels
- **Choice:** a heat goal on a metal without contacts, and the heat map's cells there,
  measure the drive's work on its carriers (`induced_work`) plus the power the other
  metals' macroscopic currents pass it through their mutual induction
  (`TubeState::mutual_work`, `Tube::book_mutual`): each lattice's carriers' `q v` at the
  middle of their step deposited on the self-field's grid and averaged over windows of
  `MUTUAL_WINDOW` = 0.05, its field alone in the vacuum (`Darwin2d::vacuum_field`, one pass
  of sine transforms), and on each other lattice `−∫ J̄_k·∂Ā_j/∂t dA` by central differences
  across the windows, booked a window late, edge by edge into the cells.
- **Purpose:** the Transformer (#61): two rings coupled by their own fields, each with a
  heat goal. A metal's own field's work on itself only stores and returns energy, but per
  carrier it holds the step's first-order cooling of heavy macroparticles (DEC-34); the
  other metals' fields per carrier pick up their step-to-step noise unbalanced. Averaged
  currents carry neither, and the vacuum's field being symmetric the exchange adds up to
  the windows' ends: the metals' heats add up to the drive's work exactly. One metal:
  nothing booked, every level as before, bit for bit.
- **Alternatives:** the drive's work alone (misses the exchange: V-D9 −37 % and +13 %); the
  induced fields' work per carrier (DEC-34: cools heavy macroparticles, V-D10 −170 % and
  −86 %); the self-field's induced field at a fixed point per carrier (each macroparticle's
  own field moving with it dominates: −5679 per time at rest in Self-inductance's ring); the
  other metals' fields per carrier, step by step (V-D9 +165 % and +75 %: the noise); the
  lattice's heat (the macroparticles' stirring, DEC-33); a second-order self-field step,
  which would remove the cooling at its source (a day or more, 1.5–2 times the run time;
  not needed for the measure); goals on the field or the currents instead of heat.
- **Where:** `crates/physics/src/tube/darwin.rs` (`MUTUAL_WINDOW`, `MutualAccount`,
  `book_mutual`), `tube/mod.rs` (`TubeState::mutual_work`, `CellAccounts::mutual`),
  `crates/physics/src/darwin2d.rs` (`vacuum_field`, `edge_positions`),
  `crates/level/src/tube/sim.rs` (`metal_work`, the frames' cells); the panel's texts;
  tests `vacuum_field_of_the_physical_current_is_the_solves`, D9, V-D9, V-D10; PHYSICS.md
  §2.12 (*Two metals*).
- **History:**
  - 2026-11-02: chosen. V-D9 +4.6 % and −3.1 % (the induced fields' work +3.3 % and −2.6 %).
    V-D10 (Self-inductance's dense metal) +20 % and +0.3 %, +9 % and +6 % at half the step:
    the dynamics', not the measure's (the drive's work on the inner ring, no heat measure
    in it, +12 % and +17.5 % of the exact); V-D8's 5 % not met there, recorded; the
    self-field's cell and the dense metal's σ under test (the owner's choice).
  - 2026-11-02: tested (scratch runs, one seed each): each dense ring alone within a few
    per cent (−3.5 %, +1.9 %); coupled, the gap's field 6.7 % above the exact; a gap of four
    cells no better (+19.5 %); the self-field's cell 0.125 brings the inner ring to +0.3 %
    (outer +6.3 %, within ~2 seeds' spread). The measure stands; coupled dense rings need a
    cell of about `c/ω_p`/7 (the levels' 0.25 gives 3.5 cells), ~4 times the run.

## DEC-36: The self-field's grid cell, a level's setting

- **Status:** in use (since 2026-11-02)
- **Area:** level format, physics resolution
- **Choice:** a tube level with the self-field may set its grid's cell
  (`TubeSpec::self_field_cell`, default `SELF_FIELD_CELL` = 0.25, from 1/64 to 0.25,
  `SELF_FIELD_CELL_RANGE`; the editor's control beside the speed of light, the board still
  limited to `SELF_FIELD_MAX_NODES` a side). Every level keeps the default: their files and
  runs are unchanged. With two metals or more the model's notes state the metal's `ω_p dt`
  and the cells across its `c/ω_p` beside what V-D9 and V-D10 measured.
- **Purpose:** the owner (2026-11-02): levels with a lighter metal, but the engine able to
  run denser ones. Two nested rings in Self-inductance's first, dense metal came out +20 %
  in the inner one's heat at the cell 0.25 (V-D10), +7.2 % at 0.125 over two seeds (the
  bias mostly gone, heavy macroparticles' scatter of ±7 % a seed left): such runs need a
  finer cell and more carriers, an interlude's cost (SPEC.md §14).
- **Alternatives:** an automatic cell from the densest metal's `c/ω_p` with two metals or
  more (tried: V-D9's light rings pass at 3.4 cells while V-D10's dense ones fail at 3.5,
  so the cells across `c/ω_p` alone do not decide it; `ω_p dt` and the macroparticles'
  weight matter too, and four points do not make a rule); a finer constant cell for every
  level (four times every self-field run); a cell set by the verification only (the
  preview's verdict would differ by the bias).
- **Where:** `crates/level/src/tube/mod.rs` (`TubeSpec::self_field_cell`,
  `SELF_FIELD_CELL_RANGE`, `self_field_grid`), `tube/build.rs`, `tube/issues.rs`,
  `crates/level/src/model.rs` (the note), `crates/game/src/level_editor/{tube,check}.rs`,
  `scripts/designs/common.py` (`tube(self_field_cell=...)`); tests
  `self_field_grid_covers_the_board`; PHYSICS.md §2.12 (*In a level*, *Two metals*).
- **History:**
  - 2026-11-02: chosen. V-D11 (V-D10 at the cell 0.125, two seeds) failed V-D8's 5 % (inner
    +7.2 %, outer +3.7 %, the exchange −2.9e-3): not kept as a test; recorded in PHYSICS.md.

## DEC-37: Disk hygiene: one place per output, a cleanup tool with caps, cited scratch versioned

- **Status:** in use (since 2026-11-02)
- **Area:** process, tools
- **Choice:** builds only in a checkout's `target/release`, `target/debug` and
  `target/affected/build`; temporary target directories under `target/temp/`; a session's
  files in `target/scratch/`, and what a tracked file cites from there moved to `prototypes/`.
  `scripts/cleanup.py` (`status`, read-only; `run`) deletes, in every checkout git lists:
  `target/temp/` and what under `target/` its `KNOWN` does not name; a build over its cap
  (release 5 GB, debug 9 GB, the instrumented build 1 GB: about twice their fresh size), by
  `cargo clean`, the main checkout's game and generator rebuilt after; run-cache records
  older than the checkout's generator (another engine's: never hit again); scratch entries
  untouched for 14 days that no tracked file cites; folders under `.claude/worktrees/` that
  git does not list and that hold no `.git`. A merged worktree with nothing uncommitted is
  reported for `git worktree remove`, not removed. Run after each merge to main and when a
  checkout's `target/` passes 20 GB (CLAUDE.md, *Disk*).
- **Purpose:** the owner (2026-11-02): the project took 84 GB; "make some rules for periodic
  cleanups so that there will be no problems such as that in the future". 66 GB of it were
  extra target directories sessions had left (`target/claude`, `claude-gen`, `claude-r2`,
  `claude-e`, `scratch_build*`, …, 0.2–14 GB each: built while the game's executable was
  locked, or for an experiment, and never removed), the rest mostly stale builds inside the
  profiles (26 versions of the level library in one release profile: a change of
  `Cargo.lock`, the toolchain or a feature set leaves the old ones, and cargo never deletes
  them). And 29 citations in tracked files (DECISIONS.md's *Where*, the designs' comments,
  HANDOFF.md) pointed into one worktree's unversioned `target/scratch/`.
- **Alternatives:** cargo's own garbage collection (`cargo clean gc`, `-Zgc`: unstable, not
  on the pinned toolchain, DEC-17); `cargo-sweep` (a third-party tool: by access times, which
  Windows does not reliably keep, or by toolchain, which misses the feature sets); pruning the
  stale builds exactly from cargo's JSON messages (the units' hashes depend on which packages
  a command builds together, so the set to keep would need every command anyone runs, and a
  miss costs the rebuild a cap costs anyway); a check at every session's start (a hook:
  sizing 40 GB each time is slow, and it could delete what another running session uses);
  deleting the scratch whole (it held what the citations name).
- **Where:** `scripts/cleanup.py`, `scripts/tests/test_cleanup.py`, `prototypes/`
  (`README.md`), CLAUDE.md (*Workflow*, *Disk*), `.gitignore` (`.claude/worktrees/`),
  docs/HANDOFF.md (the finishing steps).
- **History:**
  - 2026-11-02: chosen. The cleanup took the project from 84 GB to 11 GB; fresh
    builds: release 2.3–2.4 GB (the game and the generator in ~6 min, the heavy tests 30 s
    more), debug 4.4 GB (the fast tier in ~4.5 min, clippy 1 min). 54 scratch entries (29
    citations in 8 tracked files) copied to `prototypes/` (1.1 MB), the citations rewritten.
  - 2026-11-27: `target/affected/build` (the heavy tests' instrumented build) no longer
    written (DEC-50): builds go to `target/release` and `target/debug` only. The main
    checkout's `target/affected/build`, `prof`, `items.json` and `records.json` are the
    coverage's leftovers, to delete once `main` has the change (until then its own
    `affected.py` still reads them).

## DEC-38: The playbook: the rules and process decisions restated for another repository

- **Status:** in use (since 2026-11-03)
- **Area:** process
- **Choice:** `playbook/`. It holds `CLAUDE.template.md` (the agent's rules in layers: any
  repository, numerical code, a Rust workspace, an interactive simulation or educational
  game, Claude Code on Windows; placeholders for the project's names) and `DECISIONS.md`
  (P-0 to P-17: each process or tooling decision in general terms, with this project's
  evidence and what to adapt). Its `README.md` gives the steps to apply it and the tools to
  copy. A rule or process decision that would carry over is mirrored there in the same
  commit as its change in CLAUDE.md or here.
- **Purpose:** the owner (2026-11-03): "extract somewhere the decisions about the design and
  agent rules, so that they could be easily reapplied in another repo".
- **Alternatives:**
  - A user-level `~/.claude/CLAUDE.md`, which would apply to every repository at once. But
    most layers fit only some projects, and it would be unversioned and separated from the
    evidence.
  - A template repository or a Claude Code plugin. The tools would first have to be
    generalised (`affected.py` is tied to Rust and to this test program), and they evolve
    per project anyway.
  - Pointing to CLAUDE.md and this log as they are. Their rules are written in the game's
    terms (levels, tubes, golden hashes), with the general ones interleaved among
    game-specific ones.
- **Where:** `playbook/` (`README.md`, `CLAUDE.template.md`, `DECISIONS.md`), CLAUDE.md
  (*Workflow*).
- **History:**
  - 2026-11-03: written from CLAUDE.md, DEC-8, 12, 15–23, 29, 30, 37, docs/PROGRESS.md,
    docs/TESTING.md, the audits' and the level documents' practice, and the agent's memory
    (the coverage refresh's lesson, the environment's pitfalls).

## DEC-39: A tube level's verification beside the display run's stream

- **Status:** in use (since 2026-11-04)
- **Area:** interface
- **Choice:** the game's worker (`tube_request`) streams the preview to the goal window's
  end, then runs the verification on a scoped thread of its own while it streams the rest
  of the display run (to `tube_display_end`) on the worker's thread; each sends its
  messages when ready (the verdict when the verification ends, the chunks as computed).
  A preview that is already the whole display run (both ending at the goal's end) is
  marked done with its last chunk, before the verification starts. The playback loops only
  over a run marked done, so it plays on, and loops, while the verdict is computed. The
  response sink (`Sink`) records under a mutex, shared by the two threads.
- **Purpose:** the owner (2026-11-04): "verifying hangs animation on Self-inductance; the
  animation should still run when verification runs".
- **Alternatives:**
  - The verification between the two streams, the done mark after it (the design until
    2026-11-04). The playback waited at the stream's last frame for the whole verification:
    Self-inductance stood at t = 19.985 from 21 s to 69 s (`EM_TIMING`). A level whose
    display runs past its goal stood at the goal's end whenever the preview and verification
    took longer than the goal's window plays (Potentiometer: 15.7 + 87.5 s against t = 80).
  - Only the done mark moved before the verification. That fixes a level whose run ends at
    its goal, not one whose display runs on past it.
  - The rest of the display run before the verification. It delays every verdict by the
    tail's computation (Ohm's law runs to t = 200 against a goal ending at 40).
  - Lower priority for the computing threads. They were not the cause: the frame rate
    stayed at 60–180 a second through the hold. It would also need a dependency, since the
    workspace forbids unsafe code.
- **Where:** `crates/game/src/worker.rs` (`tube_request`, `Sink`; test
  `tube_animation_runs_on_while_the_verdict_is_computed`), `crates/game/src/capture.rs`
  (`EM_TIMING=1`: the frame rate, the longest frame and the time shown, a line a second).
- **History:**
  - 2026-11-04: chosen. Measured in capture mode: Self-inductance now loops through its run
    during the verification (the verdict at ~68 s as before), about 60 frames a second;
    Potentiometer's playback keeps pace with the clock to its verdict at 79 s, its stream to
    t = 200 done at ~45 s. The verification shares the machine with the stream, and its cost
    meter shows that time. Potentiometer draws 31–36 frames a second while both compute
    against 46–47 after: its drawing, not the verification, holds it under 50.

## DEC-40: Contacts in a ring's hole; ohmic layers shared where contacts meet

- **Status:** in use (since 2026-11-04)
- **Area:** physics, level design
- **Choice:**
  - A contact may lie in a ring's hole (`Level::contact_side` → `ContactSide`): a box flush
    with one of the hole's walls gives off carriers toward it (`Toward`), a box filling the
    hole from every face (`Around`, `emit_toward` None; a Corbino disc's inner contact). A
    box flush with two or three walls without filling the hole is not a contact (its other
    faces would give off carriers into the hole's vacuum). `metal_issues` accepts an
    electrode wholly in a hole, and refuses one with the carriers' own field: its lead
    crosses the ring, and DEC-27 models leads from the border only.
  - A carrier crossing a hole's wall into an electrode there is taken in, as at the outer
    sides (`Tube::scattered`; `Lattice::is_hole_wall`). Elsewhere a hole's walls reflect, as
    before.
  - The lead to an electrode in a hole is routed across that ring's wall (only), each node
    of the wall costing `THROUGH_METAL` steps (`leads.rs`: the hole open, a ring's wall
    closed to every other wire).
  - Two ohmic contacts' layers that overlap (contacts meeting at a metal's corner): a carrier
    there is held by the face it is nearest, and each face fills its share of its layer
    (`emit_ohmic`, `Layer::share` on a 16 × 16 grid). No shipped level has such an overlap:
    their runs are bit for bit unchanged.
- **Purpose:** DRUDE.md Phase 2 item 3's remainder, for the Corbino disc (the largest
  geometric magnetoresistance: with both boundaries contacted no Hall field builds up and the
  current goes as `σ_xx`). The shared layers make identical contacts interchangeable: a
  setup's result must not depend on the order its emitters are listed in.
- **Alternatives:**
  - The inner contact as a ring-shaped or round electrode in a round hole (`with_round_hole`):
    the level format's metals are rectangles with a rectangular hole (DEC-28), and a square
    annulus shows the same physics (`σ_xx` whatever the shape, D12).
  - The outer contact as one frame-shaped electrode (`Section::Frame`): its emitting faces are
    the frame's inner ones, which one direction cannot select, and its outer faces would give
    off carriers into the vacuum. Four boxes meeting at the corners instead.
  - Contacts meeting at a corner left as they were: the contact emitting first each step
    filled the shared corner. Or refused: then no contact could close a metal's boundary.
  - The layers' overlap split by the emitters' order, or each held by both (the old rule).
    Neither is symmetric under exchanging the contacts.
- **Where:** `crates/level/src/tube/{geometry.rs, issues.rs, mod.rs}` (`ContactSide`,
  `contact_segments`, `in_metal_hole`), `crates/level/src/leads.rs`,
  `crates/physics/src/tube/{metals.rs, emission.rs}`, `crates/physics/src/lattice.rs`; tests
  `hole_contacts`, `leads_cross_no_metal` (`level/tests/tubes.rs`), D12 and Y30
  (`physics/tests/drude.rs`); `scripts/pairs.py` `tube_corbino`; PHYSICS.md §2.11.
- **History:**
  - 2026-11-04: chosen. D12 (four seeds; PHYSICS.md §2.11): the conductance between two loops
    about the hole over its value at B = 0 within 2.4 % and 0.3 % of the Boltzmann equation's
    `Re σ̃(ω)/σ̃(0)` at ω τ ≈ 0.5 and 1, the Hall ratio within 1.2 %; the mirror and the quarter
    turn within 0.8 % and 2.6 % (Y30). Its first draft had 21 000 carriers, above
    `MAX_PARTICLES`, and emission paused (asserted since). One run per field scattered the
    walls' currents by ~10 %, so the quarter turn could not show whether the corners' old rule
    mattered; the order-reversed run favoured the first-listed contact as the original had.
    The sharing rule stands on the exchange symmetry, not on a measured effect.

## DEC-41: A metal with contacts' heat is the macroscopic J̄·Ē

- **Status:** in use (since 2026-11-04)
- **Area:** physics measures, interface
- **Choice:** in a metal with contacts the panel's Joule heat, the heat map and a heat goal
  take `TubeState::macro_heat`: each step, each account cell's mean field (`Ē = −(1/A) ∮ φ n
  dl`, the potential of the charges and backgrounds at two Gauss points on each edge, plus
  the drive's induced field at the centre), the trapezoid's of the step's start and end,
  dotted with the charge the cell carried over the step (`CellAccounts::heat`). A contact's
  carriers count in the currents from its face when it gives them off (at δ) and to it when
  it takes its own back (at 1.5 δ). Only the lattices of metals with contacts sample the
  field (`Tube::heat_cells`). An isolated metal keeps the induced fields' work (DEC-34).
- **Purpose:** the field's work carrier by carrier fell short of the supplies' `I V` by a
  constant per contact (Ohm's law −4.1 per time with the supply off; the Corbino disc's panel
  −14 against `I V` 15, its heat map negative along every contact). In a steady state
  `∫ J̄·Ē` is `Σ V I`, and cell by cell it is where the heat is made.
- **Alternatives:**
  - The supplies' `Σ V I` for the panel alone (exact in a steady state): leaves the heat map
    wrong, and is not a metal's own when contacts or gates are shared.
  - Booking the potential steps at each release and absorption (`q (V − φ)`; the diagnostic
    `book_potential_steps`): a sum over every particle per event (~40 % more time), and the
    point potential holds each macroparticle's graininess (36 per time in Ohm's law against
    the 4 to explain).
  - The field averaged over a cell's carriers (their mutual forces cancel): +0.25 per
    column and time at rest from each macroparticle's pull on its neighbours (`∝ q`), and
    the contact layers' steep field weighted by their carriers.
  - The field at four Gauss points inside each cell: free of that pull (a carrier's own term
    is a gradient at fixed points), but it misses the layers' steep fields (Ohm's law +2.2 %,
    the Corbino disc +20 %, with the contacts' loops counted).
  - The contacts changed instead (carriers given off at the face, taken back only across
    it): the depleted layer goes but half the deficit stays, and the Corbino disc's current
    falls 10 % (every metal level's hashes and windows to redo).
- **Where:** `crates/physics/src/tube/{mod.rs, fields.rs, emission.rs}` (`CellAccounts`,
  `book_heat`, `charges_fields`' points, `nearest_on`, `Tube::heat_cells`),
  `crates/level/src/tube/{build.rs, sim.rs}`, `crates/game/src/ui/results.rs`; test
  `metal_heat_is_the_supplies_power` (`level/tests/tubes.rs`), `d9_cell_accounts_add_up`;
  PHYSICS.md §2.11 (*The contacts' layers*); `prototypes/joule/contact_bias.rs`.
- **History:**
  - 2026-11-04: chosen. Ohm's law 1.85 % from `I V` (its rows' scatter ±1.3 %), at rest 0.36 %
    of it, the Corbino disc −2.0 %; the heat map's peak now round the Corbino disc's inner
    contact. The golden hashes stay (accounts only).

## DEC-42: Thermal noise's goals: its size as a ratio, its pace beside a kick's decay

- **Status:** in use (the measures since 2026-11-15; their level, Thermal noise, since 2026-11-26: DEC-45)
- **Area:** level goals, measures, interface
- **Choice:** two measures of a potential goal (`level::tube::Measure`): `spread_ratio`, the
  standard deviation of the electrode's potential about its mean over the window, over the
  `reference` electrode's (each its own potential, not their difference; a setup issue
  without a reference); `decay`, the time from the potential's largest excursion in the
  window (against ground or the reference) to 1/e of it, linearly interpolated between steps
  (the window's end if it never falls so far). Beside a spread goal the panel shows its
  electrode's noise pace, the lag at which the potential's autocorrelation over the window
  falls to 1/e (`TubeRun::noise_pace`; `generator tube-scan` prints it): shown, not a goal.
- **Purpose:** the owner (2026-11-05), in place of an RMS goal: a floating contact's noise
  is a macroparticle's, `⟨V²⟩ = kT/C` with kT `∝` the macroparticles' weight, so its size
  alone halves with the verification's lighter macroparticles; the ratio of two is
  `√(C_ref/C)` at any resolution. The pace is the noise's correlation time, `RC`, the same
  as a kick's relaxation (fluctuation–dissipation, D14). The resistance sets the pace and not
  the size: the level's surprise, its two goals pinning `C` and `R` separately.
- **Alternatives:**
  - The spread alone (an RMS goal): not resolution-free (above).
  - The spread of the two contacts' difference: their correlation enters it.
  - The pace as a goal: its own error is `√(2τ/T)` of itself over a window `T` (~20 % over
    a preview's few hundred time units at τ ≈ 9): shown beside the decay instead.
  - The correlation time as the autocorrelation's integral to its first zero: noisier than
    its 1/e lag; a decay fitted by an exponential: its window a choice; the 1/e crossing is
    the other measures' kind (a level's numbers to compare).
- **Where:** `crates/level/src/tube/{mod.rs, sim.rs, run.rs, build.rs, issues.rs}`
  (`Measure::{SpreadRatio, Decay}`, `spread_ratio`, `decay_time`, `correlation_time`,
  `TubeSim::noise_pace`), `crates/game/src/level_editor/tube.rs`,
  `crates/game/src/ui/results.rs`, `crates/generator/src/main.rs` (`tube-scan`'s `pace`);
  tests `decay_and_spread_measures`, `correlation_time_of_an_ar1_noise`, D14; the
  prototypes `prototypes/noise/`.
- **History:**
  - 2026-11-05: designed with the owner (DRUDE.md Phase 2 item 1); the measures written.
  - 2026-11-15: committed with the thermal-wall contacts (DEC-43): measuring equipartition
    first found D7's refill contacts' floating noise 18–43 % above `kT/C`, depending on the
    feeding strip (the size then depends on the resistance, against the level's idea).
  - 2026-11-26: a fold added (`PotentialGoal::period`; `tube::sim::Fold`): a `decay` or a
    `spread_ratio` may fold its window at a periodic kick's period, into phase bins a step
    wide, each centred on its phase. `decay` then takes the mean response's 1/e time from
    the fold's largest departure from its mean; `spread_ratio` and the pace beside it the
    potentials less that mean response (their noise alone, the kicks running throughout the
    window). Why: one kick's decay scattered by 16 % between seeds (2.30–3.38 at one setting,
    `prototypes/noise/runs3.out`, a kick of 16 noise widths) and a smaller kick's worse
    (1.59–3.56), while a kick large enough to read leaves the linear regime that
    fluctuation–dissipation needs; the pace is as noisy (12–17 %). Folded over ~25 kicks the
    decay scatters by 1 % (2.66–2.73 over five runs at ±10 and ±20 on the kicker: linear),
    and agrees with the unkicked noise's pace over a window five times as long (2.60) to 3 %.
    The residual's spread ratio agrees with the unkicked one within its statistics. Test
    `folded_decay_and_residual`. Not chosen: separate windows for the noise and for kicks
    (each half as long); a kicker running only after the noise's window (the same, and a
    longer run).

## DEC-43: Thermal-wall contacts, in equilibrium with their electrodes

- **Status:** in use (since 2026-11-15; the thermal-noise level its first user)
- **Area:** physics (the metals' contacts), level format
- **Choice:** a second kind of ohmic contact, chosen per metal (`MetalSpec::
  thermal_contacts`, `physics::tube::OhmicContact::thermal`, an editor checkbox): a thermal
  wall without a layer. Each step each emitting segment gives off a Poisson number of
  carriers whose mean is the half-space's thermal flux through it, `ρ σ_v/√(2π) · len · dt`
  in macroparticles, times the Boltzmann factor of the release's potential step to first
  order, `exp(βq 4πσδ)` (σ the segment's surface density, δ the release distance
  `EMISSION_OFFSET`), with the refill's velocities, release points and absorption. Its
  random numbers hash the metal's seed, the step, the emitter and the segment. Every other
  contact is unchanged (the refill), bit for bit.
- **Purpose:** a floating contact in equilibrium, which the thermal-noise level (DEC-42)
  rests on: `⟨V²⟩ = kT/C` whatever feeds it (D13) and a kick relaxing at the noise's pace
  (D14). The refill is out of equilibrium twice (prototypes/noise/EQUIPARTITION.md): its
  release at δ while it takes carriers in at the face ties its electrochemical potential to
  its face's field, a feedback that heats a floating contact (the excess falls linearly
  with δ); and filling its layer whenever it lacks is no reservoir (~15 % at small δ).
- **Alternatives:**
  - Every contact a thermal wall (the owner, 2026-11-15: not; a kind instead): Sharvin's
    contact resistance `kT/(q j₀ w)` would shift every metal level's currents by 5–15 %, its
    goals, slider windows and golden hashes to redo.
  - The thermal flux without the Boltzmann factor: 1.211 ± 0.033 on a strip 2 long (the
    release's feedback), 1.080 and 1.035 at δ halved and quartered.
  - The flux as a regular train (an accumulator) instead of Poisson: sub-Poissonian (Nyquist
    0.70 ± 0.04, the floating noise 0.78–0.92 of `kT/C`, lower as C grows).
  - The step evaluated exactly (the potential at each emitting segment's release point, a
    sum over every particle): 0.982 ± 0.026 and 1.018 ± 0.035 at lengths 2 and 4, as the
    first order's 0.987 ± 0.018 and 0.990 ± 0.021, at about half as much time again.
  - Releasing at the face (δ → 0): within half a segment a macroparticle's own image on the
    boundary elements is an artifact (`EMISSION_OFFSET`'s history).
  - A grand-canonical layer (carriers inserted and removed in a contact's layer, each move
    accepted with its Boltzmann factor): equilibrium without the contact resistance, so a
    replacement for the refill everywhere; a potential per trial, not tried.
- **Where:** `crates/physics/src/tube/{mod.rs, emission.rs}` (`OhmicContact::thermal`,
  `Tube::emit_thermal`), `crates/physics/src/lattice.rs` (`mix`, `unit`),
  `crates/level/src/tube/{mod.rs, build.rs}`, `crates/game/src/level_editor/{tube.rs,
  check.rs}`; tests D13, D14, Y31, D10 (c) (`physics/tests/drude.rs`); PHYSICS.md §2.11
  (*Thermal noise*); `prototypes/noise/{EQUIPARTITION.md, equipartition.rs,
  reservoir_contacts.patch}`.
- **History:**
  - 2026-11-15: found, measured and chosen (the owner: research the cause first, then a
    contact kind for the noise level).

## DEC-44: A capacitor on a contact, the player's control (a logarithmic slider)

- **Status:** in use (since 2026-11-26; Thermal noise its first level)
- **Area:** level format, interface, tools
- **Choice:** a tube circuit may take the player's capacitor (`TubeCircuit::
  tunable_capacitance`); the level lists capacitances (`Limits::capacitances`, positive, per
  unit length along z like the circuit's own). The player's `ElementKind::Capacitor` sits on
  the circuit electrode's centre, at most one per contact, its `value` on a logarithmic
  slider over the list's range (ends included), in parallel with the circuit's own
  capacitance (`Level::tube_circuits`: `capacitance + value`; none placed: the circuit's
  own, bit for bit). Off, no capacitor; switched on it starts at the slider's lower end, and
  the slider rule (as a frequency's, DEC-30) keeps every reference capacitance 5 % of the
  slider's logarithmic length from its ends and its middle (`slider_ranges_hide_the_answer`,
  `common.py` `capacitor_slider`/`guessable_capacitance`). Refused: a capacitor on an ideal
  source (it would hold nothing), capacitances without a circuit that takes one or a taker
  without them, non-positive capacitances, capacitances in a level without a tube. The game:
  a Capacitors row per contact under the power supplies (on, the slider; hovering it
  outlines the contact), a capacitor-to-ground symbol on each contact that takes one (faint
  until connected; a legend row), the contact's hover text; the sandbox edits the circuit's
  checkbox and the list (`check_editable`). The solver and `analyze` try the listed values;
  `generator window` scans a capacitor in equal logarithmic steps.
- **Purpose:** the thermal-noise level's size control (DRUDE.md Phase 2 item 1; the owner,
  2026-11-26, of the options in `prototypes/noise/LEVEL_CHECKS.md`). Its two goals need `C`
  moved by a factor of two or more against their error bars, and a grounded plate beside the
  contact moved it by 15 % at most: in the z-invariant world a conductor's capacitance goes as
  one over the logarithm of its distances. A capacitor spans a decade or two at once, and
  `kT/C` is literally a capacitor's reset noise (every camera pixel's).
- **Alternatives:** a grounded plate beside the contact, its gap the control (above); a
  geometry where a plate dominates (a factor of two unlikely); longer windows (four times
  the preview for half the bars); a fixed list of capacitors (the owner chose the slider); a
  linear slider (the physics goes by ratios, `√(C₁/C₂)` and `RC`, which a linear slider
  crowds into its first tenth); the capacitance on the power supply's element (a supply
  sets a source; a capacitor is a component, with its own symbol).
- **Where:** `crates/level/src/{lib.rs, placement.rs, solve.rs, analysis.rs, issues.rs}`,
  `crates/level/src/tube/{mod.rs, build.rs, issues.rs}`, `crates/game/src/{editor.rs,
  draw.rs, inspect.rs, legend.rs}`, `crates/game/src/ui/{controls.rs, mod.rs}`,
  `crates/game/src/level_editor/{tube.rs, limits.rs, check.rs}`, `crates/generator/src/
  main.rs` (`window`); tests `crates/level/tests/capacitor.rs`,
  `slider_ranges_hide_the_answer`; `scripts/designs/common.py` (`capacitor`,
  `capacitor_slider`, `tube_circuit(tunable_capacitance=...)`); `scripts/pairs.py`
  `tube_capacitor`.
- **History:**
  - 2026-11-26: chosen by the owner (a capacitor, on a logarithmic slider) and built.

## DEC-45: Thermal noise, the Heat and noise arc's introduction

- **Status:** in use (since 2026-11-26)
- **Area:** level design
- **Choice:** two strips with thermal-wall contacts (DEC-43), each grounded at its left end, a
  floating contact at its right end: A (4 × 4) the reference, B (4 × 8, short along the
  current and wide: a geometric magnetoresistor) with the player's capacitor on its contact
  (a log slider 0.03–3, DEC-44) and a kicker 2 above it swinging ±40 as a square wave of
  period 16; the whole board in the player's solenoid (±16). The metal at density 4 (step
  0.028, `ω_p dt` 0.2), thermal speed 2, ℓ 1, 12.5 macroparticles per area. Goals folded at
  the kicker's period over t = 60–420 (DEC-42's fold): B's spread over A's, the kicks' mean
  response removed (`√(C_A/C_B)`: the capacitor), and the mean response's 1/e time (`R(B) C`:
  the field, once the capacitor is set): the ratio 0.4–0.8 (wide: each run's spread ratio
  scatters by about `√(τ_B/T)`, 8 %, and the verdict's bar is 1.5 times the two runs'
  difference), the decay 2.55–4 (precise: 1–2 % between seeds; 2.5–7 % between the
  resolutions in the field). The reference: capacitor 0.75, B = 11.
- **Purpose:** DRUDE.md Phase 2 item 1 as the owner designed it (2026-11-05): the noise's
  size is `kT/C` whatever feeds the contact, the resistance sets only its pace; the two goals
  pin C and R separately. Here the resistance is the field's: classically a magnetic field
  does no work and leaves thermal equilibrium as it was (Bohr–van Leeuwen), so the field
  slows the noise without changing its size, which the level shows (at capacitor 1 the ratio
  0.545, 0.509, 0.572, 0.476, 0.535 and the decay 1.09–5.02 at B = 0–16).
- **Alternatives:**
  - The player's cuts as the resistance (the plan): a slit is a capacitor at these
    frequencies (its faces a screening length apart, about 0.6 across a slit 4 long, as much
    as the contact's own capacitance), so a full cut through one of three parallel branches
    raised the decay 1.2-fold where 1.5 was expected; and a partial cut's neck has a
    resistance that changes with each realization (cut 6 of 8: decays 2.57, 1.92, 1.61, 1.71
    over four seeds; preview against verification −24 % to +23 %), where the uncut strip
    agrees across seeds to 1 % (`prototypes/noise/DESIGN.md`).
  - The levels' metal (density 2): R0 C0 ≈ 1.4 puts the answer's pace near 5 and the ratio's
    statistical error (about `√(τ_B/T)`) near 12 %.
  - A grounded plate as the capacitance (`LEVEL_CHECKS.md`: 15 % at most); one kick's decay
    (16 % between seeds); the noise's pace as the goal (12–17 %).
  - The reference strip in the field too is a choice of necessity (the solenoid fills the
    board): its own pace slows, its size does not.
- **Where:** `scripts/designs/components.py` (`thermal_noise`), `scripts/designs/curriculum.py`
  (the arc *Heat and noise*), `scripts/reality.py`, `crates/game/src/scales.rs` (the noise's
  lines), `levels/129_thermal_noise.json`; `prototypes/noise/` (`proto3.py`, `proto4.py`,
  `scan3.py`, `runs3.out`, `DESIGN.md`).
- **History:**
  - 2026-11-26: designed (the owner chose the level and the capacitor; the field instead of
    the cut chosen here, the cuts measured first).

## DEC-46: Real 3D physics, reduced by a symmetry where the phenomenon allows

- **Status:** in use (since 2026-10-07; restated by the owner 2026-11-27)
- **Area:** physics
- **Choice:** the physics is always that of a 3D problem. Each phenomenon is computed in the
  most economical form that still shows it exactly: the 3D problem reduced by a symmetry
  where the phenomenon allows. In use: the *mirror slice* (the particle levels: charges in
  a plane of symmetry, motion in it, the real `1/r²` field) and *z-invariance* (the tube
  world: line charges, `−2λ ln r`, 2D boundary elements and grids). The goal is an engine
  able to compute in full 3D; the views are 2D for now. Other reductions may be added (axial
  symmetry, for instance); what no reduction can show waits for full 3D. Flat physics that
  no symmetry of a 3D problem justifies (a `1/r` field between point charges in a plane) is
  excluded.
- **Purpose:** most of the physics shown at a cost that keeps the levels interactive,
  without a physics no 3D system has (the owner, 2026-11-27: the symmetry that reduces the
  computational cost is the most efficient way to show most of the physics).
- **Alternatives:** full 3D everywhere (SPEC.md's first rule, "physics is always truly 3D":
  the 3D fields of metals and of thousands of carriers would leave the tubes and the metals
  out of reach for now); flat 2D physics (excluded from the start).
- **Where:** SPEC.md §2.1 and §4; PHYSICS.md §2.11 (the z-invariant world); docs/TUBES.md
  (Decisions 2026-10-07, 1); docs/DRUDE.md (Model).
- **History:**
  - 2026-09-25: SPEC.md (draft v2): physics always truly 3D, the 2D mode a mirror slice of
    the 3D world.
  - 2026-10-07: the owner allowed only 3D physics a symmetry justifies; the tubes became
    z-invariant (docs/TUBES.md).
  - 2026-11-27: restated by the owner in resolving the design documents' audit (S1, which
    found SPEC.md still saying "always truly 3D"): the aim stays full 3D, the views are 2D
    for now, reductions by symmetry where the phenomenon allows (possibly others than
    z-invariance), full 3D later for what cannot be reduced. SPEC.md §2.1 and §4 say so now.

## DEC-47: Wave optics on the shared FDTD (the z-invariant world)

- **Status:** planned (chosen 2026-11-27; not built)
- **Area:** physics, numerics
- **Choice:** SPEC.md §8's wave optics in the z-invariant world's FDTD (`physics::fdtd2d`:
  Yee, the CPML border, perfect conductors), extended by a permittivity `ε(x)` and its
  dispersion `ε(ω)` (Lorentz or Drude media), the `E_z` polarization, light sources, and
  goals on intensity and spot size. The preview and the verdict are the same solver at two
  resolutions, the goal met with an error bar from their difference (as tube runs, SPEC.md
  §2.3); the grid's numerical dispersion is measured and stated. Test references: Mie series
  for cylinders, the Fresnel coefficients (with total internal reflection and its
  evanescent wave), Sommerfeld's half-plane diffraction. First step (docs/HANDOFF.md,
  *Optics*): a light source, an intensity goal, the field deciding the verdict, tube levels
  without a cathode; first levels a double slit, a waveguide's cutoff, a cavity's resonance
  (about 1–1.5 weeks; SPEC.md §8's whole list 6–9 weeks).
- **Purpose:** the owner's principle (2026-11-27): extend the shared engine, a separate
  world or solver only when necessary or very inefficient, so that optical elements
  cooperate with the metals, carriers and beams of the same world.
- **Alternatives:** the frequency-domain boundary integral solver SPEC.md §8 planned
  (Helmholtz kernel, Hankel functions, Müller or PMCHWT formulation): exact up to its
  boundary discretisation and an extension of the electrodes' BEM, but a second solver
  beside the shared field, for steady states only (pulses by Fourier synthesis), and coupled
  to none of that world's charges.
- **Where:** SPEC.md §8 (*Optics*: Model, Method); docs/JACKSON.md (F:optics);
  docs/HANDOFF.md (*Optics*); `crates/physics/src/fdtd2d.rs`; playbook P-18.
- **History:**
  - 2026-10-05: SPEC.md §8 planned optics with a frequency-domain boundary integral solver,
    FDTD for pulses and animation.
  - 2026-11-27: changed to the shared FDTD by the owner's principle (the design documents'
    audit, S8). The FDTD exists and runs over the tube world's metal outlines; a 2D run of
    ~10⁹ cell updates takes seconds; Klystron's field maps (200 × 88 cells, c = 1200)
    measured 2.9e8 cell updates a second on the CPU (8 cores, f64), 2026-11-27.

## DEC-48: The GPU may run the full-wave solver

- **Status:** in use as a rule (since 2026-11-27), widened the same day to any simulation
  (history); nothing built on the GPU yet
- **Area:** numerics
- **Choice:** the GPU, until now for visuals only, may also run a full-wave solver (the
  FDTD) where that brings a clear benefit without slowing the visuals much (the owner,
  2026-11-27). How its results stay reproducible where they decide a verdict is settled when
  such a solver is designed: golden hashes, the run cache and the heavy tests' selection
  rely on bit-for-bit runs, and WGSL has no f64 and leaves fused multiply-adds to the
  driver's compiler (options: the verdict's run on the CPU's f64 path, or a GPU scheme shown
  deterministic).
- **Purpose:** speed for the wave stages (optics, the carriers' full electrodynamics,
  cavities and waveguides): FDTD is bound by memory bandwidth, which the GPU has.
- **Alternatives:** display only (the audit's proposal: no GPU for any field that can
  decide a verdict; the owner chose otherwise); the CPU only (`fdtd2d`, f64, deterministic).
- **Where:** CLAUDE.md (the authoritative path); SPEC.md §8 (Metals); playbook P-12.
- **History:**
  - 2026-11-27: chosen by the owner (the design documents' audit, S7), after measuring the
    GPU's load (AMD Radeon RX 9070 XT; the game's capture mode, its 1400 × 860 window,
    Windows' per-process GPU counter): busy 33 % at ~845 frames a second without a map
    (~0.4 ms a frame), 43 % at ~353 with Relativistic beam's retarded-field map (~1.2 ms),
    the frame rate bound by the CPU; at the 165 Hz display that leaves ~80–93 % of its time
    (fullscreen 1440p, three times the pixels, not measured). Estimated from the card's
    ~640 GB/s: ~5–10 billion f32 cell updates a second on large grids, against the CPU's
    0.29 billion (DEC-47).
  - 2026-11-27: widened by the owner: not only a full-wave solver; the GPU may take part in
    any simulation where that gains performance, for example a first solve that the CPU
    then refines in an iterative algorithm, as long as it creates no bottleneck for the
    visuals. The reproducibility condition stays, to be settled with each use: a CPU
    refinement started from a GPU's guess stops (at its tolerance) on an iterate whose last
    bits depend on the guess, and the guess differs between GPUs and drivers, so where such
    a run decides a verdict or a golden hash its design has to rule that out (the GPU only
    in previews and display runs, a CPU result independent of the guess, or a GPU scheme
    shown deterministic).

## DEC-49: The preview's and verification's budgets per world

- **Status:** in use (since 2026-11-27)
- **Area:** tools, interface
- **Choice:** the resource meters' Preview and Verification budgets are the level's world's
  (`Cost::tube`, set from `Level::is_tube`). Flight levels (particles, beams) keep theirs:
  fine to 0.2 s and high to 1 s for the preview, 3 s and 20 s for the verification. Tube
  levels follow the owner's timing rule (CLAUDE.md, 2026-11-02): the preview run to the
  goal's window end fine to 30 s and high to 60 s, the verification fine to 3 minutes ("a few
  minutes") and high to 6, so that a level within the rule shows fine, one within the 100 %
  allowance high (it needs the allowance's reason), and one beyond it over (the sandbox
  warns, `generator check` prints Over). The meters' hover text states each world's rule.
- **Purpose:** one budget for a level's timing. `cost.rs` held 1 s and 20 s for every level
  while the owner's rule gives tube levels 30 s and minutes: most of the metals' levels
  showed over (previews up to 33 s and verifications up to 134 s in the timing audit,
  docs/LEVELS.md, though all keep the rule), and Thermal noise (42 s, 169 s) by design (the
  design documents' audit, T2).
- **Alternatives:** the tube budgets for every level (flight levels answer within a second,
  the live preview SPEC.md §3 asks for: 30 s would hide a slow flight); separate meters for
  the time to the first streamed frame (TUBES.md's decision 4 of 2026-10-12 named it, but the
  rule bounds the preliminary answer, and the stream's rate is checked by `EM_TIMING`, DEC-39);
  3 minutes read as 5 (a few minutes: the slowest verification, Thermal noise's 169 s, fits
  either way; the stricter one keeps the allowance meaningful).
- **Where:** `crates/level/src/cost.rs` (`TUBE_PREVIEW_GOOD` and the others, `Cost::meters`;
  test `budgets_per_world`); CLAUDE.md (Resource budgets); docs/TUBES.md (question 4).
- **History:**
  - 2026-11-27: chosen (the owner's decision on the audit's finding T2). Thermal noise's
    preview, 42 s, shows high and its verification, 169 s, fine.

## DEC-50: Testing for the least total time

- **Status:** in use (since 2026-11-27)
- **Area:** process, tools
- **Choice:** the owner's criterion (2026-11-27): the testing architecture minimizes the total
  time spent on testing over the project's life (the time checks hold up work or occupy the
  machine, the time spent running, watching and maintaining the tooling, the time lost to
  defects found late), with nothing reaching `main` before every check its changes can affect
  has passed. What it decided, measured on the records of the last full run:
  1. One heavy test per level (`level::<level>`, `crates/level/tests/per_level.rs`): its
     reference flown once (a tube level: the preview's run and the verification's), and the
     verdict, the radiation checks and the golden hash taken on those runs. Determinism by
     reproduction: a hash equal to the file's reproduces another process's run; one that
     differs is computed a second time in the same process before it is reported, and
     recorded, so `UPDATE_GOLDEN` writes it without running again.
  2. Selection by inputs alone (`scripts/affected.py`): the engine's code without comments,
     layout or unit tests (any change selects every test), the build's global inputs, the
     level's physics, its golden entry. No coverage.
  3. The heavy tests once per batch: before a push to `main`, and before a long computation
     builds on a changed engine; not before every commit. The sample (one level per feature,
     `crates/level/tests/sample.txt`, by slug) is a quick check where one helps, not a rule.
  4. Each commit's checks by what it changed (`affected.py note`): none for documents; mypy
     and pytest for the scripts; fmt, clippy and the fast tier of the crates it can affect
     for Rust code, a Cargo file or a level file.
  5. CI's sample by slug, its job failing on a slug that names no level or a test that runs
     nothing, and computing (`EM_TEST_FULL`).
- **Purpose:** the owner (2026-11-27), after T2 had run 1 h 30 min of heavy verdicts and was
  set for 6 h of coverage for a file no heavy test executes: "why are we constantly running
  heavy tests? ... I cannot believe that the changes you make require everytime running 10
  hours of tests", and then "What solution will save the most total time spent on the testing
  related tasks while still ensuring that the code works properly? That should be the
  optimization criterion on the testing architecture in this repo." Measured: the heavy tier
  took 5.87 test-hours (about 1.5 h of the machine), 95.9 % of it the 21 metal levels',
  3.1 % the other tube levels', 1.0 % the flight and beam levels'; a level's five tests
  computed its runs four times (`golden::` once, `reference::` once, `repeated::` twice); the
  coverage took 100.5 h of instrumented single-thread runs (6–10 h of the machine), stale in
  full after any change to the tube engine's shared files, which every test executes; of the
  month's 20 engine commits 16 selected all 533 tests even with declarations followed by
  name. An engine commit thus cost 8–11.5 h of tests, against 24 min (1.31 test-hours) for the
  whole tier now, run once per push.
- **Alternatives:**
  - coverage by function (proposed the same day): narrower, but every refresh would still cost
    about four times the verdicts it spares, and the tube step every test runs changes with
    most engine work;
  - coverage by file with declarations followed and coverage carried over (`b52ce4e`): it
    narrowed 4 of the month's 20 engine commits;
  - the heavy tier before every commit at its new cost: 20–25 min times the engine commits
    (61 in September, 87 in October), where one run before each push keeps `main` as safe; a
    failure in a batch is found by running the failing levels' tests on its commits (minutes);
  - the sample after every engine commit: about 3.5 min each, to spare now and then the
    15–30 minutes of finding at the push which commit changed a result: worth it only if more
    than one engine commit in five or so changed results unintentionally;
  - no in-process repetition at all: a hash written to the file would never have been
    reproduced, and a level whose results depend on the process's history would go unseen;
  - the heavy tier in CI on pushed branches (the repository is public: GitHub's runners are
    free): it would free the machine, but needs work branches pushed (the owner's call), the
    tier split across jobs, and hours of latency on four-core runners; the next step if the
    tier grows;
  - a map from engine modules to the levels that use them, kept by hand: it goes stale
    silently (DEC-16's alternatives).
- **Where:** `crates/level/tests/per_level.rs`, `crates/level/tests/sample.txt`,
  `scripts/affected.py`, `.github/workflows/ci.yml`; `docs/TESTING.md`, CLAUDE.md § Workflow;
  the playbook's P-7.
- **History:**
  - 2026-11-27: chosen. The first full run of the merged tests: 129 ok in 23.7 min (1.31
    test-hours against 5.87; about 20 min with the longest first), every golden hash
    unchanged; the sample: 15 levels, 392 s of tests, about 3.5 min. Removed: the instrumented build and its records (`scripts/coverage_rustc.py`,
    `refresh_coverage.py`), the item parser and the coverage carry-over of the same morning
    (`b52ce4e`): about 850 of `affected.py`'s 1321 lines. Found on the way: CI's golden job
    named its levels by number, and the two renumbered on 2026-11-05 (Laminations, Inverter)
    matched no test (`--exact` with no match runs nothing and passes), unchecked on Linux
    since.
  - 2026-11-28: a bug escaped every check: the tube maps' f32 rounding (DEC-54), a speckle
    as large as the field on Plasma resonance's electric map, seen by the owner. No check
    looked at the displays (the rules covered "algorithms that implement physics", and the
    maps counted as visual only), and the agent's capture review took the speckle for the
    carriers' noise. The rules now hold displays to the physics rules, add the equations'
    structure (locality, continuity, Gauss's law) as a fifth mandatory class, and forbid
    calling anything physical before a test that could refute it (CLAUDE.md; playbook
    P-19). The check added, in the game's fast tier: `tube_map_rounding_stays_below_what_
    shows` (milliseconds; it fails on the old order). The full heavy run the escape rule
    asks for was not made: the heavy tests fly levels and never touch the maps, so it
    could find nothing of this class (the rule's purpose, finding what else escaped, is the
    audit of the other displays under the new rule, HANDOFF.md, not a rerun).
  - 2026-11-28, later: the owner judged those rules too specific to catch the next error of
    the kind ("more about approach than a table of rules"; the symmetries, too, are examples
    that must hold, not an exhaustive list). Rewritten as an approach: every computed
    result, shown or deciding, agrees with what is known independently, chiefly a set of
    tractable approximations whose domains together cover the system, a disagreement
    resolved by predicting what each neglects; and a rule for generating new guides from
    failures (generalize the instance to its class and to every place it can occur, then
    apply it there). CLAUDE.md, playbook P-19; the audit in HANDOFF.md widened from the
    displays to every result checked only by the method that made it.
  - 2026-11-29: the audit's first part, the particle levels' maps against the flight's own
    field (DEC-55), found four escapes: the display mesh's electrodes up to 14 times what
    shows off the flight's field (its error had been measured, 4.2e-3 of a plate's
    potential, and "stated in the legend": a gap disclosed, not resolved, and judged by a
    fraction that sounded small rather than by what it shows beside the drawn path); the
    ferrites missing from the magnetic map, and a circuit's electrodes frozen at their bias
    (no check compared a map with the physics across every source and time; the audit of
    2026-09-28 looked at renders for NaN and saturation); NaN in the physics' panel
    integral on an electrode's edge (a point no flight reaches, the contact shell, but a
    picture does). The guide amended (CLAUDE.md's agreement rule, playbook P-19): a shown
    result is judged against what it is shown beside, at the same state and time, with
    every source, in units of what shows; disclosing a gap does not resolve it. Applied:
    the field lines, the total view and the probe follow the flight's field and time; the
    tube levels' maps, their numbers and the radiation view are the audit's next items.
    The heavy run for the physics change: before the push.
  - 2026-11-30: the audit's radiation view (DEC-58), checked as drawn (the window read back
    against the CPU's f64 colour), found six escapes: the energy flow's f32 underflow (its
    factors ~1e-8 and ~1e-7 in the game's units; the GPU flushes the square of their product
    to zero a few decades under the saturation), the static grid's bilinear mask of the
    bodies and its zeros inside them, the coils', magnets' and electrodes' fields on a grid
    coarser than their variation, B formed as n × E/c (its n × n parts cancelled in f32 at
    small β), and the charges' field added to the waves view. Why the guides missed them: no check
    compared this view with anything; and the maps' checks, which the rule's audit had just
    written, emulate their shaders in f32 on the CPU, whose arithmetic keeps subnormals: a
    kind of check that redoes the method in another arithmetic cannot see the method's own.
    The class: a result checked through a re-implementation rather than as produced. The
    guide amended (CLAUDE.md's agreement rule, playbook P-19): the result checked is the one
    produced, in its own arithmetic; a picture is checked as the GPU drew it. Applied: the
    radiation views (the sweep, every particle level); the obvious instances in the other
    shaders (the tube maps' |S| and |E| now divided before their squares); the potential and
    tube maps' readback is the next item (HANDOFF.md). No heavy run: no engine or level
    change.
  - 2026-11-30, night: an escape from that check itself. The display audit sampled ~20 000
    of a view's ~560 000 uncovered pixels (3 %). Moving the electrodes off the total view's
    grid near their panels (DEC-58's history) passed it at 140 000 pixels, but the two
    pictures, grid and exact panels, differed by up to 4 steps: checked at every pixel, the
    grid's version had 86 over the range (Beam pipe's |E|, beside nulls of |E| 3–4 cells
    from the plates, where the grid's error, ~1e-4 of the electrodes' field, is large
    against the total on the logarithmic scale), of which the sample had met one. Why the
    guides missed it: they named what to compare and in which arithmetic, not where; a
    sample finds what is spread, and this defect is confined to a few pixels. The class: a
    result checked at a sample where its defects can be local (a null on a logarithmic
    scale, an edge, a seam between two methods). The guide amended (CLAUDE.md's agreement
    rule, playbook P-19): checked wherever it shows, a full check made cheap without
    changing its verdict rather than thinned. Applied: the audit checks every uncovered
    pixel, the footprint evaluated only where the shown pixel is more than a step from its
    centre's colour (the same verdict: the range always holds the centre); the other places
    of the class are the maps' f32 emulations on 50 × 50 points
    (`particle_maps_agree_with_the_physics`, `tube_maps_agree_with_the_run`; the tube
    levels' electric map is logarithmic too), whose readback at every pixel is the audit's
    next item (HANDOFF.md).
  - 2026-12-01: an escape in a check's own tooling, caught before it hid anything: the
    display audit's sweep counted as passed four tube levels' captures that wrote no report
    (the display powered off, its monitors were removed, Bevy closed the windows and the
    captures exited cleanly; the summary read the reports that existed). The independent
    knowledge it missed: which reports each capture must write, and that only the run that
    just passed may supply them. The class: a check judged by its exit status alone, its
    outputs read apart from it. Its other place, the heavy tests' job (`affected.py`, the
    other user of `runner.py`), already requires its test's "1 passed" in the output (a name
    the program does not list runs nothing and exits 0). Now
    the sweep keeps the display on, the summary takes a report only from its capture's last
    passing run (the runner's ledger, `display_audit.missing`), and a capture that passed
    without its reports runs again (`runner.forget`); playbook P-19.
  - 2026-12-01, night: the sampling class again, over time: the tube maps' audit sweeps
    one time a level (the verification window's end) and the emulation test one (t = 1);
    Self-inductance's potential map speckles over the range at t = 17.98 and 18.98 (up to
    1.7 of what shows; DEC-58's open item 6), clean at both. A map's sums change with the
    state (the charges' layout, the potential's unit), so a state is a sample like a pixel:
    the guide's "wherever it shows" covers the times shown. To apply (HANDOFF.md): several
    times a level in one capture, as its maps are (`EM_MAPS`).
  - 2026-12-01, day: applied. Each tube map and meter is audited at a third, two thirds and
    the whole of its verification window's end in one capture (`EM_TIMES`, DEC-58's
    history); CLAUDE.md's guide now says "and whenever it shows" (playbook P-19). At the
    meter's other pictures it found one more pixel (Self-inductance at t = 19.48: the
    background rectangles' closed form, DEC-58's history).

## DEC-51: Tuned tank (level 127): Ringing tank's circuit driven at its resonance

- **Status:** in use (since 2026-11-27)
- **Area:** level design
- **Choice:** Ringing tank's parallel tank (a coil L = 7.5 from the player's supply to the
  long strip's left contact, a capacitor C = 1.5 from it to ground, the strip's right contact
  grounded; no series resistance) driven by the player's sine `A sin ωt`: the supply's level
  sets `A` (±10), its frequency slider `ω` (0.1–3, logarithmic; DEC-30). The goal: the tank
  node's swing (half its peak-to-peak) 25–45 over t = 120–190, five periods after the drive
  starts, when the start-up ringing (its decay time 2Q/ω₀ ≈ 34) is down to ~3 %. The
  reference A = 8, ω = 0.26.
- **Purpose:** the AC arc's resonance (DRUDE.md Phase 2 item 2, the plan of 2026-11-26): the
  player finds the frequency the tank rang at in Ringing tank and drives it there. The node's
  response `H = 1/(1 − ω²LC′ + iωL/R)` is 1 far below resonance (the coil shorts the
  capacitor's side to the supply), Q ≈ 4.4–4.8 at it, and falls as 1/ω² above it; with
  `A ≤ 10` no frequency more than ~15 % from resonance reaches the goal, so the two controls
  interact (the swing is `A |H(ω)|`): a larger amplitude slightly off resonance or a smaller
  one on it. Measured (`generator window`, the preview): A solves on 5.5–9.0 at the
  reference ω (17.5 % of the slider; −9 to −5.5 alike), ω on 0.234–0.285 at the reference A
  (5.8 % of the logarithmic slider); A = 10 at ω = 0.12 swings 12.4.
- **Alternatives:** the oscillation's amplitude at a fixed ω as the goal (Ringing tank's
  measure: it would need the level to name the answer's frequency, and it rejects the
  drive's own swing off that frequency); the strip's heat (the same resonance as the swing
  squared, less direct than the voltage across the tank); the supply's offset on the slider
  with a fixed amplitude (`supply_offset`: the offset does nothing to the swing, so the level
  would have one control); a ±50 amplitude slider (Ringing tank's: A = 20 off resonance would
  reach the goal at ω ≈ 0.12, the tank unused); a window from t = 5 (the start-up transient
  beats with the drive off resonance and inflates the swing); the goal 25–40 (the peak at
  A = 8, 38.2, too near its top).
- **Where:** `scripts/designs/components.py` (`tuned_tank`), `scripts/designs/curriculum.py`
  (the AC arc's intermediate tier, before Field-tuned damping), `scripts/reality.py`,
  `prototypes/tuned_tank/proto.py`, `docs/LEVELS.md`.
- **History:**
  - 2026-11-27: designed. The reference verified 38.00 ± 0.35 (preview 38.24); preview 16.2 s,
    verification 77.4 s, the field maps 14 time units a second. The levels after it moved up
    one number (Field-tuned damping to 128, Lock-in Hall to 129, Thermal noise to 130), their
    files and golden hashes unchanged.

## DEC-52: A uniform electric field over the board, its source the envelope

- **Status:** in use (since 2026-11-27)
- **Area:** physics, level format
- **Choice:** `TubeSpec::uniform_field` (a source and a direction): a uniform field `E(t) ê`
  over the board, a long wave seen quasi-statically (no magnetic part, no retardation), its
  potential `−E(t) ê·(x − x₀)` zero at the board's centre (`physics::tube::UniformWave`).
  Its source is the level's envelope, whose walls hold the field's potential (as a field
  cell's plates and guards do); without an envelope it comes from infinity. Every other
  electrode answers it as it answers the particles: its surface charge with the electrodes
  grounded in the field's potential (the envelope at it), per unit field, solved once per run
  (`TubeState::field_density`, `zinv::Electrodes::induced_by_segments`) and added each step,
  at the field's value, to the particles' induced charge that the circuits, the floating
  electrodes, emission and the push use. The carriers feel it in the push
  (`Tube::drive_field`, with the solenoid's induced field), and its work is booked with the
  drive's (an isolated metal's heat, DEC-34). The editor's tube section has its control
  (source and direction); `level::model` names the approximation.
- **Purpose:** DRUDE.md Phase 2 item 4, the owner's choice of 2026-11-27 after the plan's
  quick AC levels did not fit the engine: a metal's response to a general field (an isolated
  plate polarizes and resonates at its plasma resonance, a ring shields its hole: a Faraday
  cage), and the receiving antenna and crystal radio after it.
- **Alternatives:** the electrodes all grounded in the field, the envelope too (the first
  version: a grounded closed envelope shields the board, and the field inside it was
  cancelled, measured on Self-inductance's board: 0.04 of it in the ring's hole at the first
  frame); the field applied to the particles alone (the electrodes would not answer it: a
  floating electrode's induced dipole, a held one's current, missing); a pair of large driven
  plates in the level (an explicit capacitor: the board's own electrodes would have to make
  room, and its field is uniform only between them); the field's image charge at the
  potentials' time `t + dt` (the circuits' update) instead of the step's `t` (the particles'
  images are at `t`: the push would mix two times); an AM waveform now (it waits for the
  crystal radio, which needs it).
- **Where:** `crates/physics/src/tube/{mod.rs, fields.rs}` (`UniformWave`, `Tube::e_wave`,
  `with_field_density`, `drive_field`), `crates/physics/src/zinv.rs`
  (`induced_by_segments`), `crates/level/src/tube/{mod.rs, build.rs, run.rs, issues.rs}`
  (`UniformField`, `TubeRun::e_wave`), `crates/level/src/model.rs`,
  `crates/game/src/level_editor/{tube.rs, check.rs}`, `crates/game/src/probe.rs`; tests
  `crates/physics/tests/uniform_field.rs` (U1–U4; the references `prototypes/uniform_field/`
  `dh_plate.py`, `kinetic.py`, `hydro_plate.py`), `level/tests/tubes.rs`
  (`a_uniform_field_reaches_the_board_and_polarizes_a_plate`); `scripts/pairs.py`
  (`tube_uniform`); PHYSICS.md §2.11 (*A uniform field*), §9 (Y32, Y33).
- **History:**
  - 2026-11-27: chosen. U1: a floating rod's dipole within 0.052 % of `E₀a²/2`, reversed and
    doubled bit for bit; U3: an empty envelope holds `E₀ x̂` to 1e-9, a rod inside within
    0.96 % of the free dipole; U2: an isolated plate's dipole 0.976 ± 0.02 of the Debye–Hückel
    continuum's, its middle screened (−0.03 ± 4 % of E₀). Existing levels unchanged bit for
    bit (no field: the same arithmetic). No player control yet: the field's amplitude and
    frequency on a supply come with the first level that needs them (Plasma resonance).
  - 2026-11-28: the AC response validated (U4, PHYSICS.md §2.11): an isolated plate's `χ(ω)`
    against the kinetic theory of the same metal (`prototypes/uniform_field/kinetic.py`: its
    Boltzmann equation's bulk response, the specular walls unfolded by Kliewer and Fuchs'
    method), within 2.4 % at nine frequencies on two metals (an overdamped one; a dense one
    with a long free path, through its peak). The first reference, the hydrodynamic model of
    the same metal (`prototypes/uniform_field/hydro_plate.py`), lay 6–9 % off at the dense
    metal's peak: a fluid's pressure misses what the carriers crossing the screening layer
    do. The first exploration's reading of that metal's broad peak (wall scattering, the
    strong drive; `driven_plate.rs`) was wrong: a square's corners spread its resonance over a
    band of modes, and the response is linear.
  - 2026-11-28: the player's control: `UniformField::terminal`, a node where the player's
    power supply sets the source's level (`limits.uniform_fields`, a sine's amplitude) and a
    sine's frequency (`limits.supply_omegas`), as the solenoid's terminal does
    (`SupplyTarget::UniformField`); off, the source as written, at rest (DEC-12; test
    `switched_off_supplies_drive_nothing`); a supplied field's run bit for bit the written
    one's (`a_supply_powers_the_uniform_field`). On the board: the terminal a yellow arrow
    between two plates' bars along the field's direction (hover: its inspection), and while
    the field is on, arrows along the board's edges with its direction and size at the time
    shown (a legend row). Alternatives: a tunable electrode pair making the field (a
    capacitor: the board's electrodes would have to make room, and its field is uniform only
    between them); a level-wide slider outside the board (no place to click, unlike every
    other supply). Two hover and model texts from step 1 had lost their line continuations
    (runs of spaces inside the strings; a scripted edit's backslashes): fixed.

## DEC-53: Plasma resonance (level 128): an isolated plate driven by the uniform field

- **Status:** in use (since 2026-11-28)
- **Area:** level design
- **Choice:** an isolated plate 16 × 16 of a dense metal with a long free path (U4's resonant
  metal: density 8, thermal speed 2, mean free path 4, 25 macroparticles per area; the step
  0.019, `ω_p dt` = 0.19) in the board's uniform field `E₀ sin ωt` along x (DEC-52), from the
  player's supply on its terminal: `E₀` on ±1, `ω` on a logarithmic slider 0.3–11. The board
  32 × 30, the plate 8 cells from the envelope on every side; a cold floating electrode (the
  model needs one, OP-1). The goal: the plate's heat (the field's work on its carriers) 180–400
  per time over t = 10–50; the reference `E₀` = 0.8, `ω` = 5.5. Arc *AC and induction*,
  after Tuned tank (its two sliders), level 128 (the later three move up one).
- **Purpose:** DRUDE.md Phase 2 item 2's Plasma resonance, on the field built for it
  (DEC-52): the carriers' own oscillation, set by their density and the plate's shape, found
  by the frequency and fed by the amplitude. The plate absorbs `(ω/2)|Im χ| E₀²`: about
  537 E₀² at the peak (ω ≈ 5.5), ~70 E₀² at ω = 4; off the band even `E₀` = 1 falls short, so
  the two controls interact (as Tuned tank's). Measured (`generator window`, the preview):
  `E₀` solves on 0.59–0.855 at the reference ω (13.3 % of the slider; −0.825 to −0.65 alike),
  ω on 4.99–6.41 at the reference `E₀` (6.9 % of the logarithmic slider); verified 346.0 ±
  7.4. Preview 13.6 s, verification 53.4 s, the field maps 1.10 units a second.
- **Alternatives:** the board 24 × 22 (the plate 4 cells from the walls: the envelope, the
  field's source, holds the images of the plate's charge and pulls the peak to ω ≈ 4.5, a gap
  mode more than the plate's own) and 40 × 38 (12 cells: the peak at ≈ 6, near the plate
  alone's 6.1; a board half again as wide on screen for little); the plate's dipole read by a
  floating electrode as the goal (the applied field's own swing mixes into its potential
  wherever it stands but on the axis across the field, where the dipole's field vanishes too);
  the frequency slider to 30 (three times `ω_p`: the field maps' speed of light follows the
  fastest frequency a level allows, `fastest_frequency`, and at 30 they ran 0.41 units a
  second against the rule's 1; 11 still reaches past `ω_p`); the reference `E₀` = 0.75 (ω then
  solved on 5.13–6.23 only, 4.2 % of the slider then 0.3–30); the levels' metal (overdamped:
  no peak, U4); a disc (one sharp peak at `ω_p/√2`, but the model's metals are rectangles).
- **Where:** `scripts/designs/components.py` (`plasma_resonance`, `PLASMA_METAL`,
  `PLASMA_STEP`), `scripts/designs/curriculum.py`, `scripts/reality.py`,
  `levels/128_plasma_resonance.json`, `prototypes/plasma/field_proto.py` (the design's scans),
  `crates/game/src/scales.rs` (ω/ω_p, the field's amplitude in qEℓ/kT); docs/LEVELS.md.
- **History:**
  - 2026-11-28: chosen.
  - 2026-11-28: its introductions named (the owner asked whether an earlier level introduces
    it, else to make one): no level introduces the electric field's terminal alone, but each
    part of the level has one. Eddy currents (118) is the same level with a magnetic field (a
    plate alone in a field the player swings from a terminal in the corner, its heat the
    goal); Tuned tank (127), just before, drives a resonance with the same two sliders;
    Jackson §16.8: resonance (86) drives a bound charge at its natural frequency (the plasmon's
    carriers bound by their own charge); Polarised sphere (16) separates a neutral conductor's
    charges in a field. The description now names Eddy currents and Tuned tank; no
    Polarization level before it.

## DEC-54: The tube maps' f32 sums: a metal's charges interleaved, the electric field summed directly

- **Status:** in use (since 2026-11-28)
- **Area:** display (numerics)
- **Choice:** the tube map's shader sums its items in f32. A metal's carriers (merged per
  bin, `map_frame`) and its background cells are sent interleaved, sorted by the 1 × 1 cell
  they lie in (`potential::tube_params`, `METAL_ORDER_CELL`), so that the running sum stays
  near the cells' small net charges; the electric map sums a tube level's segments' and line
  charges' field term by term (`tube_field` in potential.wgsl: `2λd/(d² + ε²)`, and a
  segment's derivatives of its potential's closed form) instead of differencing their
  potential; the 3D sources keep their differences.
- **Purpose:** the maps must agree with what is known independently (CLAUDE.md): far from
  its sources a field is the coarse-grained source's, its multipoles, and smooth. Sent apart, the carriers' and the background's
  sums climbed to ~1e4 at a pixel and cancelled; the rounding (~0.02) differed from pixel to
  pixel, and the electric map's difference over 0.04 turned it into a speckle as large as
  the field everywhere, in vacuum too (Plasma resonance; the owner's report, 2026-11-28).
  Measured (`tube_map_rounding_stays_below_what_shows`): the potential within 1.0e-4 (2.8e-2
  before), the field 0.00 % (interleaving alone left a weak far field 11 % off, over the
  10 % set from what shows).
- **Alternatives:** compensated (Kahan) summation in the shader (a GPU compiler may
  reassociate it away); f64 in the shader (unsupported or slow on most GPUs); merging each
  cell's carriers and background into one net item on the CPU (fewer items, but the cell's
  dipole lost, and the field still differenced); a larger softening (hides the rounding's
  scale, not its size).
- **Where:** `crates/game/src/potential.rs` (`tube_params`, tests), `potential.wgsl`
  (`tube_field`, `tube_potential`, `potential_3d`, `electric_colour`),
  `prototypes/map_rounding/f32_map.py`; PHYSICS.md §2.11 (*Display*).
- **History:**
  - 2026-11-28: chosen.
  - 2026-11-30: extended (DEC-56): the interleaving kept, the sums now by reference (each
    charge against its cell's centre, each cell's against its group's, the groups' against
    the sources' centre, under headers with the exact charges), the segments by groups with
    far ones as multipoles; the potential within 4.9e-5 here, and every tube level's maps
    within what shows against the run's field.
  - 2026-11-30: the carriers no longer merged (DEC-57): each cell holds its every carrier
    beside its background's exact rectangles (no quarter-cell lumps), so the interleaving by
    cell is now the cells themselves; the potential within 3.2e-5 here.

## DEC-55: The particle levels' maps show the flight's own field, at the time shown

- **Status:** in use (since 2026-11-29)
- **Area:** display (physics agreement)
- **Choice:** the potential and magnetic maps, the field lines, the total view's static
  part and the probe show the field the flight shown flies in: its electrodes on the
  preview mesh (0.5 cells) once the worker has built it (`Level::scenario_at`; the systems
  are cached by then, so the render thread rebuilds the field quickly), the display mesh
  (1 cell) only for the moment before; the ferrites on the magnetic map (the shader sums
  their panels' `−2σ ∂I/∂z`); a circuit's electrodes and coils and a ramped coil as they are
  at the flight time shown (`potential::params(…, t)`, `Electrodes::panels_shifted`; the
  total view's static grid split into the parts the circuit and the ramps scale, summed at
  the time shown). To keep the GPU's cost with 2.5 times the panels, the shader sums a
  panel farther than eight of the mesh's largest panel sizes as a point charge at its
  centroid, its first item (`PANEL_FAR`); the field lines and the static grid use the
  picture rule on the preview mesh.
- **Purpose:** what is shown together comes from the same model at the same state, judged
  by what shows (CLAUDE.md, agreement with what is known independently). Measured by
  `particle_maps_agree_with_the_physics` (the shader's sums emulated in f32 against the
  flight's f64 field, in units of what shows: a pixel at 0.01 cells, a speckle, a quarter of
  an 8-bit colour step), which found: the display mesh 1.2 to 14 times what shows off the
  preview's next to electrodes (the preview within 1.3 of the verification mesh), so the
  turning line and the contours stood off the drawn path; the ferrites missing from the
  magnetic map (680); Pulse sorter's charged plates never drawn (3000: the circuit's
  electrodes at their bias all flight long); NaN on an electrode's edge (the physics'
  `Panel::integrals`, fixed with it). Now at most 0.57 of what shows on 195 maps.
- **Alternatives:** a finer display mesh (the preview's, solved again on the render
  thread: seconds per change); projecting the preview's charge onto the display mesh (its
  far field right, its near field, where the gap was, not); clusters of panels by their
  multipoles (more code; the octupole term needs a large near zone); three-point sums for
  every preview panel (3.6 ms of GPU a frame against 1.7 on Tune the lens at 1400 × 860:
  ~100 frames a second at the owner's 1440p); rendering the static map once to a texture
  (Bevy plumbing, and still a cost while panning); the centroid from 6 panel sizes (0.54 of
  what shows) or 12 (0.13, more cost). The total view's grid recomputed at every frame
  (~1e8 panel evaluations) instead of summed by parts.
- **Cost:** the map 1.4–1.5 times the display mesh's on the GPU (Tune the lens: the frame
  2.3 ms against 1.7; Beam pipe 1.8 against 1.4); the field lines about twice as long, on
  their own thread (Power supply 2.0 s against 0.9, Tune the lens 9.1 against 5.2); the test
  36 s of the game's fast tier.
- **Where:** `crates/game/src/potential.rs` (`params`, `PANEL_FAR`, the test and its f32
  emulation), `potential.wgsl` (`potential_3d`, `ferrite_field`, `panel_grad_z`),
  `maps.rs`, `radiation.rs` (`StaticPart`, `static_parts`, `static_grid`, test
  `static_parts_sum_to_the_field`), `probe.rs`; `crates/level/src/scenarios.rs`
  (`scenario_at`); `crates/physics/src/bem.rs` (`panels_shifted`, `unit_system`),
  `panel.rs`; PHYSICS.md §2.7 (*Pictures*, *Ferrites*), §10.
- **History:**
  - 2026-11-29: chosen, in the audit DEC-54's escape asked for (HANDOFF.md).

## DEC-56: The tube maps draw the run's own field: rods, the applied fields, sums by reference

- **Status:** in use (since 2026-11-30)
- **Area:** display (physics agreement, numerics)
- **Choice:** the tube levels' potential and electric maps draw what `TubeRun::field_at` and
  `e_at` give (the probe and the field arrows shown over them), on the frame the map draws
  (merged above 1500 particles, `map_frame`): each line charge a uniformly charged rod of
  radius ε (Coulomb's beyond it); the board's uniform field (DEC-52) and an AC solenoid's
  induced field added (`PotentialParams::uniform`, `induced`). The f32 potential is summed by
  reference: line charges by group (the particles outside metals; the metals' carriers and
  background) and by 1 × 1 cell under headers carrying the exact charges, each charge
  `−λ ln(r²/R_c²)`, each cell `−Q_c ln(R_c²/R_g²)`, each group `−Q_g ln(R_g²/R₀²)` (R₀ to
  the sources' centre), the kinds in sums of their own, `−Q ln R₀²` once; segments in groups
  of 16 under headers, a far one (beyond 4 lengths) by its multipole series `−σL[ln(r²/R²) −
  (1/3)(a/r)² cos 2θ − (1/10)(a/r)⁴ cos 4θ]`, a near one by the closed form.
- **Purpose:** agreement with what the map is shown beside, in units of what shows
  (CLAUDE.md). Test `tube_maps_agree_with_the_run` (every tube level, a run to t = 1, the
  maps emulated in f32 outside the metals by a cell): at most 0.72 of what shows (Eddy
  currents' potential), the electric maps 0.035. Found: the softening `log(r² + ε²)` (never
  Coulomb's; 4 to 1350 times what shows on every vacuum tube); the applied fields missing
  (Plasma resonance's drive, Eddy currents' induced field: the electric map black where the
  arrows were long); f32 sums of large cancelling terms speckling the contours where the
  potential's unit is small (a metal's charge screened by its contacts: Eddy currents 29,
  Field-tuned damping 14); the background lumps' f32 charges, rounded alike, a net 1e-5 off
  (Eddy silicon 3.2).
- **Alternatives:** compensated sums (a compiler may reassociate them, DEC-54); f64 on the
  GPU; the background as exact rectangles (their closed form cancels as badly in f32);
  finer lumps (four times the items); the probe and the arrows on the softened form (their
  rods were chosen for the Hall arrows, DEC-54's predecessor note in `field_at`).
- **Open:** the merged frame against every particle (the probe's frame) differs by up to
  739 times what shows a cell outside a metal
  (Self-inductance): merging per bin (up to a cell) loses each bin's quadrupole; inside the
  metals the three views show different realisations of the macroparticles' noise. Next:
  the probe on the merged frame and saying so, or lumps that keep the second moments.
- **Where:** `crates/game/src/potential.rs` (`tube_params`, `push_grouped`, the tests),
  `potential.wgsl` (`tube_potential`, `segment_potential_rel`, `tube_field`,
  `electric_colour`); PHYSICS.md §2.11 (*Display*).
- **History:**
  - 2026-11-30: chosen, in the audit (DEC-55's).
  - 2026-11-30: the open item resolved by DEC-57: the merged frame and the background's
    quarter-cell lumps replaced by every particle and exact background rectangles by cells,
    a far cell by its multipoles; the references above kept (now group, cell and a near
    cell's charges). The maps against the probe, metals included: at most 0.19 of what shows.

## DEC-57: The tube maps sum every particle by cells: the near ones one by one, the far ones by multipoles

- **Status:** in use (since 2026-11-30)
- **Area:** display (physics agreement, numerics)
- **Choice:** the tube levels' potential and electric maps, their glow, the field arrows and
  the electric map's scale take every particle of the frame drawn and the metals'
  background by cells of side 1 (`map_cells::MapCells`): two groups (the particles outside
  metals, which glow; the metals' carriers with the background under them); in each cell its
  particles, its background as exact rectangles (`physics::zinv::rect_integrals`' closed
  form), its net charge and its moments `a_k = Σ λ (z′ − c)^k` about its centre to order 8
  (a rectangle's in closed form, the corner sum of `w^{k+2}/((k + 1)(k + 2) i)`). A point
  farther than 2 cells from a cell's centre along either axis takes the cell's multipoles,
  `−Q ln|d|² + 2 Re Σ_k (a_k/k) d^{−k}` and `E_x − i E_y = 2Q/d + 2 Σ_k a_k d^{−k−1}`; a
  nearer one its charges one by one (rods of radius ε, as `TubeRun::field_at`). The shader
  walks the cells under DEC-56's references (group, cell, a near cell's charges against the
  cell's centre), skipping a far cell's charges; the arrows sum the same cells in f64
  (`map_cells::e_at`).
- **Purpose:** the map, the arrows and the probe show one field, every particle's (CLAUDE.md:
  a shown result judged against what it is shown beside, in units of what shows). Merged
  above 1500 particles into one charge per bin (a quarter cell, doubled until under 1500) at
  its centroid, the bins' quadrupoles were lost: sixteen metal levels above 1 of what shows a
  cell outside a metal (Self-inductance 739, Eddy currents 366, Field-tuned damping 284,
  Laminations 115, the Corbino disc's electric map 109), and inside the metals another
  realisation of the carriers' noise than the probe's. Measured first on every tube level's
  frame at t = 1 in f64 (cells of side 1, the far zone beyond R cells, order P): R 2, P 8 at
  most 0.006 of what shows, both maps; P 6, 0.2 (Field-tuned damping); P 4, 7; P 2, 300 (a
  cell's carriers and its background cancel in its charge, not in its moments); R 1.5, P 8,
  0.08. Now (`tube_maps_agree_with_the_run`, the maps emulated in f32 from the shader's items
  against the probe, the metals included): the maps at most 0.19 (Eddy currents' potential,
  its f32 rounding), the arrows 0.016; the f32 potential 3.2e-5 off the same cells in f64
  (`tube_map_rounding_stays_below_what_shows`). The cost: a pixel sums the cells (a
  logarithm and eight complex products each when far) and the charges of the 16–25 cells
  near it: on the metal levels ~100–770 terms against the 2000–5400 charges and lumps the
  shader summed before. The GPU's time a frame (its 3D engine's busy share at the frame
  rate, the capture's 1400 × 860 window): Self-inductance's potential map 1.8 ms against
  4.7, Plasma resonance's electric map 3.2 against 5.4, the Ion diode at t = 10 (its beam's
  particles one by one now, and their glow) 3.4 against 3.6; the frame rates the same (85,
  74: the CPU's) or higher (the Ion diode, GPU-bound, 244 against 232).
- **Alternatives:** the probe on the merged frame, saying so (it would no longer show the
  run's field: a disclosed gap is not a resolved one); lumps keeping each bin's second
  moments (two charges a bin: still `(h/d)³` at a cell's distance, and inside a metal every
  moment of the near bins matters); more particles before merging (the cost grows with them,
  the merged frame's error falls only as `h²`); a particle-mesh solve on a grid (a solver and
  its interpolation for a display); order 6 (a margin of 5 against 170) or a far zone from
  1.5 cells (no cheaper: the near zone holds 3 × 3 to 5 × 5 cells either way); the background
  as quarter-cell lumps in the near cells (16 items a cell, each a rod: off the exact
  rectangle within half a cell of the metal's edge). The rectangles' closed form, which
  cancelled badly in f32 over a whole metal (DEC-56), stays small over a cell near the pixel
  (terms up to ~16, rounding ~4e-6 of the cell's charge).
- **Open (resolved 2026-11-30, History):** the meter's time average (`average.rs`) averaged the
  charges on quarter-cell bins at their centroids, the same loss. On one frame (its worst case), up to 284 times what
  shows a cell outside a metal (Field-tuned damping; Self-inductance 223, Eddy currents 101;
  the Ion diode 4.7 and Bipolar diode 1.2 in vacuum), up to 997 inside metals. Through the
  run's frames to t = 3 at τ = 0.3, 1 and 5, against the run's potential averaged alike (the
  same recursion over `field_at`): it took the applied fields at the time shown, Plasma
  resonance 8700 times what shows outside its plate; with them averaged (2026-11-30, below)
  0.5–2.2 there. The lumps leave, outside the metals by a cell: Self-inductance 58, 31, 10;
  Eddy currents 178, 80, 47; Field-tuned damping 12, 13, 54; the Ion diode 2.4, 2.3, 4.0
  (its beam); inside the metals 87–975. The far cells' charge and moments averaged exactly
  (linear) took Self-inductance to 7, 3, 2 and Eddy currents to 22, 12, 22, but not Field-
  tuned damping (15–80), the Ion diode or the metals' inside: the near cells decide. Their
  average is a sum over every frame of each particle's rod, which no fixed set of charges per
  bin reproduces (a rod's kernel bends at its radius, so moments to any order miss it near a
  pixel): exact only by averaging the shown map itself, the GPU's per-pixel values in f32 (a
  compute pass into a storage texture: Bevy's cameras render through an 8-bit or half-float
  target, too coarse for the contours), reset on zoom and pan; the arrows by averaging their
  own field (`e_at` each frame, cheap). Resolved 2026-11-30 (the owner's choice; History).
- **Where:** `crates/game/src/map_cells.rs` (tests: the multipoles against the direct sums
  within the series' tail, a rectangle's moments against a sum, `cells_keep_the_symmetries`
  Y34), `potential.rs` (`tube_params`, the f32 emulation, `arrow_shows`,
  `tube_maps_agree_with_the_run`, `tube_map_rounding_stays_below_what_shows`),
  `potential.wgsl` (the cells' walk: `tube_potential`, `tube_field`, the glow), `maps.rs`,
  `tube_views.rs` (`tube_field`); PHYSICS.md §2.11 (*Display*), § Symmetries (Y34).
- **History:**
  - 2026-11-30: chosen (DEC-56's open item; HANDOFF.md's audit).
  - 2026-11-30: the meter averages the applied fields' strengths too (`map_cells::Applied`:
    the uniform field's waveform value and the solenoid's half rate, linear in the map), with
    the charges and the electrodes; it had taken them at the time shown (Plasma resonance
    8700 times what shows outside its plate, now 0.5–2.2). The arrows and the map take the
    same strengths (raw frames: their own time's, bit for bit as before).
  - 2026-11-30: the meter averages the shown map per pixel on the GPU (the owner chose it
    over a meter limited to its exact parts and labelled, and over leaving it open): the
    map's fragment shader computes the instant's potential (or field) and glow, blends it
    into the last step's average read at its own pixel (`textureLoad`) and writes the new
    one to an f32 storage texture (`textureStore`), two of each swapped at every step (a
    picture at a new time: weight `1 − e^{−Δt/τ}`; restarted from the instant on a new run,
    map or view, or time going back); a frame repeated without a step writes the same
    average again. The colours come from the averages; the arrows average their own field
    (`MapAverage::arrows`), the electrodes' potentials (the map's zero) and the carriers' own
    field average per value; the probe reads the instant and says so. Exact for any sources,
    the quarter-cell lumps gone. Alternatives: a compute pass in the render graph (more code
    for the same result: the fragment already evaluates each pixel once); a camera rendering
    into an f32 image (Bevy renders a camera through an 8-bit or half-float target: too
    coarse for the contours). Check: the time held inside the run's first chunk (every step
    after the restart of weight 0), Plasma resonance's potential and electric maps with the
    meter equal to the plain maps outside the plate pixel for pixel, the rest within the
    captures' own run-to-run differences (34 000 and 30 000 pixels against 40 000 between
    two plain captures: the plate's carriers, the field's edge arrows). GPU: Self-inductance's
    map 1.9 ms a frame against 1.75 without the meter; four RGBA f32 textures of the window's
    size (77 MB at 1400 × 860).

## DEC-58: The field views checked as drawn: the GPU's picture read back against the CPU's f64 field

- **Status:** in use (since 2026-11-30)
- **Area:** display (physics agreement), tools
- **Choice:** the radiation views (waves, particle field, total; B_z, |E| and the energy
  flow; the radiation alone, a beam's part left out by the model) are checked as the GPU
  draws them: the capture mode's display audit (`EM_AUDIT`, `crates/game/src/audit.rs`)
  takes three screenshots of one state (the view's quad in an opaque probe colour, which
  marks the pixels nothing else covers, repeated until the shader's pipeline has compiled;
  the view as shown; the view not drawn) and at ~16 000 uncovered pixels blends the CPU's
  colour (`radiation::shown_colour`: the arrows' and scales' f64 field, `sample` or
  `flow_at`, through the shader's last lines) over what lies under, as the GPU blends (linear
  light into the 8-bit sRGB target); the shown pixel must lie within one 8-bit step of the
  range over the pixel's centre and a 4 × 4 grid within 0.45 pixels of it (with the undrawn
  colour where the value changes sign inside the pixel). `scripts/display_audit.py`
  runs it on every particle level's views through `runner.py` (~650 views, ~20 min at 4 at
  a time) and summarises. What it found, fixed:
  - the energy flow formed from fields of ~1e-7 and ~1e-8 (the game's units for a particle's
    field): the square of the product fell below f32's normal range (1.2e-38) a few decades
    under the colour's saturation, and the GPU flushes it to zero, so the particle view's flow
    ended at the launch's light front (up to 28 steps, 44 views). Taking the factors in units
    of their colour scales alone then overflowed (3.4e38) the antennas' own flow on the RF
    levels (dipole moments ~1e6: every pixel saturated, found by the next sweep); now the
    factors in those units (`params.flow.yz`, for a particle's products over the 14 decades
    the range reaches) and the lengths of the flow and of E taken scale-safe (`safe_length`:
    the larger component divided out before the squares); the tube maps' |S| and |E| divided
    by their units before their squares;
  - the bodies' mask from the static grid's bilinear interpolation: every body's edge up to
    half a texel (a twelfth of a cell, ~3 pixels) off and wavy, a coil's wire as a jagged
    band (every level with a coil or a sphere); now each body's exact signed distance in the
    shader (`body_items`, the physics' `Shape`s);
  - the grid's texels inside a body held zero, and the interpolation darkened a fringe a
    texel wide next to every body (up to 190 steps next to the high-voltage dome); a texel
    there now holds the field just outside the body's surface (`outside`);
  - a coil's B_z varies on its wire's radius (0.1 cells), below the grid's spacing (1/6):
    the flow next to Synchrotron light's coil up to 6 steps off; likewise a magnet's 1/r³ two
    cells from it (the undulator, 5); the coils (at their strengths at the time shown,
    `coil_items`), the fixed charges and the magnets (`point_items`) are summed exactly in the
    shader (`coils_bz`, `points_field`, as the potential map's), the grid holding the rest
    (`grid_parts`), now interpolated bicubically (Catmull–Rom: bilinear left 3 steps in Real
    einzel lens's gap);
  - the waves view added the moving charges' field, which its arrows and scales leave out
    (the bound electron's Coulomb field over Jackson §16.8's wave: 9300 of 13 900 pixels off,
    up to 211 steps); now the antennas and waves alone;
  - B = n × E / c formed from E: the velocity part's E lies along n − β, so its n × n parts
    cancelled in f32, a relative error of ~1e-7/β (Betatron, c = 10⁴, β ~ 1e-4: up to ±12 %
    where B_z changes sign, 217 pixels up to 2.2 steps); now term by term, −(n × β)·k/c and
    −w·k_rad/c.
- **Purpose:** CLAUDE.md's agreement rule: a shown result agrees with what it is shown beside
  (the arrows, the scales, the probe: the CPU's f64 field), in units of what shows. The maps'
  audits (DEC-55 to 57) emulated each shader in f32 on the CPU; an emulation has the CPU's
  arithmetic, not the GPU's (subnormals kept, libm's elementary functions, no compiler
  reassociation), and could not have found the underflow. The rule amended: the result
  checked is the one produced, in its own arithmetic (DEC-50's history).
- **Alternatives:** an f32 emulation of `radiation.wgsl` (780 lines: retarded times, Hermite
  world lines, the continued pasts; it would miss the GPU's own arithmetic, as above);
  reading the shader's raw values back from an f32 texture (exact numbers, but not what
  shows: the blend, the encoding, what covers the view; a further render target); comparing
  whole screenshots with a reference picture (no reference exists but the CPU's field, and a
  picture's differences need a unit); a finer static grid for the coils (12 per cell: four
  times the setup's CPU time for a wire still below the spacing); a footprint of the centre
  and four corners (it missed a zero or a null inside the pixel: false findings where B_z
  changes sign).
- **Open:** (1) resolved (the history, 2026-11-30, later; most of it was not the
  cancellation described here but the continued past's Newton test failing on rounding): a beam's part left out by the model (the retarded field minus the
  quasi-static interaction's): next to the particles both terms are many times the colour's
  saturation and their f32 difference speckles (8 views, up to 170 steps, within about half
  a cell); the true difference tends to zero there (the continued past osculates the world
  line). A cancellation-free form: near the present the true world line is the last Hermite
  interval's polynomials, so the differences of their Taylor coefficients and the continued
  past's can be formed in f64 on the CPU each frame and the field's difference linearised in
  them; or the CPU's f64 in a disc around each particle. (2) resolved (the history,
  2026-11-30, night: the panels summed in the shader at every pixel): the electrodes' field next to a
  plate's ends and corners (its edge singularity) on the grid: 19 views of electrode levels
  with 1 to 14 of ~16 000 pixels over, at most 2.1 steps (Beam pipe's flow; bilinear: fewer
  pixels, at most 3.4 steps in Real einzel lens's); their panels' field in the shader (the
  potential map sums their potential, DEC-55; the field needs the panel integrals'
  gradients). (3) resolved (the history, 2026-12-01 and 2026-12-01, later: the particle
  levels' maps and every tube level's read back at every pixel): the potential and tube maps
  (`potential.wgsl`) were checked only
  by their f32 emulations: their readback is the class's next place (HANDOFF.md), at every
  pixel (the history, 2026-11-30, night). (5) A tube level's meter (the potential and
  electric maps and the glow averaged per pixel on the GPU, `average.rs`) is not read back:
  its reference is the same recursion over the pictures it averaged, each a direct sum at
  every pixel (added 2026-12-01; resolved, the history, 2026-12-01, night). (6) The tube
  maps' f32 rounding at other times than the sweep's one (its verification window's end):
  Self-inductance's potential map at t = 17.98 has 11 pixels over the range (worst 1.71 of
  what shows, by the board's corner at (0.65, 23.35): Φ off by +1.8e-3, −5.2e-4 and −6.8e-4
  at three neighbouring pixels, a speckle, partial sums of ~1e4 rounded in f32), at 18.98
  one (1.15), at its end none (0.53); its meter, averaging 16.98 to 19.98, 480 (worst 1.83,
  Φ off by 8.6e-4: the same rounding, weighed in the end time's units) (added 2026-12-01,
  night; resolved 2026-12-01, the history: the GPU's atan, then the background rectangles'
  closed form; every tube map now audited at three times).
  (4) resolved (the history, 2026-11-30, night: the
  period-averaged flow's f32 cancellation on a dipole's axis): one pixel in each of
  Jackson's resonance's three energy-flow views, in every sweep: the
  GPU's colour up to 0.9 steps beyond the range where the CPU's spans ~75 steps inside the
  pixel; not yet classified (added 2026-11-30, later).
- **Cost:** the audit ~2.5 s a view; in the game nothing when not auditing (the view keeps
  what it drew only under `EM_AUDIT`); the shader's bodies, coils, charges and magnets a few
  terms a pixel, the bicubic grid 16 reads instead of 4; the particle-field view no longer
  builds a grid at all (it held only the mask). The total view's energy flow at 1400 × 860:
  569 frames a second against 566 before (Calutron with space charge's beam), 785 against
  803 (Synchrotron light), the same within the runs' spread.
- **Where:** `crates/game/src/audit.rs`, `capture.rs` (`EM_AUDIT`, the held time now after
  `animate`), `radiation.rs` (`shown_colour`, `body_items`, `outside`, `grid_parts`,
  `coil_items`, `point_items`, `motion_drift`, tests `static_parts_sum_to_the_field`,
  `motion_drift_is_the_motion_less_its_uniform_part`), `radiation.wgsl` (`lienard`,
  `lienard_change`, `left_out`, `Line`, `continued_point`, `body_distance`, `coils_bz`,
  `points_field`, `catmull_rom`, `safe_length`, `flow_of`, the audit's passes, flags 64 and
  128), `potential.wgsl` (the map audit's pass), `potential.rs` (`MapShown`,
  `TubeMapShown`, `tube_units`, `grid_sample`, `shows_shaded`, `Shade`, `grid_colour`,
  `grid_shows`, `RASTER_SNAP`; tests `the_shaders_atan_is_accurate_to_f32`,
  `a_difference_of_atans_is_one_angle`, `rectangles_sum_by_their_multipoles`),
  `potential.wgsl` and `radiation.wgsl` (`atan_acc`, `atan2_acc`; `rect_series_rel`,
  `rect_closed_rel`), `audit.rs` (`audit_times`, `EM_TIMES`), `capture.rs`
  (`field_at_time`), `maps.rs`
  (`Game::tube_map_shown`, `Game::map_generation`),
  `worker.rs` (no verification under `EM_AUDIT`);
  `scripts/display_audit.py` (test `scripts/tests/test_display_audit.py`), `scripts/runner.py`
  (one runner's file hashes kept by path, size and time), `scripts/cleanup.py` (its folder,
  `target/display_audit/`: ~0.5 GB of captures a sweep); docs/TOOLS.md, PHYSICS.md §10.
- **History:**
  - 2026-11-30: chosen (HANDOFF.md's audit, the radiation view). The sweeps: 170 of 645
    views with pixels over the range at first; after the mask, the zeros inside bodies, the
    flow's units and the waves view's charges, 53 (74 572 pixels: the units' overflow on the
    RF levels among them); after the scale-safe lengths and the exact coils, 34 (499); after
    the term-by-term B, the exact charges and magnets and the bicubic grid, 27 of 645 views,
    297 of 10.25 million pixels, the open items above; where both draw, the colours' 99th
    percentile at most 0.61 steps (rounding alone gives ~0.5).
  - 2026-11-30, later: open item (1) resolved, its diagnosis corrected. Most of the speckle
    (up to 168 steps, Jackson's rings) was not the f32 difference of the two fields but a
    switch of model: the continued past's Newton test (`|Δs| ≤ 1e-6 (|s| + 1e-3)`) failed on
    the positions' rounding in the arena's coordinates (~1e-6 cells, x ~ 10) within about a
    cell of a charge, and the pixel fell back to the tapered acceleration, another past. Each
    charge's world line is now taken relative to its position now (an origin per charge, the
    pixel too; `Line`), so near it positions carry f32's relative precision of the distance:
    the rings 168 → 0 steps. At 200 000 pixels two more: an isolated pixel 25 steps off on
    Relativistic beam's zero line, the same test at |s| ~ 0.5 (1e-6 |s| at the noise), now
    also converged when G is within 16 ulps of its terms (beyond a horizon G stays at its
    limit, met only at an excursion far past the swing, weight 0 either way); and Soft
    landing current's just-launched particles (3.5 steps): either field ~20 times the
    saturation, the part left out ~1e-5 of it, the two retarded times' f32 noise moving each
    field by ~1e-7 of itself. There the difference is formed without cancelling the two
    fields (`left_out`), where the past is one world line (its motion in the fields, or the
    tapered acceleration) and the states are close: the world lines' difference at the
    continued past's retarded time from their drifts from the uniform motion now (the
    samples uploaded as `x − x_now − v_now (t_i − t)` and `v − v_now`; the motion's in
    closed form, `C₁ n₁ + S₂ n₂`, its uniform part cancelled in f64, `motion_drift`, test),
    the retarded time moved by `δτ = n·δx/(cκ)`, the true state moved along its world line
    by its own rates times δτ, and the field's directional derivative at the midpoint
    (`lienard_change`, third order in the difference: within the bound `|Δx| ≤ 3e-3 R`,
    `|Δv| ≤ 3e-3 cκ`, below 1e-6 of it); the plain difference elsewhere, where it is not
    small. Both retarded times' noise drops out (with the plain difference of the two states
    at their own retarded times, Soft landing kept 1.9 steps). The full sweep then found
    Jackson's ring of four's far field ~1 step off (42 pixels, its 99th percentile 1.00 from
    0.57): the shift along the world line had left out the acceleration's change, `ȧ δτ`,
    taken for second order, which in the radiation zone (ωR/c ~ 1) is as large as the
    position's; with it, none. The sweep (645 views; the 16 left-out ones rerun after the
    last change, which only they reach): 19 views over the range, 85 of 10.25 million
    pixels, all in open item (2) but three views of Jackson's resonance with one pixel each
    (at most 0.9 steps, before too); the colours' 99th percentile at most 0.61. The four
    worst left-out views at 200 000 pixels each: none over, at most 1.5 steps off.
    Alternatives: the CPU's f64 on a polar grid around each particle (~1 ms a particle a
    frame: a beam's hundreds too slow); the open item's linearisation alone, without the
    common time (1.9 steps). Cost, frames a second at 1400 × 860 (the committed shader
    before): the left-out view of Calutron with space charge's beam 631–637 (728–729, +0.2
    ms a frame), Jackson's ring of four's 813–814 (814–817); the total view's energy flow
    715–719 (714–717). The class (a decision taken on a value within its own rounding
    switches the shown result between models pixel by pixel) has no other instance in the
    shaders: their other branches (series or closed form, multipoles or direct sums, this
    bound) switch between forms both accurate at the switch.
  - 2026-11-30, night: open items (2) and (4) resolved, and the audit made to check every
    pixel. (2) The electrodes leave the total view's grid: their panels (the flight's preview
    mesh, at their densities at the time shown, `panel_items`) are summed in the shader
    (`panels_field`, the gradient of the panel integrals, `panel_gradient`): exactly within
    two panel sizes, by the three-point rule to eight of the largest panel's sizes, as a
    point charge at the centroid beyond, the potential map's rules (DEC-55); test
    `static_parts_sum_to_the_field` now with the panels. The 33 total views of the 11
    electrode levels at every pixel: none over the range (19 views had 1 to 14 of ~16 000
    before, up to 2.1 steps). GPU a frame at 1400 × 860, by the 3D engine's busy share of
    the run's own process over its frame rate (the owner's game shared the GPU): Real einzel
    lens 2.85 ms against 0.41 (1296 panels), Beam pipe 2.2 against 0.38, Microscope column
    1.46 against 0.38, Pulse sorter 1.35 against 0.37; the potential map, which sums the same
    panels (accepted at that cost, DEC-55), 2.29, 1.82, 1.42, 1.28. Alternatives measured:
    the grid kept away from the panels, the panels summed only where the bicubic stencil
    holds a texel within a distance of one (exact point-to-triangle distance; 2.4–8 % of
    the texels at a quarter or half a cell): 2.12 ms on Real einzel lens at one cell (the
    near band costs most of the sum: a warp pays for its nearest pixel), and at a quarter
    cell its sampled audit passed (one pixel 0.02 steps over at 140 000), but the two
    pictures differed by up to 4 steps, and at every pixel the grid's version had 86 over
    the range (Beam pipe's |E|, worst 0.72 beyond, 3–4 cells from the plates beside nulls of
    |E|: the grid's error, ~1e-4 of the electrodes' field, is large against the total there
    on the logarithmic scale), the panels' none. Estimated, not built: a cluster tree of the
    panels (monopole and dipole about each cluster's centre, opened within eight of its
    sizes as a panel is: on boards of 30 cells most clusters would be opened, ~2× at best).
    (4) The flow averaged over a
    period on Jackson's resonance's antenna axis (kr ≈ 0.02 at 0.7 cells): ½ (S + S⊥) of
    the antenna's own near E (∝ p) and B (∝ ṗ), in quadrature, cancelled to the radiated
    remainder, ~(kr)³ ≈ 5e-6 of each term, so f32 left ~1 % of the average as noise, growing
    as 1/sin θ towards the axis where the average vanishes as sin²θ: the GPU's pixel on the
    axis up to 1.9 steps brighter than the CPU's anywhere in it (the CPU's f64 noise is 1e-9
    of it). Each antenna's own average is now the radiated term in closed form, ½ ω⁴
    [n (n·p₀) − p₀] (p₀ × n)_z / (c⁵ r²) (the near and induction terms average out
    analytically), and the products of different sources of a group are summed through
    running sums (E_s × B_before + E_before × B_s, so no total's own products); the
    resonance's ten views at every pixel: none over. The audit (DEC-50's history: an escape
    of the sample itself): every uncovered pixel is checked (`EM_AUDIT_PIXELS` samples
    fewer), the footprint evaluated only where the shown pixel is more than a step from its
    centre's colour (the same verdict: the range always holds the centre). Cost: the
    comparison of a view at every pixel took 274 s on Tune the lens's |E| with the
    footprint everywhere, now 6.1 s (Real einzel lens's three total views 6–12 s, most
    views under 1 s); the sweep about 18 min at 4 at a time, as the sample's (the game's
    start and the flight dominate).
    The first sweep at every pixel (645 views, 342 million pixels: 19 views with 1030 pixels
    over the range) found two more instances of the class (a field on the grid beside a
    variation it cannot follow) and a gap in the audit's own range:
    - the ferrites on the grid: Ferrite shield's B_z along the ferrite's long faces up to 80
      steps (572 pixels; its |S| 33, 432), in the two pixel rows next to the faces, which the
      sample's stride of six rows had stepped over in every earlier sweep. The ferrite's
      magnetic surface charge is odd under the mirror z → −z, so on each side face the
      panels above the plane and their mirrors below carry opposite constant densities that
      meet in the plane: B_z there has a logarithmic singularity at the face (the
      discretization's: the true density vanishes linearly at z = 0), on a scale below the
      grid's spacing. Now the ferrite panels are summed in the shader (`ferrites_bz`, the z
      part of `panel_gradient`, the potential map's rules, `ferrite_field`); the grid keeps
      none;
    - the conducting spheres on the grid: Image charge's |E| 1.1 steps (2 pixels) beside a
      null of |E| near the board's top edge, a smooth bias of the grid's ~1e-4 relative
      error on the logarithmic scale (the GPU 1–1.5 steps darker over the pixels around).
      Now the spheres' induced charges (Kelvin images and the remainder's equivalent charges,
      some off the plane; `induced_items`, `induced_field`) are summed in the shader; the
      seven sphere levels' total views at every pixel: none over;
    - what the grid keeps is the uniform stray fields (a constant, reproduced exactly by the
      interpolation) and a changing coil's induced field `−A` per unit rate (smooth);
    - the audit's range missed a magnitude's zeros: |E| and the flow vanish at isolated
      points (the nulls of their vectors), where the logarithmic colour dips to the undrawn
      one within a fraction of a pixel; the 4 × 4 points pass by them, so a pixel holding a
      null could be shown darker than every point evaluated (1 to 5 pixels in 16 flow views,
      up to 4.4 steps; the CPU's colour spanned 38 to 189 in green inside Synchrotron
      light's worst). For a signed value the zero was already added where its sign changes;
      a vector's null needs both components to vanish. Now, for a pixel still beyond the
      range, Newton's method on the CPU's vector (the Jacobian from the least-squares plane
      through the 17 points, from the centre, at most six steps) looks for the null, and the
      CPU's colours at its steps within the footprint join the range (`null_steps`). Each
      such colour is the CPU's f64 field at a point inside the pixel, so the range stays the
      range over the pixel, only estimated better; the 24 such pixels of that sweep then lay within it,
      the Newton point's colour as dark as the GPU's. The report counts them
      (`within_by_a_null`). Alternatives: adding the undrawn colour wherever both components
      change sign among the points (a null is possible, not shown to be inside the pixel);
      a finer footprint (8 × 8: four times the cost, and a null still passes between).
    The sweep with these (18.6 min): none of 645 views over the range at any of its 342
    million pixels; 24 pixels within it only through a null inside them (16 flow views);
    where both draw, the colours' 99th percentile at most 0.61 steps (rounding alone ~0.5).
    GPU a frame (the flow, the total view, 1400 × 860, measured as above): Ferrite shield
    0.95 ms against 0.39 (680 frames a second), Image charge and High-voltage dome 0.71
    against 0.40, Two spheres 1.11 against 0.41 (610 frames a second); below the
    electrodes' 2.85 ms accepted above.
  - 2026-12-01: open item (3), the particle levels' half: their potential and magnetic maps
    checked as the GPU computed them. A colour readback of these maps would need the CPU
    to redraw their contours, which the shader antialiases by `fwidth` over each 2 × 2
    quad (not reproducible exactly: false findings wherever a contour crosses a pixel); so
    the shader writes the raw f32 values its colours come from (Φ, B_z / b_ref, E) per
    pixel into two storage textures under an audit flag (`params.average.w`; the meter's
    textures, now with COPY_SRC), the capture reads them back (Bevy's `Readback`) after a
    probe pass that marks the pixels the map shows, and the emulation test's measure, now on
    values (`potential::shows_at`: a contour or the turning line a pixel off, a speckle, a
    quarter of a colour step, the neighbours to the right and below giving the
    pixel-to-pixel change), compares them with the CPU's f64 field the map was drawn from
    (`Game::map_shown`, `MapShown::values`) at every pixel shown (`audit::dev_map_audit`).
    Shown to fail: the reference's Φ scaled by 1 + 1e-2 put 43 384 of Real einzel lens's
    572 530 pixels over (worst 2.2 of what shows), 1 + 3e-2 171 218 (6.4, three times),
    1 + 1e-4 none (its contours then move 1 % of a pixel). The first sweep (196 maps, 107
    million pixels) found two maps over, Jackson's cross section's potential (50 pixels, up
    to 17.8) and Jackson's magnetosphere's magnetic map (3, 2.7), both where the colour
    crosses its band within a fraction of a pixel (78 and 160 contour steps a pixel: the
    launch point's equipotential next to a charge, B_z's zero between two opposed magnets).
    There the GPU's values matched the f64 field 0.0014 pixels along its gradient from the
    pixel's centre, three neighbouring pixels alike: not the f32 sums (their rounding is
    1e-7 of Φ, the gap 3.4e-5) nor the reference's place (Bevy's f32 unprojection, replaced
    by the exact f64 pre-image of the same f32 matrices: the CPU's value moved by 4e-6), but
    the rasterizer, which snaps the vertices to 1/256 of a pixel (`subPixelPrecisionBits`
    8 on this GPU under Vulkan), so a pixel is sampled up to 1/512 of a pixel from its
    centre. `shows_at` now takes the reference as the nearest f64 value within that
    distance (`RASTER_SNAP`; 0 in the emulation test, which evaluates both at one point).
    Alternatives: the colour's change across the pixel as the tolerance (the radiation
    audit's footprint; here it would hide a contour displaced by up to half a pixel, 256
    times the rasterizer's offset). The sweep then (7 min): none of 196 maps shows at any of its 107 million pixels; the
    worst 0.11 of what shows (Shielding's potential map, 10 cells below its plate), the CPU's
    reference up to 13 s a map. The tube levels' maps remain
    (open item 3): their reference at every pixel needs the run's field in f64 from every
    particle (the cells' multipoles in f64, DEC-57, against the probe).
  - 2026-12-01, later: open item (3), the tube levels' half: every map of a tube level
    checked as the GPU computed it, at every pixel shown. The shader's audit pass writes,
    besides the potential and E, a grid map's sample (the electromagnetic field's B_z and
    Poynting vector, the metals' current and heat) and the glow's two sums beside the mark.
    The reference (`Game::tube_map_shown`, recorded only under `EM_AUDIT`: the picture shown,
    every particle) is the run's own field at that picture as the probe sums it
    (`TubeRun::field_at`: every segment's closed form, every particle as its rod, the metals'
    backgrounds, the applied fields), a direct sum rather than the shader's cells, so the
    multipoles' truncation is checked at every pixel too: measured on every tube level at
    its verification window's end, 1.2–7.9 s per 550 000 pixels on 16 threads (the cells in
    f64 0.0–0.6 s; Corbino disc and Ion diode the slowest); a grid map's samples interpolated
    bilinearly in f64 (the grid is the physics' own, `em.rs`, `metal_maps`); the glow's
    Gaussians of every particle outside the metals within its cut. The measures, in units of
    what shows: the potential map's (`shows_at`, its units in the shader's f32); the electric
    map on its own colour scale (`Shade::Log`: linear in log₁₀|E| over its decades, red 0.70,
    contours only above them, the shader's floor at 1e-6); the potential map's `tanh(k/6)`,
    which the emulation test `tube_maps_agree_with_the_run` had applied to the electric map
    too, is 1.4 times too lenient at the scale's top and 2.4 at its bottom (that test now uses
    the electric map's; its worst unchanged, 0.19, Eddy currents' potential); a grid map by its colour, signed or a magnitude
    (`grid_shows`), the reference the nearest f64 value within the rasterizer's offset; the
    glow by its mix (0.85 of each species' change of `1 − e^{−sum·unit}`). One capture audits
    a level's maps in turn (`EM_MAPS`, each report and picture by `{map}`): a capture per map
    ran the level's preview again for each, and four at a time, each with the level's
    verification at refine 2, Eddy currents' maps took 95 to over 180 s each and the sweep
    was estimated at over an hour; under `EM_AUDIT` the worker no longer verifies (the audit
    checks the preview's maps) and a tube capture settles without the verdict. The audit runs
    after `update_map` each frame (a redraw drops its flag), and a map redrawn between the
    readback's request and its arrival is read again (`Game::map_generation`). Found on the
    way: a capture of a tube level's electromagnetic map at its run's end never settled
    (Through the cloud, verification end = display end = 40): the field shown at t is its own
    at t plus its smoothing's delay, which the run's frames do not reach there, so the
    snapshot stopped at 39.40 and the capture waited for 40; the capture and the audit now
    also accept the field at the run's end (`EmSnapshot::at_end`), as the game shows it.
    A display that powered off during the sweep removed its monitors; Bevy closed the
    captures' windows and they exited cleanly without a report, which the runner counted as
    passed (four levels): the sweep now keeps the display on, the summary takes a report only
    from its capture's last passing run with the current game (the runner's ledger:
    `missing`), and a capture that passed without its reports runs again (`runner.forget`).
    Shown to fail (`EM_AUDIT_SCALE`, the CPU's values scaled): by 1 + 1e-2 Eddy currents'
    six maps all show (the potential 93 201 of 517 130 pixels, worst 64; the electric map
    505 758 of 506 880, 5.8; the grid maps 31 151 to 471 177, 2.2 to 2.5), by 1 + 1e-4 none
    (worst 0.39). The sweep (33 captures, about 25 min at 4 at a time): none of 178 maps
    shows at any of its 88 million pixels; the worst 0.65 of what shows (Self-inductance's
    electric map; its potential map 0.53, Eddy currents' 0.37; the grid maps at most 0.34,
    Laminations' heat beside a metal's edge). The glow's worst, 0.027,
    is its cut (a particle's term `e⁻⁹` of its peak counted on one side of `r²/2s² = 9` only,
    `0.85 × 1020 × e⁻⁹/4`). Alternatives: the cells' multipoles in f64 as the reference (what
    the shader sums, ten times cheaper, but their truncation then checked only at the
    emulation test's 900 points a level); a capture per map (above). The meter's average is
    not read back yet (open item 5).
  - 2026-12-01, night: open item (5), the meter: a tube level's potential and electric maps
    averaged per pixel on the GPU (`average.rs`) checked as drawn. Under `EM_AUDIT`,
    `update_map` records each step of the meter, its picture and weight, since its last
    restart (`Game::meter_steps`; a view's change, which restarts it from the last picture,
    recorded so). The audit drives a short history instead of the stream's: it holds the time
    (`audit::held_time`, which the capture shows) at `t − 3h`, `t − 2h`, `t − h`, `t` with
    `h = τ/2`, the first going back and so restarting the meter, waits for each step to be
    recorded, then reads back the meter's own textures (the step's output, `field[1 − parity]`
    and its glow's), which it writes at every pixel of the map, and compares them with the
    same recursion `ā ← ā + w (a − ā)` over the same pictures in f64, each picture's field a
    direct sum at every pixel and its glow every particle's Gaussian, by the maps' measures.
    Eddy currents at τ = 2: the potential map at most 0.33 of what shows, the electric 0.13,
    13 s of the CPU's a map for the four pictures. Shown to fail (`EM_AUDIT_METER_LAST`, only
    the last pictures of the recursion): against the last picture alone 373 701 of 517 130
    potential pixels show (worst 5144) and 496 725 of 507 007 electric ones (897); against
    the last three, 382 414 and 465 253: every step of the average shows. The sweep (a
    capture a level, `tube-meter`, τ = 2): 65 of 66 maps show nowhere (33 million pixels;
    the worst 0.40, Eddy silicon's potential); Self-inductance's potential meter has 480 of
    452 839 pixels over (worst 1.83, Φ off by 8.6e-4), the f32 rounding of its pictures
    themselves: its plain potential map at t = 17.98, one of the four, has 11 pixels over
    (1.71), the sweep's time a level never saw it (open item 6). The drive ends at the run's
    last frame when the time shown lies past it (Self-inductance's step does not divide its
    end, 20: the steps had waited for a picture at 20). With the meters' captures beside
    the maps', Wheatstone bridge's magnetic map waited for its field past its limit (four
    times its last time, 583 s); the sweep's limits are now six times. Alternatives: the stream's own
    history of steps (the frames as they arrived: tens of pictures, a direct sum each, and
    another history on each run); the f32 emulation of the blend (not the GPU's textures,
    parity or restart, which are what can go wrong).
  - 2026-12-01, night, later: open item (6), its cause the GPU's atan. The CPU's f32
    emulation of the shader (libm's logf and atanf) erred by 5.7e-5 at Self-inductance's
    corner where the GPU erred by 1.8e-3. Tried first, the logs of ratios near 1 (WGSL
    promises log only an absolute 2^-21 in [1/2, 2]) taken as 2 atanh((x − 1)/(x + 1)) by its
    series: no change (11 pixels, 1.709 against 1.711), reverted; then an accurate atan
    (WGSL allows atan 4096 ULP) in the tube sums' closed forms, a segment's potential and
    the metal rectangles' terms (`atan_acc`: |x| > 1 by π/2 − atan(1/x), two half-angle
    reductions to |y| ≤ tan(π/16), the series to y^15): Self-inductance's potential map at
    t = 16.98, 17.98, 18.98, 19.98 none over (at most 0.27, 0.69, 0.35, 0.37, from 0.65,
    1.71, 1.15, 0.53), its electric map at most 0.04 (from 0.65: the rectangles' field takes
    the same atan); its meter 3 pixels over, at most 1.14 (from 480, 1.83; with the log
    change too, 2, 1.14); Eddy currents' potential 0.19 (from 0.37), Ion diode's 0.01. Cost:
    two square roots and a short polynomial where an atan was. The class (an escape: the
    emulation's arithmetic is the CPU's, DEC-58's own lesson, here its elementary functions):
    every atan, log, exp and pow in a shader whose result enters a sum that cancels. Its
    other places, to check with the sweep at several times: the tube field's segment term
    (`tube_field`, `atan(u/v) − atan(w1/v)`), the electrode panels' β terms
    (`panel_potential`, `panel_grad_z`) and `radiation.wgsl`'s. The maps' sweep with this
    binary is still to run (HANDOFF.md).
  - 2026-12-01, day: open item (6) resolved, and each tube map audited at three times. The
    maps' sweep with the accurate atan: the tube levels' 178 maps clean (at most 0.37, from
    0.65), the particle levels' 196 (0.107), the meters' 66 but Self-inductance's potential
    (3 pixels, at most 1.14). The class of DEC-50's history (a state is a sample like a
    pixel) applied: `EM_TIMES` (fractions of the time held, `audit_times`) audits a
    capture's maps at each time in turn, every map at the first, then at the next (the
    electromagnetic maps' field runs on); the sweep takes a tube level's at a third, two
    thirds and the whole of its verification window's end, its meter too (reports
    `<level>.<map>@<time>-map.json`; the summary leaves out the reports it no longer plans).
    A meter at a later time stepped forward from wherever the map had switched and never saw
    its restart: the audit now holds each time's end first, so the meter's first step goes
    back and restarts it there. Self-inductance's potential map at the meter's other two
    pictures: one pixel over at t = 19.48 (1.44, in a flat region at (13.21, 5.20)), 0.21 at
    18.48. Not the GPU's elementary functions this time: the readback's unused channels
    carried the potential's parts, and only the metals' background rectangles jittered
    (second differences ±5e-4 from pixel to pixel; the carriers, cells, groups and far
    multipoles smooth): a ~2e-4 noise at every pixel, which shows only where the potential
    is flat (there its contour moved half a pixel). The rectangles' closed form (DEC-57)
    sums corner terms that grow as the squared distance, ~15 two cells out, to ~0.01 against
    the cell's reference, and a metal's density (41) carries their f32 rounding (on the CPU
    1–7e-5 a rectangle; the GPU's ~4 times that). An accurate log (frexp and the atanh
    series) changed nothing but the noise's draw and was dropped. Now a rectangle is summed
    by its own multipoles about its centre from two half-diagonals out (`rect_series_rel`:
    the moments `m_k = 4 Im[(a + ib)^{k+2}]/((k + 1)(k + 2))` of a centred rectangle, real
    and 0 for odd k, to k = 16), nearer by its quarters, each by its multipoles or, nearest,
    by the closed form, whose corner terms are then below ~1: in f32 within 5.6e-7 of a
    rectangle's charge against 4.7e-5 for the closed form alone, in f64 within 2e-9 (the
    series' truncation; test `rectangles_sum_by_their_multipoles`). Self-inductance's
    potential map at t = 17.98 to 19.98 (five times): none over, at most 0.27 (19.48: 0.20);
    its meter at the three times at most 0.15 (from 1.14). The class's other places, a
    difference of two atans each with its own error: a segment's field across it and the
    electrode panels' β terms (potential.wgsl, and radiation.wgsl's panel gradient) are now
    the one angle, `atan2_acc(a − b, 1 + ab)` (`atan(a) − atan(b)` exactly, both cosines
    positive; tests `a_difference_of_atans_is_one_angle`, `the_shaders_atan_is_accurate_to_f32`:
    `atan_acc` within 2.4 f32 ULP). Left in closed form: the rectangles' field (the electric
    map's colour is logarithmic, and its audit at most 0.04 on Self-inductance). The sweep
    with all of it (907 captures; rerun after the night's fix below, 1 h 35 min at 4 at a
    time): no pixel over anywhere. Field views 0 of 645 (342 million pixels; the colours'
    99th percentile at most 0.61 steps), particle maps 0 of 196 (the worst 0.107 of what
    shows, Shielding's potential), tube maps 0 of 534 at the three times (264 million
    pixels; the worst 0.78, Eddy silicon's potential at two thirds), meters 0 of 198 (98
    million; the worst 0.31, Laminations' electric at the end); Self-inductance's potential
    map at most 0.28 (at two thirds), its meter 0.15.
  - 2026-12-01, night: the sweep at three times reported 18 tube maps as errors, "the map
    kept changing" (the readback retaken 60 times, the map redrawn before each arrived), all
    potential and electric maps at two thirds and the whole of the time held. Not the maps:
    their key (`maps.rs`) carried the electromagnetic field's snapshot time for every map,
    and the field, once started (by the magnetic and energy-flow maps at the earlier time),
    follows the playback under the other maps too (`update_em`), so as it ran on to the next
    time held each of its snapshots redrew those maps unchanged (Thermal noise: ~250
    redraws). The key now carries it only for the maps drawn from it. Found on the way: with
    the field's maps first, the field ran to the capture's own time (the verification
    window's end) before the audit held its first, earlier one, which restarts the field
    from t = 0, and its snapshot at the run's end (`at_end`) passed for the earlier time's
    until the restart's arrived; now only a snapshot at the run's end not ahead of the time
    shown does (`capture::field_at_time`). Thermal noise, its energy-flow and potential maps
    at a third and two thirds: before, both maps at a third kept changing; after, all four
    reported (the sweep's levels rerun: HANDOFF.md).

## DEC-59: Context economy: a session keeps only what its next steps need

- **Status:** in use (since 2026-12-01)
- **Area:** process
- **Choice:** a chain of tasks is split into parts that each need only what the handoff
  carries (`docs/HANDOFF.md`): at the end of a part, or once the context is large and the
  rest no longer needs its details, the session writes the handoff's Start section (the
  state, the next steps as commands, where each result goes, drafts and numbers) and says
  that it can be cleared; the next part starts fresh from it. Before launching a run longer
  than the prompt cache lasts (an hour; five minutes on the short cache) the session decides
  by cost: hand off before launching (the steps after the run in the handoff), or wait warm,
  a background `python scripts/progress.py wait <job>` that returns at the run's end or after
  50 minutes and is re-armed at once with no other work, chosen only when the steps after
  the run need the session's context and that context is small. Either way it prepares all
  that does not need the run's results while it runs. CLAUDE.md (context economy),
  docs/PROGRESS.md (step 5), playbook P-20.
- **Purpose:** the owner, 2026-12-01: "I don't want to waste tokens on context reload each
  time you run some longer task"; a fixed monthly budget, so tokens spent re-reading a
  session are work not done. A session's whole context is read on every turn, from the
  cache at about a tenth of the input price while it lasts, written to it again at 1.25–2
  times the price after: this session waited 1 h 45 min on a sweep with a context of a few
  hundred thousand tokens, and every later turn would have re-read it all.
- **Alternatives:** compaction (`/compact`: a lossy summary, made by reading everything);
  third-party handoff plugins (claude-handoff, remembrall, CLEAR, handoff skills: they write
  and reload a handoff document, which the project keeps already, P-3; unverified code
  with hooks); a subagent per part (each starts cold and re-derives its context: right for a
  self-contained search, not for work that builds on the session's); a headless chain of
  sessions started by a script (`claude -p`: unattended permissions, no owner in the loop);
  waking at a fixed interval regardless of the run (the wakes a run-aware wait saves).
- **Where:** CLAUDE.md, docs/PROGRESS.md, `scripts/progress.py` (`wait`, `job_state`; test
  `scripts/tests/test_progress_wait.py`), playbook P-20 and its template.
- **History:**
  - 2026-12-01: chosen (the owner's two requests the same afternoon: waiting past the
    cache, then chains of parts with handoffs prepared).
  - 2026-12-01, evening: a subagent per part, turned down above, chosen for chains (the
    owner asked for it). What was wrong with the objection: a part need not re-derive the
    session's context when the handoff makes it self-contained; its cold start is the fixed
    system prompt, tools and CLAUDE.md, read from the cache (each part of the dry run: a
    context of about 50 000 tokens, 4–5 calls), while a session that carries every part
    re-reads all of them on every turn. The main session coordinates: it keeps only the
    chain's plan (a section of `docs/HANDOFF.md`) and the parts' reports of at most 150
    words with a status line (`continue`, `run <job> -- <command>`, `review`, `blocked`);
    a part never waits on a long run but hands it back, and the coordinator launches it and
    waits at no token cost. Guards: 25 parts a chain, a stop file (`target/relay/STOP`), a
    part failing twice becomes blocked. The log costs no tokens: hooks
    (`.claude/settings.json`, `scripts/hooks/relay.py`) append each finished subagent's and
    each cleared session's transcript as Markdown (`scripts/transcript_log.py`) to
    `target/relay/<date>.md`, and after `/clear` print the handoff's Start section. Dry run
    (a toy chain of three parts): CLAUDE.md is in a subagent's context from its start; the
    run handed back by part 2 ran under `progress.py` and part 3 read its log; the hook
    logged a part once the settings were in the folder the session started in (the main
    checkout; read again while the session runs); each part followed the chain section
    where it differed from the prompt (no commit in a dry run), now written into the
    prompt. Alternatives: a headless chain (`claude -p`, turned down above); a log made by
    the coordinator (tokens); a part per subagent type `fork` (inherits the whole context).
    Where, added: docs/PROGRESS.md (chains of parts), `scripts/transcript_log.py`,
    `scripts/hooks/relay.py`, `.claude/settings.json`, test
    `scripts/tests/test_transcript_log.py`, `scripts/cleanup.py` (`relay` in `KNOWN`).
