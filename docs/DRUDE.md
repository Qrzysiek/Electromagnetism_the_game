# Inside the components, step 2: metals and resistors (Drude) — plan of the stage

`SPEC.md` ("Inside the components", item 2): classical electrons scattering off the lattice
with a mean free time; Ohm's law and Joule heating emerge; stated as a model (real
conduction electrons are a quantum Fermi gas); random collisions with a fixed seed. This
note is the plan, written before building anything (as `docs/TUBES.md` was). Questions for
the owner are marked **(owner)**; nothing is built until they are settled.

## What the engine has and lacks

- **Has (from the tubes, PHYSICS.md §2.11):** the z-invariant world (electrodes as long
  prisms, carriers as lines of charge, exact 2D electrostatics by boundary elements, the
  carriers' induced charges and Ramo currents), thousands of macroparticles per step
  (the tree code), circuits with sources, resistors, capacitors and coils, the uniform
  field B_z of a solenoid, current and potential goals, the potential, electric, magnetic
  and energy-flow maps (the last two from the run's Maxwell field), smooth playback.
- **Lacks:**
  1. *A conductor's interior:* a region the carriers live in (its walls reflect them),
     with a neutralizing positive background (the ions).
  2. *Scattering:* collisions with the lattice that randomize the carriers' motion and take
     the energy the field gives them (Joule heat), with a seeded random generator.
  3. *Ohmic contacts:* electrodes that take carriers in and give them off so that the
     region next to them stays neutral (the standard boundary condition of device
     Monte Carlo codes), at the lattice's temperature.
  4. *Thermal carriers:* a Maxwellian start and a temperature.

## Model

- **The world:** z-invariant again (the owner's rule: only 3D physics a symmetry
  justifies): a resistor long along z, the current flowing in the plane. Carriers are
  macroparticles (lines of many electrons) as in the tubes.
- **The lattice, two options (owner, question 2):**
  - *(a) Explicit ions:* fixed discs (the ion cores) on a lattice or scattered at random;
    an electron that hits one bounces off it and leaves with a speed drawn from the
    lattice's temperature (a thermalizing collision: the lattice takes the energy the
    field gave it, the Joule heat). The mean free time is not a parameter: it emerges
    from the geometry, `ℓ = 1/(2 a n_ion)` in 2D for discs of radius a at random, `τ = ℓ/v`.
    Everything is visible: the zigzag paths, the drift superposed on the thermal motion,
    the collisions where the heat goes. Without the thermalizing rule the model is the
    Lorentz gas, deterministic chaos with normal diffusion (Bunimovich–Sinai), but the
    field would heat the electrons without bound.
  - *(b) Relaxation:* no ions drawn; each carrier, at a rate 1/τ (a Poisson process),
    takes a new velocity from the Maxwellian (Drude–Lorentz). τ is a parameter; the
    textbook formulas hold exactly for this model; the mechanism is not seen.
- **The background:** the ions' charge as a uniform positive density over the conductor
  (jellium), in the field sums as fixed charges, so the conductor is neutral at rest;
  screening emerges (the Debye length `λ_D = √(kT/4π n q²)`).
- **Scales:** a real metal (n ~ 1e29 m⁻³, τ ~ 1e-14 s, a degenerate Fermi gas) cannot be
  simulated particle by particle; the game's metal is a classical plasma with the
  orderings that make it behave as one: a screening length and a mean free path well
  below the resistor's size (fields inside a conductor carrying current are uniform and
  its charges sit at its surfaces; transport is diffusive), the plasma period resolved.
  Stated in the model notes, with what is classical (the thermal speed, the electronic
  specific heat, the Lorenz number) and what carries over (σ = n q² τ/m, the Hall
  coefficient 1/(nq), the relaxation times).
- **Heat (owner, question 4):** a lattice at a fixed temperature (a bath) first; the Joule
  heat it takes is measured. A lattice that warms (its temperature rising where the heat
  goes, τ changing with it) later, if wanted.

## Validation (planned tests, references fixed before measuring)

- **D1 conductivity:** a uniform field in a periodic box: the drift `v_d = qEτ/m` and
  `σ = n q² τ/m` (exact for (b); for (a) with τ measured from the collision count, and
  against `ℓ = 1/(2 a n_ion)` at low density).
- **D2 AC conductivity:** `σ(ω) = σ₀/(1 − iωτ)` (exact for (b)).
- **D3 Joule heating:** the power the lattice takes equals `J·E` per area, and the sources'
  work equals it in a circuit (the energy balance, as V16).
- **D4 Hall effect:** a strip in B_z carrying a current: the Hall field `E_H = J B/(n q)`
  (`R_H = 1/(nq)`, independent of τ), the sign telling the carriers' sign (Jackson Pr.
  6.15).
- **D5 relaxation:** an excess charge inside the conductor: `ρ̈ + ρ̇/τ + ω_p² ρ = 0`, the
  plasma oscillation damped, or the decay with `τ_d = 1/(4πσ)` when `ω_p τ ≪ 1`.
- **D6 Einstein relation:** carriers injected at a point spread with `D = μ kT/q`
  (`μ = qτ/m`).
- **D7 Johnson–Nyquist:** the open terminals' voltage fluctuates with `⟨V²⟩ = kT/C`
  (equipartition; the classical noise `4kTR` per unit bandwidth).

## Levels (sketch)

- *Introduction:* Ohm's law (a resistor between two contacts, the supply's slider: the
  current grows in proportion; the drift is slow against the thermal motion); the
  geometry sets the resistance (long and thin against short and wide, `R = L/(σ w)` per
  unit length along z).
- *Intermediate:* the Hall probe (a strip with side contacts in the player's solenoid: the
  Hall voltage tells the field, and the carriers' sign); the relaxation of a charge put
  inside; the thermal noise of a resistor (statistical goals).
- *Master:* later, with the tubes' and circuits' pieces (e.g. a Hall magnetometer reading
  a field the player must find, or a resistor network inside the tube world).
- Goals: the tubes' current and potential goals cover most; the noise needs an RMS measure
  (a small extension).

## Questions for the owner

1. **(owner)** The z-invariant world again (a resistor long along z)?
2. **(owner)** The lattice: explicit ions the electrons bounce off, the Joule heat taken at
   each collision and τ emerging from the geometry (proposed: the mechanism is seen), or
   Drude's relaxation at a rate 1/τ (exact textbook formulas, nothing to see)?
3. **(owner)** A scaled classical metal (screening length and mean free path below the
   size, stated as a model) — acceptable?
4. **(owner)** A lattice at a fixed temperature first (the heat measured), a warming
   lattice later?
5. **(owner)** The first levels: Ohm's law and geometry (introduction), the Hall probe
   (intermediate)?

## Decisions (owner, 2026-10-13)

1. **Explicit ions** (option a): fixed ion cores the electrons bounce off; each collision
   hands the lattice the energy the field gave (the Joule heat); the mean free time
   emerges from the geometry. Details fixed with the model: the cores' positions jittered
   off a lattice (a regular lattice has open corridors, infinite free paths, no Ohm's law);
   the bounce is specular off the disc, the new speed drawn from the lattice's temperature
   with the collision-weighted law `∝ v² e^{−mv²/2kT}` (in 2D, the 3D Maxwell speed law),
   so that a Maxwellian gas stays Maxwellian at rest; the ions' charge a uniform positive
   background over the conductor (jellium, its field in closed form for rectangles).
2. **Accepted:** the z-invariant world; a scaled classical metal, stated as a model; the
   lattice at a fixed temperature first; the first levels Ohm's law and geometry, then the
   Hall probe.
3. **References for the tests** from the Boltzmann equation of this model (exact for dilute
   cores, the Boltzmann–Grad limit), derived before measuring (Wolfram where needed).

## What the metal can still show (survey, 2026-10-20)

The owner asked (2026-10-20) what more the metal can do: AC, capacitors, other components,
RLC, receiving antennas, the response to general fields, and what it combines with. The
model as it stands: carriers bouncing off ion cores (Joule heat), ohmic and floating
contacts, the tube world's circuits (DC, sine and pulse sources, R, C, a tank's L, floating
nodes and wires between electrodes), the solenoid's field (steady or swinging, with its
induced E), cathodes and beams in the same board. Its metals are doped semiconductors by
their own ratios (ω_p τ 0.7–2, a screening length 0.4–1.1 mean free paths: `scales.rs`,
`resemblance`), which is what makes several of the items below possible at all. It lacks:
the carriers' own magnetic field (no inductance from geometry), two carrier species in one
metal, a lattice whose temperature varies, external fields other than the solenoid's, a
drive's frequency as a control, metal shapes other than rectangles with cuts.

**Now: levels only (the engine as it is)**

- *The field effect, the transistor's principle.* A gate electrode beside a thin strip
  pushes its carriers out (depletion) or draws more in (accumulation): the strip's current
  follows the gate's potential. A metal cannot be gated (it screens within an atom); the
  model's low density can. Prototype (`prototypes/fet_proto*.py`; a strip 16 × 2 of
  density 0.5 between a source and a drain at 5, gates 1 above and below on one supply):
  the strip held 3158 carriers at gate 0, 1945, 1006, 655, 494 at −20, −40, −60, −80 (84 %
  depleted), 7761 at +20; the drain current over t = 10–30 still followed the channel's
  charging through its own resistance (a level needs it settled first). Levels: a gate
  that pinches the current off; an amplifier (a sine on the gate, a larger swing at the
  drain through a load strip); an inverter (a gated strip and a load strip in series).
- *A Wheatstone bridge of strips,* joined by the wires between floating contacts (Strength
  and sign's junction): four strips, a supply across, a voltmeter between the two
  midpoints (a potential goal with a reference). One or two arms magnetoresistive in the
  solenoid: the bridge balances at one |B|, a real magnetoresistive sensor's layout.
- *A charge's relaxation and the plasma's ringing* (the plan's "relaxation of a charge put
  inside"): a pulse on a contact or a floating plate; with ω_p τ ≈ 2 the metal rings for a
  couple of periods before it settles, the silicon-like one (0.7) creeps without ringing.
  Real: the dielectric relaxation time ε/σ (copper 1e-19 s, the reason a metal is neutral
  inside).
- *RC and RLC with a microscopic resistor:* a strip charging a floating contact (C); a
  tank (the circuits' L and C) damped by a strip, its Q set by the strip's resistance, and
  with a magnetoresistive strip by the solenoid: the field tunes the ringing (an amplitude
  goal).
- *The Hall effect on AC:* the swinging solenoid on a strip carrying a steady current, the
  Hall voltage's amplitude at ω (the amplitude goal; the maps' lock-in): lock-in detection.
- *Beams and metals together:* a cathode's beam landing on a metal (its electrons become
  carriers: the same species scatter alike) is a resistive anode, its heat where the beam
  lands (the heat map, task 11); a Hall probe reading the solenoid that must turn a beam
  onto a collector (Sideways with a magnetometer), a master across the tubes and metals.

**Small extensions: a field or a control, with its tests (days)**

- *An RMS goal* (the plan's "statistical goals"): thermal noise, Johnson–Nyquist's
  4kTRΔf (test D7 has it) and kT/C, a floating contact's voltage noise that does not depend
  on the resistance feeding it (task 20). Decided 2026-11-05: its size as a ratio of two
  contacts' and its pace (Phase 2 item 1).
- *A drive's frequency on a slider:* resonance puzzles (tune a tank; find a floating
  plate's plasma resonance); the Drude roll-off at ωτ = 1, where the current lags the
  field by 45°: the carriers' inertia, a kinetic inductance m/(nq²) per square (test D2
  has the AC conductivity).
- *Contact temperatures* (a hot and a cold contact): thermoelectricity. Seebeck's voltage
  between hot and cold ends, Peltier's heat carried by the current (one junction cools),
  a thermocouple of Few or many's two densities. For metals Drude's classical estimate is
  famously a hundred times too large; for the nondegenerate carriers of a doped
  semiconductor it is right, and those are what thermoelectric generators are made of. A
  lattice that warms (the owner's decision 4, "later") adds a resistance rising with
  temperature and thermal runaway.
- *Metal shapes beyond rectangles* (a ring, an L or U): the Corbino disc (radial current,
  the Hall current circling: the largest geometric magnetoresistance), and a pickup loop
  whose ends feed a load: Faraday's law driving an external circuit, a generator with the
  solenoid as its primary. (A straight strip closed by an abstract wire will not do: the
  EMF of a loop needs the loop's area.)
- *A uniform AC electric field* (a long wave, quasi-static) on the carriers and the
  electrodes: a metal's response to a general field. An isolated plate polarizes (its
  charge piles on its faces within 1/ω_p); a closed metal box shields its inside below
  ω_p and leaks above (a Faraday cage); a strip with contacts on a tuned tank is a
  receiving antenna, and with a vacuum diode and an RC after it a crystal radio (antenna,
  tuned circuit, rectifier, smoothing: AM demodulation), a master across the metals,
  circuits and tubes.

**New stages: new physics with its validation (weeks)**

- *The carriers' own magnetic field* (magnetoquasistatics, the Darwin limit; particle
  codes since Nielson and Lewis, 1976). In the z-invariant world a current in the plane
  makes a field along z (a metal ring is a solenoid: uniform field inside, none outside),
  and its change an induced E. It brings inductance from geometry, transformers (nested
  rings sharing flux), the skin effect (a slab's current crowding to its faces at
  δ ∝ 1/√(σω)), AC shielding by a ring, induction heating at surfaces, and the eddy
  currents' own field (Eddy currents is valid for thin plates only). It needs a finite c;
  the references are analytic (a ring's inductance, a slab's skin depth, nested rings'
  mutual inductance).
- *Semiconductor devices:* electrons and holes in one lattice (Positive carriers has
  holes), a doping profile (the background's sign changing across a junction), generation
  and recombination (np = n_i² at rest). The p–n junction (its built-in potential, its
  depletion layer, the diode's exponential law), the LED and the photodiode (recombination
  as light, generation by light), the bipolar transistor. Device simulation's ensemble
  Monte Carlo (Jacoboni and Lugli, 1989) is this model plus band structure.
- *Full electrodynamics for the carriers* (the tube world's Maxwell field, today computed
  after the run for the views, acting on them: a 2D electromagnetic particle-in-cell):
  antennas with retardation (the half-wave resonance), a metal that reflects below ω_p and
  turns transparent above it (why metals shine and alkali metals pass ultraviolet), lossy
  waveguide walls, surface plasmons.

**Combining with what exists.** The metals live in the tube world, with its circuits,
cathodes, beams, the solenoid and the Maxwell field; they do not reach the particle levels'
3D slice. The pieces that join them: the wires between floating contacts (series and
parallel networks of strips, bridges), the tanks and sources of the tube circuits (RC, RLC,
receivers), the cathodes (beams into metals; the vacuum diode as a radio's detector), the
swinging solenoid (AC Hall, generators, transformers once the currents make their own
field).

**Order:** see the implementation plan below.

## Implementation plan (the owner approved every idea, 2026-10-20)

**Order.** Levels the engine can do now come first: they need no new physics, and they
exercise the pieces the later steps reuse. Then the small extensions in the order of what
they unlock: the noise level's measures stand alone; the frequency control serves the resonances and the
receiver; ring shapes serve the Corbino disc, the generator, the Faraday cage and the
magnetic stage; the uniform AC field needs both. Temperatures stand alone. Then the three
stages: the carriers' own magnetic field first (the AC world the owner's list began with:
inductors, transformers, the skin effect), the semiconductor devices second, full
electrodynamics last (the largest, and it overlaps the first). The owner (2026-10-20):
"first we need the separate elements, then we can think of joining them": the levels that
join worlds (metals with the tubes' beams and diodes) wait for Phase 4, toward the goal
that at each scale every element cooperates with every other (the phenomena and
materials, not necessarily today's models), showcasing everything that can be shown.

**Every step, done** (CLAUDE.md): new physics with its PHYSICS.md section, validation tests
against references fixed before measuring, and the symmetry and conservation tests; new
level fields with editor controls and `check_editable`; new marks with legend rows; new
element kinds through `scripts/pairs.py`. Every level: designed by scans, its windows at
least 5 % (clear of 0, the ends and the halves' middles), golden hash, `docs/LEVELS.md`,
its scales (`scales.rs`), a capture; the fast tier and the affected heavy tests
(`affected.py`, DEC-16); fast-forwarded to main.

**Arcs.** The metals arc keeps the sensors (the bridge, the Corbino disc). Three new arcs,
each with its introductions, intermediates and a finale (docs/CURRICULUM.md): *Inside the
components: transistors* (the field effect, later the junctions), *AC and induction* (the
plasma's ringing, RLC with strips, lock-in, resonance, the generator, the receiver, later
inductors and transformers), *Heat and noise* (thermal noise, thermoelectricity, a warming
lattice). Finales across arcs join them with the tubes.

**Step 0, tooling: the run cache (the owner: "a must"; a day).** A cache of the
generator's run results, hash-locked: each result is stored under the hash of everything
that could change it, so a stale one can never be served:
- the level, canonically serialized (every field, not the file's name or number);
- the placement, the run's kind and parameters (preview or verification, `--refine`,
  `--particles`, `--softening`, the end time);
- the engine: a fingerprint of the generator's own executable (any change of the physics,
  the level code, the dependencies or the compiler makes another binary, another key).

The runs are deterministic (the golden hashes), so a cached result is bit for bit the run's.
`--no-cache` bypasses it; `--verify-cache` reruns a sample and fails loudly on any
difference. Writes are atomic (a temporary file renamed: parallel `window` runs share the
directory). With it, JSON output from `window` and `check`. Each level below takes 5–15
design runs, repeated today across `tube-scan`, `check`, `window` and captures.

### Phase 1: levels with the engine as it is (about 10 levels, a week of sessions)

*Status (2026-10-26; unchanged 2026-11-14, the levels' numbers dropped: they have moved
twice since):* done: Gate, Inverter, Amplifier; Wheatstone bridge (a half bridge, two strips
and two resistors, DEC-6); Ringing tank (the "RLC with a strip"), Field-tuned damping,
Lock-in Hall. Deferred: Flip-flop (DEC-4). Left: Relaxation; Resistive anode (prototyped,
DEC-11: the steering too weak so far) and Calibrated field. The design decisions:
docs/DECISIONS.md.

1. *Transistors, introduction:* **Gate.** One strip, a drain supply, a gate slider from
   accumulation (more carriers, more current) to pinch-off. Scales: the gate's potential
   in kT/q, the channel's width in Debye lengths. Risk: the channel charges through its own
   resistance (the prototype had not settled by t = 30); if long windows cost too much, an
   option to start the carriers in equilibrium with the electrodes (a run before t = 0), an
   engine change decided then.
2. *Transistors, intermediate:* **Amplifier** (a sine on the gate with its bias on a
   slider, a load strip: the drain swings more than the gate where the bias puts the
   steepest transconductance); **Inverter** (a pulse on the gate, a load strip: the output
   high, then low, two potential goals over two windows).
3. *Transistors, master:* **Flip-flop.** Two inverters cross-coupled by wires: a bistable
   cell, set by a pulse and holding its state, a bit of memory. *Deferred (2026-10-26):* a
   prototype (`prototypes/ff_proto.py`: two of Gate's transistors, each pair of gates
   wired to the other's drain through a level-shifting source −S, the depletion gates
   needing −S ~ −70 to switch off; reset and set by dropping a drain's supply) met two
   obstacles. (1) Two 8-long channels hold 25 600 carriers in the verification, over the
   engine's 15 000 (`MAX_METAL_CARRIERS`, a share of `physics::tube::MAX_PARTICLES` 20 000);
   4-long channels fit but do not switch (at V_DD 60 0.73 off against 1.32 on: the short
   gates lose the channel). With the caps doubled the cell ran, but (2) it latches too
   slowly: each drain carries the other transistor's gates (~0.6, more through the Miller
   effect) through its load of 200, a time constant of ~200–400, so after a reset at
   S = 70 both drains crept back towards the symmetric point (A 50, B 54 at t = 100–150)
   and a set separated them by only ~7 by t = 300. A level would need runs of ~600–1000
   (previews of minutes). Options: gates shorter than the channel, placed by the source
   (less gate capacitance and a drift region shielding them from the drain), or a faster
   engine.
4. *Metals, intermediate:* **Wheatstone bridge.** Four strips joined by wires,
   magnetoresistive arms: the bridge balances at one |B|.
5. *AC and induction, introduction:* **Relaxation** (a pulse on a floating contact: the
   plasma rings at ω_p and decays; the amplitude goal at ω_p); **RLC with a strip** (a tank
   damped by a strip). *Intermediate:* **Field-tuned damping** (the strip
   magnetoresistive: the solenoid sets the tank's Q); **Lock-in Hall** (the swinging
   solenoid, a steady current: the Hall voltage's amplitude).
6. *Easy-win combinations* (the owner: an easy combination is done right away, not left for
   Phase 4): **Resistive anode** (a beam landing on a strip: its heat and IR drop) and
   **Calibrated field** (a Hall probe reads the solenoid that must turn a beam onto a
   collector), each after a prototype shows the engine joins them as it is.

### Phase 2: small extensions (about three weeks)

*Status (2026-11-14; the details under Progress and in docs/HANDOFF.md):* item 2's slider
done (DEC-30), its levels not built (Carriers' inertia waits on the AC mobility's phase).
Item 3 done (DEC-28, DEC-40) with the Corbino disc; the Generator not designed. Item 1
done 2026-11-26: the level **Thermal noise** (DEC-45, opening the arc *Heat and noise*), the
player's capacitor as its size control (the owner's choice, DEC-44), its goals folded over a
square-wave kicker (DEC-42's history), the resistance the solenoid's (geometric
magnetoresistance) instead of the planned cut, which at these frequencies is a capacitor
(`prototypes/noise/DESIGN.md`). Items 4 and 5 not started.

1. **Thermal noise's size and pace** (the owner, 2026-11-05, in place of an RMS goal; two
   measures, about as large as the RMS one, the cost confirmed at design). *Heat and
   noise:* **Thermal noise**, a floating contact fed through a strip, two goals: how far its
   potential wanders and how fast.
   - The size as a ratio between two floating contacts: `√(C₂/C₁)` by equipartition, the
     macroparticles' charge cancelling. Resolution-free, so the verification needs no rule.
   - The pace as the potential's correlation time, about `RC`: the relaxation time of a
     charge put on the contact (fluctuation–dissipation), the same in a real metal and at
     any resolution.
   - The resistance feeding the contact changes the pace but not the size (the total noise
     is `kT/C` whatever `R`), the surprise the level is built on. The capacitance sets the
     size; the two goals pin `C` and `R` separately.
   - Measured first, since either could sink it. The capacitances' range in the z-invariant
     world: a lone contact's goes as one over the log of its size, so likely a grounded
     plate beside it, the gap the control. And `RC` short enough for the preview (≤ 30 s)
     to hold many `RC` (the correlation time's error is about `√(2RC/T)`).
     *Measured 2026-11-15 (prototypes/noise/LEVEL_CHECKS.md), with the thermal-wall
     contacts:* `RC` is short (the pace about 2 time units, 200 of them in a window of 400;
     the pace over a kick's decay 0.81, one kick's decay scattering by about 15 %), and the
     ratio is resolution-free within its statistical error (0.842 and 0.746, about 10 %
     each). **The plate fails as the capacitance control:** at the nearest gap the plates'
     clearance allows it raises `C_B` by 5–15 %, moving the ratio by at most 7 %, less than
     its error; `C_B` is dominated by the strip and the kicker. The way recommended: a
     capacitor as the player's control (a lumped capacitance on the floating contact, a
     list or a log slider; the engine has `circuits[].capacitance`), a new control kind,
     for the owner to decide (HANDOFF.md, *Waiting on the owner*). The preview to t = 420
     takes 24.4 s and the verification 112.5 s; the verdict's error bars (the ratio ±19 %,
     the decay ±14 %) ask for a control that moves `C` by a factor of two or more.
   - Tests: equipartition, `⟨Q²⟩/2C = kT/2` on a floating contact with D7's kT; the
     correlation time against the relaxation of a charge put on the contact. *Done
     2026-11-15 (D13, D14), after the first measurement found D7's refill contacts out of
     equilibrium with a floating electrode (its noise 18–43 % above `kT/C`, depending on the
     feeding strip: the size would depend on R): the level's metals take thermal-wall
     contacts (`thermal_contacts`, DEC-43; PHYSICS.md §2.11, Thermal noise), at the price of
     Sharvin's contact resistance, part of the R that sets the pace.*
   - The display: the contact's potential traced with axes, its spread and its pace
     marked. The hover text says the trace is about `√N` noisier than a real metal's, `N`
     electrons to a macroparticle.
2. **A drive's frequency on a slider** (1–2 days). Test: the AC conductivity through the
   level path against D2. *AC and induction:* **Carriers' inertia** (at ωτ = 1 the current
   lags 45°: a phase goal), **Tuned tank** (*built 2026-11-27*, DEC-51: Ringing tank's
   tank driven by the supply's sine, its amplitude and frequency), **Plasma resonance**
   (a floating plate driven at its resonance; *built 2026-11-28 on the uniform field*,
   DEC-53: a plate 16 × 16 of a dense metal, its heat the goal, the field's amplitude and
   frequency the controls).
   *Relaxation and Plasma resonance, probed 2026-11-27 (`prototypes/relaxation/proto.py`,
   `prototypes/plasma/proto.py`): neither is a quick level with the engine as it is.* A
   floating contact on a short wide strip (4 × 10, the levels' metal, ω_p τ ≈ 2.5), kicked
   by a plate stepping to 40, relaxes without ringing: from 10 to 0 in ~1.5 at capacitance
   0.03 (an undershoot of ~3 %), to 1/e in ~0.8 at 0.3 and ~1.6 at 3, with either kind of
   contact; nothing at ω_p shows on the contact. In the lumped picture the strip is a
   resistance R = L/τ in series with its carriers' inertia L = ℓm/(nq²w), and the contact's
   own capacitance (~1.5, from the decay at small C) keeps τ/√(LC) near the critical 1/2:
   ringing needs a longer mean free path (τ ≳ 1–2), and the creeping response alone is what
   Thermal noise's relaxation goal already measures. An isolated plate driven by a held
   electrode is refused (OP-1: it would draw charge from the open world's infinity), so a
   plate's own plasma resonance waits on the uniform AC field (item 4) or floating drives.
3. **Ring shapes** (a rectangle with a rectangular hole, contacts on its outer and inner
   sides; 2–3 days). Tests: the ring's background field (two rectangles' closed forms), the
   Corbino magnetoresistance against Drude's 1 + (ω_c τ)², its quarter-turn symmetry.
   **Corbino disc** (metals); **Generator** (a cut ring in the swinging solenoid, contacts
   either side of the cut on a load: Faraday's law driving a circuit; AC and induction).
   *At risk (2026-11-26, measured on strips for Thermal noise: DEC-45,
   `prototypes/noise/DESIGN.md`): at the levels' frequencies a cut is a capacitor, about 0.6
   across a slit 4 long (its faces a screening length apart, as much as a contact's own
   capacitance), which may carry the ring's current past a load across it; and a partial
   cut's neck has a resistance that changes with each realization. Measure a cut ring
   before designing the level.*
4. **A uniform AC electric field** (`TubeSpec` gains E(t), the electrodes' response a
   further unit system, an AM waveform; 3–4 days). Tests: an isolated plate's polarization
   against the electrostatic solution; a ring's shielding against the Drude dielectric
   function ε(ω) = 1 − ω_p²/(ω(ω + i/τ)) (shielded below ω_p, passed above); the
   symmetries of linear response. **Polarization**, **Faraday cage** (a ring keeps the
   field out: floating contacts inside read nothing), **Receiving antenna** (a strip on a
   tuned tank).
   *Status (2026-11-28; DEC-52):* the field and its electrodes' response (U1, U3), an
   isolated plate's static polarization (U2) and its AC response through its resonances
   (U4: within 2.4 % of the kinetic theory of the same metal; a square's corners spread its
   plasma resonance over a band of modes, and a fluid model misses the peak by 6–9 %) done;
   the player's supply on the field (a terminal, as the solenoid's: its strength and a
   sine's frequency) done; **Plasma resonance** built (DEC-53). A ring's shielding not yet
   measured; next on the field, **Polarization**, **Faraday cage**, **Receiving antenna**.
5. **Temperatures** (a contact's temperature; then a lattice that warms cell by cell, its
   heat flowing to a bath; about a week). Tests: the model's Seebeck coefficient and
   thermal conductivity from its Boltzmann equation (derived first, Wolfram), the Kelvin
   relation Π = ST (Onsager's reciprocity, a symmetry test), the Lorenz number
   (Wiedemann–Franz). *Heat and noise:* **Hot carriers** first, the introduction (moved
   from item 1, 2026-11-05): the carriers' temperature as a mean, their energy in the
   drift's frame over a region against the lattice's kT (resolution-free), a map hotter
   where the field is strong (Long and thin's thin strip already warms its carriers). One
   control scales it, so an introduction; its reality remark says real metals' electrons
   barely warm outside small constrictions. Then **Seebeck**, **Peltier**,
   **Thermocouple** (Few or many's two densities), **Self-heating** (the resistance rising
   with temperature).

### Phase 3: new stages (about two to three months)

*Status (2026-11-14):* item 1's engine and validation are in (docs/DARWIN.md §5, DEC-13;
PHYSICS.md §2.12) with one level, Self-inductance (DEC-32). The Transformer is an interlude,
not a level (SPEC.md §14; docs/HANDOFF.md); Skin effect, Shielding and Induction heating are
not designed. Items 2–4 not started.

1. **The carriers' own magnetic field** (the Darwin limit in the z-invariant world, a
   finite c; about two weeks). The field along z from the current in the plane (the
   current density's stream function on a grid), the induced E (Darwin's transverse field,
   solved implicitly), the magnetic force. Tests first: a ring's inductance (a solenoid's,
   per length), nested rings' mutual inductance, a slab's skin depth, the magnetic energy
   ½LI², the symmetries (B odd under time reversal and the mirror). *AC and induction:*
   **Inductor** (a ring's current rising at L/R), **Transformer** (nested rings), **Skin
   effect**, **Shielding** (a ring keeps an AC field out), **Induction heating**; the
   eddy-current levels revisited for thick plates.
2. **Semiconductor devices** (two species in one lattice, a doping profile, generation and
   recombination; about three weeks). Tests: a junction's built-in potential (kT/q)
   ln(N_A N_D/n_i²) and depletion width, the Shockley diode law, detailed balance
   (np = n_i² at rest, a symmetry test), the minority carriers' diffusion length √(Dτ).
   *Transistors:* **Diode**, **LED** and **Photodiode** (recombination as light, light as
   generation), **Bipolar transistor**; a junction-transistor finale.
3. **Full electrodynamics for the carriers** (the tube world's FDTD field acting on them;
   three to four weeks). Tests: the plasma's dispersion ω² = ω_p² + c²k², a Drude slab's
   reflection (Fresnel with ε(ω)), a half-wave antenna's resonance. **Shiny metal**
   (reflects below ω_p), **Transparent metal** (passes above), **Half-wave antenna**;
   perhaps surface plasmons.
4. **Classical blackbody radiation** (after item 3, which it needs: the field acting back on
   the charges; the owner, 2026-10-27). Thermal charges (a metal's carriers, or charged
   oscillators spread over frequencies, Planck's own set-up) in a closed conducting cavity,
   run to equilibrium with the field: classically each cavity mode holds `kT`
   (equipartition), the Rayleigh–Jeans law, `u(ω) ∝ ω kT` in this z-invariant world (the
   mode density grows as ω; `ω² kT` in 3D). On a grid the modes stop at its finest
   wavelength, so the total stays finite but grows with the resolution: refining the grid
   pours energy into the new high-frequency modes, the ultraviolet catastrophe as a slider.
   Tests: each mode's mean energy `kT` (statistical, over long runs, as D7, the
   one-dimensional blackbody of a circuit's modes); the spectrum against `ω kT`; the total
   against the mode count. A cheaper step first, needing no two-way solver: Planck's
   oscillator, a charged harmonic oscillator in a thermal radiation field with radiation
   reaction (the 3D engine's Landau–Lifshitz), its mean energy `kT` tied to the field's
   spectral density at its frequency. *Why classical physics failed:* **Planck's
   oscillator**, **Equipartition in a cavity**, **The ultraviolet catastrophe** (Planck's
   curve drawn beside it as what nature does: quantisation, which the game does not model,
   stated in the level's "How real").

### Phase 4: joining (the backlog)

The owner (2026-10-20): more worlds will come as they are thought of, and joining them is
reserved for when there is nothing better to do; a combination that is an easy win is done
right away, as soon as its pieces exist (Phase 1's item 6 now; the Faraday cage with a beam
after Phase 2's items 3 and 4, the crystal radio after 2 and 4, the bolometer after 5).
Toward every element cooperating with
every other at each scale. First a cooperation
matrix: every element and material per world (the particles' slice, the tube world) against
every other, each pair marked works, refused (with the reason) or not yet, kept as a test
the way `scripts/pairs.py` keeps the slice's pairs, and the gaps it shows ranked by what
they would showcase. The levels already in view (besides Phase 1's item 6): **Faraday cage with a beam** (a beam inside a ring flies
straight while one outside wobbles), the AC arc's finale **Crystal radio** (antenna, tank,
vacuum diode, RC: the AM signal recovered), a **bolometer** (a beam's power read by the
heat it leaves on a strip). Further: the same materials at every scale where their
phenomena exist (a resistive conductor, a dielectric, a magnetic material in both worlds).

**A potential direction: trapped-light plasma bubbles, "ball lightning"** (the owner,
2026-11-27: kept for the future, not scheduled; take it up when planned features have made
most of its pieces, and keep the table current as they land). An intense wave in a plasma
near its critical density pushes the electrons out (the ponderomotive force), digs a round
cavity and stays trapped in it as a standing wave about half a wavelength across, its
electric and magnetic energy exchanging; the electrons pile into a shell, the ions follow
slowly, and the bubble then grows as `R ∝ t^{2/5}` (a cylinder) or `t^{1/3}` (a sphere).
Measured in a laboratory with terahertz pulses (Zhou et al., *Ball-lightning-like
relativistic terahertz solitons*, Nature Photonics 2026, doi 10.1038/s41566-026-01899-y;
preprint doi 10.21203/rs.3.rs-6473214/v1; its supplement: a 2D particle-in-cell run, a 0.3
THz pulse of 2 cycles at ~10 GV/m into a pre-ionized plasma at 0.7 n_c, Ar⁺ ions moving, 80
ns). Proposed for natural ball lightning by H.-C. Wu (*Relativistic-microwave theory of ball
lightning*, Sci. Rep. 6, 28263 (2016); arXiv 1411.4784): a lightning step's bunch of ~7 MeV
electrons strikes the ground, its transition radiation is a single-cycle 1 GHz pulse, and the
pulse digs a bubble ~24 cm across in air ionized to 4 n_c. The two are one simulation: with
time in wave periods and length in wavelengths the motion depends only on `n/n_c` and
`a₀ = eE/(mωc)` (the supplement's §V; its Table S1: 200 µm, 10 GV/m, 100 ns in the laboratory
against 30 cm, 53 MV/m, ~1 s in air), so a game run would show both through its scales (the
lifetime is set by losses that do not scale so: collisions, radiation). Other kinds of
laboratory fireball are not this mechanism (IPP Garching's plasmoids over a water discharge:
hot gas at ~4000 K kept by plasma chemistry), and the one natural spectrum (Cen, Yuan and Xue,
PRL 112, 035001 (2014)) shows soil elements, so a "How real" entry would call the bubble one
theory among several. The owner's interest: the electric field and the particles' motion,
shown in a slice through the ball (an axisymmetric run's meridional plane is exact, and a
slider over z its cross-sections) or in a 3D run's slices; not the spectra. Probably an
interlude (SPEC.md §14). The pieces, and what would bring each:

| Piece | Status (2026-11-27) | Brought by |
|---|---|---|
| A wave field acting on the carriers (an electromagnetic particle-in-cell) | `fdtd2d` exists, one-way (the maps) | Phase 3 item 3 |
| Relativistic carriers in the tube world (`a₀ ≳ 1`) | Newtonian, refused above 0.1 c | not planned; small once item 3 is in |
| A free plasma: mobile electrons and ions, collisionless, neutral | metals: carriers on a fixed lattice; ions only as beams | Phase 3 item 2 (two species) in part |
| An already-ionized start (no field ionization) | the metals' carrier fill | as it is |
| A pulse or driven tip as the source | supplies, the solenoid's AC drive, antennas in the slice | the optics stage's sources (SPEC.md §8) |
| A true sphere: an axisymmetric (r, z) geometry | absent (the tube world is z-invariant); a 2D run shows a cylinder | not planned |
| Long runs (the ions' phase: 10⁴–10⁵ periods; a reduced ion mass otherwise) | levels' 30 s preview | the interludes' format (SPEC.md §14) |
| Views: the field in a slice, particles near it, a time-averaged energy map | E and B_z maps, `EM_TAU` averaging, particle glow | as it is, plus a slice slider for 3D |
| Tests: the plasma's dispersion, a soliton's analytic profile (Farina and Bulanov, PRL 86, 5289 (2001)), postsolitons (Naumova et al., PRL 87, 185004 (2001)), the expansion laws | none | with the pieces above |

**For the owner, when each step starts** (none blocks Phase 1): the gate's settling
(long windows or a pre-settled start); the three new arcs or one larger metals arc; the c
of the metal levels for the magnetic stage; the order of the two later stages (proposed:
the magnetic field first).

## Progress

- **2026-10-13, the physics (PHYSICS.md §2.11, "Conductors: the Drude metal"):** the
  conductor's interior (`physics::lattice`: the jellium background in closed form, the
  cores, the collision step `Lattice::advance`), integrated in `Tube` (`lattices`, the
  Joule heat and the collision count in `TubeState`), validated against the Boltzmann
  equation of the model: D1 conductivity −1.8 %, collision rate +0.3 %, D3 energy
  balance to 2e-12, D4 the conductivity tensor in B_z 1.2 % (Hall factor 4/π), D6
  Einstein −0.4 %, and the self-consistent resistor between two contacts +0.1 %.
- **Changed from decision 1:** the cores are placed at random, not jittered off a
  lattice. A lattice jittered by less than a cell (to keep the cores apart) leaves open
  corridors, and even one jittered over whole cells has free paths more regular than the
  Boltzmann equation's: σ 10–22 % off. Random cores (an amorphous metal) have exactly
  exponential free paths; at `a² n_ion ≤ 0.005` the medium's own correction is ≤ 3 %.
- **Levels' constraint:** `a² n_ion = a/(2ℓ) ≤ 0.005`: the cores are small against
  their spacing (`a/s ≤ 0.07`); they are drawn as dots, larger than their radius.
- **2026-10-14, the levels' machinery:** metals in tube levels (`MetalSpec`: a rectangle,
  its contacts, the carriers' density, q/m and thermal speed, the mean free path and core
  radius, macroparticles per area), setup checks (dense cores, the plasma period and the
  mean free time resolved, nothing inside a metal), the editor's controls, a contact's
  lead current (`Carriers::Net`), potential goals against another electrode (a Hall
  voltmeter), the display (the outline, the cores, the carriers faint with a traced
  sample showing the zigzag and the drift, the Joule heat), the maps' and the Maxwell
  field's backgrounds, frames kept sparsely for long runs, the inspection tooltip.
- **Contacts, changed three times:** the cathodes' space-charge limit made a contact a
  cold reservoir (the Joule heat negative), then, releasing thermal carriers, a layer
  with its own voltage in front of an injecting contact (a potentiometer read 8 for 10).
  Ohmic contacts (the device Monte Carlo codes' condition: the layer in front of a
  contact kept neutral) give the bulk field V/L to 0.2 %; first they placed Maxwellian
  carriers in the layer (kT each, where those reaching the face bring 1.5 kT: every
  contact a heat sink, found when a wide strip's lattice heat came out negative), now
  they emit from the face as a thermal wall: the lattice takes 90 % of IV.
- **The levels' material:** kT/q = 4 (thermal speed 2), small against the supplies' tens
  so that the contacts' and walls' own voltages stay a few per cent; ℓ = 1, a = 0.01.
- **Levels:** Ohm's law and Potentiometer (introduction), Hall probe (intermediate), in
  the arc "Inside the components: metals".
- **The walls' layer is physics:** a metal at a potential against its surroundings
  carries a surface charge, spread here over the Debye length (0.4): depleted at the
  walls when positive, accumulated when negative, uniform at 0 (PHYSICS.md §2.11).
- **2026-10-14, D2 and D5:** the AC conductivity against the Boltzmann equation at
  `ωτ ≈ 1` (2.3 %); screening within the Debye length (+1.0 %, once the carriers'
  softening is well below it: at the levels' preview resolution the layers are ~8 % too
  thick). D5 as planned (an excess charge relaxing) has no clean reference here: with
  `τ ∝ 1/v` the slow carriers' long free times give the decay no single rate, and a
  finite strip's depolarization field is not uniform.
- **Levels:** Long and thin (introduction, after Ohm's law): two strips in series, the
  junction on a second supply; equal currents need V₂/V₁ ≈ 1/5.3 (L/W alone gives 1/5;
  the thin strip's stronger field warms its carriers). The Potentiometer and the Hall
  probe retuned for the thermal-wall contacts (the null at 9.05 for 30; B on 1.0–1.4),
  their goals averaged over t = 10–80 against the floating contacts' noise.
- **Open:** D7 (Johnson noise); a warming lattice; a Hall level with both signs of
  carriers.
- **2026-10-18, D7:** fluctuation and dissipation as Nyquist's: a shorted resistor's
  charge carried spreads as `2kT/R` (−1.4 %, statistics 1.7 %, 16 seeds; PHYSICS.md
  §2.11), with kT a macroparticle's. **No noise level**, as the levels' sketch had
  planned: a macroparticle is a line of charge infinite along z moving as one, so the
  noise is the model's graininess (it halves when the macroparticles double); a real
  conductor's carriers fluctuate independently along z and its noise vanishes in a
  z-invariant world. A noise goal would be neither verifiable (preview and verification
  disagree by design) nor real physics.
- **Owner 2026-10-20: can the current's fluctuations from the carriers' thermal motion be
  measured in a resistor?** Yes, in a real one: Johnson–Nyquist noise, `⟨I²⟩ = 4kTΔf/R` (a
  shorted resistor) or `⟨V²⟩ = kT/C` across its own capacitance; the owner asked to note it
  as a level idea. In this model it stands as decided above: the noise is real for the
  model's line charges (D7 verifies `2kT/R` and `kT/C` with kT a macroparticle's) but not for
  a metal's carriers, and a goal on it would not survive the verification's finer
  macroparticles. What the game shows of it now: the metal maps' noise (each cell's current
  and power with its standard error, the carriers' thermal motion: PHYSICS.md §2.11), the
  floating contacts' wandering potentials, and the beads on the leads moving both ways. A
  level could still make it a goal if the verification kept the preview's macroparticles
  (refining the step only) and the goal were stated in the model's own kT (the noise
  against `√(kT/C)`, resolution-free): the owner to decide (task list).
  - 2026-11-05, decided (the owner, of the options below: "that's good"): no goal on the
    noise's absolute size. Phase 2 item 1 is a level with two resolution-free goals instead:
    the size of two floating contacts' noises as a ratio (`√(C₂/C₁)`), and the noise's pace
    (its correlation time, about `RC`), which a real metal shares. Chosen as the most
    educational: both are read off the trace, the obvious control (the resistance) changes
    the pace and not the size, and `kT/C` is the reset noise of every camera pixel and
    sample-and-hold. Not chosen:
    - the absolute size against the model's `√(kT/C)` with the verification keeping the
      preview's macroparticles (a goal at 1 by equipartition: only `C` to tune, and a rule
      that no other level needs);
    - the correlation time alone (a number the player cannot see forming);
    - hot carriers as a noise ratio (moved to item 5 as a temperature, a mean);
    - shot noise suppressed by space charge in a vacuum diode (the emitters give off their
      charge deterministically: it needs an emitter at random first).
- **Owner 2026-10-19: the Hall probe does not show that the field pushes the electrons
  aside.** Each strip in a field now carries the Hall effect's arrows: the carriers'
  drift, the magnetic push on it and the electric push back across the strip
  (`TubeRun::hall_forces`; test `hall_forces_balance`: opposite, the electric 1.022 of the
  magnetic once the charge has piled up, within the dielectric relaxation time ≈ 0.2).
  A force map (the force on the carriers, its electric and magnetic parts over the board)
  was proposed and left: the arrows answer the request.
- **Owner 2026-10-19: Ohm's law looked AC from its wiring; show the electrons' drift on
  DC, the traced ones constant in number.** The level is DC (supply 30, lead currents
  ±3.0 ± 0.3 throughout); with the supply off, as the level opens, the leads carry the
  thermal noise's current, both ways, and their beads wander. Chevrons across each metal
  now move with its carriers' mean displacement, the drift (0.38 per time unit in Ohm's
  law, `I/(ρW)` within 1.7 %: test `metal_drift_carries_the_current`), faint when it is
  noise; a traced carrier a contact takes is replaced by another drawn uniformly from the
  metal (40 throughout; replaced by the newest, just given off, they gathered at the
  contacts).
- **2026-10-19, Positive carriers (intermediate, after the Hall probe):** two strips in
  the player's solenoid, the upper of the levels' metal, the lower's carriers positive
  (`q/m = +1`, as zinc's or beryllium's behave), each with floating side contacts. Both
  tops above their bottoms need the currents opposite: the carriers then move the same
  way, and the field pushes electrons down and positive carriers up. Building it showed
  three faults of the display, fixed (PHYSICS.md §2.11):
  - the frames' field on the CPU (the Hall arrows, the field map's arrows) softened each
    carrier as `r⃗/(r² + ε²)`, never quite Coulomb's: a strip's thousands of carriers
    failed to cancel its background by `2λε²/r³` each, a field across the other strip
    (0.6 between the lower strip's contacts) that took its electric arrow to 1.7 times
    the magnetic. The carriers are now rods of radius 0.5, Coulomb's beyond, like the
    physics' thinner ones;
  - the electric push, taken on one frame along the centre line, scattered by more than
    its size on the weakly driven lower strip: it is now the field across the strip's
    middle, recorded by the run at every frame, averaged over the drift's time unit;
  - the inner contacts' leads ran through the other strip: leads now avoid metals (test
    `leads_cross_no_metal`).

  `hall_forces_balance` now covers all three strips: 1.049, 0.957, 1.288. The lower
  strip's ratio follows its weaker drive (driven at −30 like the upper: 1.043), not its
  carriers' sign.
- **2026-11-02, Phase 2 item 2, a drive's frequency on a slider (DEC-30):** a level lists
  `limits.supply_omegas`; every supply whose target a sine drives gets a logarithmic
  frequency slider (the owner: logarithmic, the answer clear of its ends and middle by 5 %
  of its length), the supply's `omega`. A frequency set on it runs bit for bit as the same
  frequency written into the level (`crates/level/tests/frequency.rs`: Rectifier, Triode,
  Eddy currents). `generator window --omega` scans it.
- **2026-11-04, Phase 2 item 3's remainder, contacts on a ring's inner side (DEC-40):** a box
  in a ring's hole is a contact, flush with one of its walls or filling it (giving off
  carriers from every face); its lead is drawn across the ring (refused with the carriers'
  own field, DEC-27); contacts meeting at a corner share their layers there. D12 (the Corbino
  disc, PHYSICS.md §2.11): the conductance's ratio to B = 0's against the Boltzmann
  equation's `Re σ̃(ω)/σ̃(0)` within 2.4 % and 0.3 % at ω τ ≈ 0.5 and 1, the Hall ratio within
  1.2 %; its mirror and quarter turn (Y30). The levels: the Corbino disc next.
- **Open: the AC mobility through a level** (the plan's test, not committed: its draft in
  `prototypes/ac_mobility_test.rs`). Ohm's law's strip on a sine of
  amplitude 10 (200 macroparticles per area, cores of radius 0.001 so that the medium's own
  correction is −0.4 %), the carriers' drift over the strip's middle against the mean field
  there (the potential's drop across it), fitted at ω over 16 and 24 periods, three seeds:

  | ω/κs | measured μ | Boltzmann (D2's `mobility`) | error |
  |---|---|---|---|
  | 0.4 | 0.2245 ∠−9.5° | 0.2255 ∠−12.4° | 5.2 % |
  | 1.2 | 0.1970 ∠−26.4° | 0.1915 ∠−30.4° | 7.6 % |

  Required 5 % (as D1, D2). The magnitude agrees (−0.4 %, +2.9 %); the drift lags the field
  3–4° less than the Boltzmann equation says, the seeds within about 1°. D2's periodic box
  at the same ω/κs (1.25, dt 0.02) lags 1.3° less (−30.0° against −31.3°), so 2.5–3° come
  from the level. Not the frames' timing (the driven contact's potential in each frame is
  `10 sin ωt` at its time to 1e-7), not the walls' layers (the inner band, 1.25 from the
  walls, lags less still: −24.8°). The step: at ω/κs = 1.2, seed 1, steps 0.035, 0.0175,
  0.00875 give −26.5°, −27.3°, −28.2°, toward the theory but within the seeds' scatter. To
  try next: more seeds per step (a first-order error of the carriers' kick against the
  field, which D2's smaller step hides); the carriers' mutual scattering as macroparticles
  (in the level they interact, in D2's box they do not: momentum-conserving collisions that
  mix fast and slow carriers would narrow the spread of their free times, and with it the
  lag; it would fall with the macroparticles' weight, `carriers_per_area`). Until settled,
  levels whose answer is a phase at ωτ ≈ 1 (Carriers' inertia) wait; the Transformer's
  goals on heat do not depend on it.
  *2026-11-15, at ω/κs = 1.2, four seeds each (`prototypes/ac_mobility_probe.rs`, the draft
  with its macroparticles, step and frame spacing set from the environment; the outputs in
  `prototypes/ac_mobility_scans.out`):* the macroparticles' mutual scattering is **not** the
  cause: the shortfall grows as they get lighter, −27.2°, −27.5°, −25.7°, −22.2° at 50, 100,
  200, 400 carriers per area (Boltzmann −30.4°). Nor is the frame spacing (which grows with
  their number): the same runs read from every 2nd, 4th, 8th frame give the same phase
  (−27.2°, −26.7°, −26.8°, −27.1°; only the magnitude rises with the spacing). The step
  matters as well: at half the step 50 per area reach −28.9° (2.9 % of the size: within the
  5 %), 400 per area −25.1° (10.3 %). So the error grows with the carriers' number and with
  the step together, which suggests a step error in how the carriers' own field acts on
  them (the space-charge response) rather than in the collisions. Next: the step at 400 per
  area down to a quarter, and the same scan in D2's box with the carriers' field switched on.
