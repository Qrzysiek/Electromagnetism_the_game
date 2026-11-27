# Design documents: contradictions (2026-11-27)

Audited: `worktree-tubes-next` at `e9e2d13` (its working tree before that commit; the audit found X2 there and the commit fixed it) (the design documents; PHYSICS.md and the code as the record of what is built). The page delivered to the owner: https://claude.ai/artifact/JYXUYLPshzgfk7HpYanCyj (private). Scope: read in full SPEC.md, docs/CURRICULUM.md, the plan sections of docs/DRUDE.md, docs/TUBES.md (decisions and questions), CLAUDE.md, playbook/ (rules), docs/TESTING.md, docs/OPEN_PROBLEMS.md, docs/STAGE1_PLAN.md; checked by status and decision lines docs/DECISIONS.md, docs/JACKSON.md, docs/BRAU.md, docs/DARWIN.md, docs/CIRCUITS.md, README.md (level references), docs/HANDOFF.md. Not audited: docs/LEVELS.md (data) and the progress logs (old values there are history). Consistent: TESTING.md with CLAUDE.md; the playbook slider and timing rules with CLAUDE.md and `slider_ranges_hide_the_answer`; README level numbers; CIRCUITS.md status.

27 findings: 6 high, 10 medium, 11 low. Line numbers as of `e9e2d13`.

## S1 (high, live conflict): “Physics is always truly 3D” against the z-invariant world

- **A** (SPEC.md:21, :126): “The engine is three-dimensional from the start.” … “Decision: physics is always truly 3D … ‘Flat’ physics with a 1/r field is excluded.”
- **B** (PHYSICS.md:288 (§2.11); TUBES.md:124; DRUDE.md:29): The tube world is z-invariant: line charges, potential −2λ ln r, 2D boundary elements. Allowed by the owner’s rule of 2026-10-07: “only 3D physics a symmetry justifies”.
- **Proposed fix:** Amend SPEC §2.1 and §4: physics is 3D, or a 3D problem reduced by a symmetry (the mirror slice, z-invariance), as the owner ruled on 2026-10-07.

## S2 (high, stale status): FDTD and particle-in-cell called “optional, far future”

- **A** (SPEC.md:46, :191): “FDTD / PIC on a grid, only where materials, cavities or waveguides need it (optional, far future).” Stage 7: “Optionally FDTD/PIC”.
- **B** (PHYSICS.md §2.11; crates/physics/src/fdtd2d.rs): The tube world runs on macroparticles in a grid field (particle-in-cell), and `physics::fdtd2d` computes its Maxwell field for the maps.
- **Proposed fix:** Rung 4 of the model ladder: PIC in use (tube world); FDTD built, one-way so far; full coupling planned (DRUDE.md Phase 3 item 3).

## S3 (high, live conflict): Liénard–Wiechert listed as “later” and as implemented in the same document

- **A** (SPEC.md:45): “3. Liénard–Wiechert retarded fields of point charges, with Landau–Lifshitz radiation reaction. Exact classical electrodynamics in vacuum (later).”
- **B** (SPEC.md:80): “Status: implemented (PHYSICS.md §3.3): … retarded Liénard–Wiechert interaction for finite c … Radiation reaction for beam particles (Landau–Lifshitz in the total field).”
- **Proposed fix:** Drop “(later)” from rung 3.

## S5 (high, live conflict): Semiconductors: three methods and three timelines

- **A** (SPEC.md:94, :114, :164): “drift–diffusion semiconductors, resistive bodies with J = σE stay far-future”; “Semiconductor devices, ensemble Monte Carlo … Far future.”; “Semiconductors: drift-diffusion … The most expensive stage, possibly never.”
- **B** (DRUDE.md:415; HANDOFF.md plan item 4; SPEC.md:107): “Semiconductor devices (two species in one lattice, a doping profile, generation and recombination; about three weeks).” Resistors from first principles already ship (the Drude metals, levels 109–121).
- **Proposed fix:** SPEC §3 and §8 adopt DRUDE.md’s particle model (two carrier species in the lattice), its estimate and its place in Phase 3.

## T2 (high, live conflict): Two budgets for a level’s preview time

- **A** (CLAUDE.md:37): “A level’s timing … the preliminary answer … within 30 s … the verification within a few minutes … A bound may be exceeded by at most 100 % where that makes the level a lot better.”
- **B** (crates/level/src/cost.rs:214–222; CLAUDE.md:26; TUBES.md:239): “Preview: the game should answer a change within a fraction of a second.” `PREVIEW_LIMIT = 1.0`, `VERIFY_LIMIT = 20.0`, the meters CLAUDE.md names as the resource budgets. TUBES.md still asks: “Make them faster, or give tubes a budget of their own?”
- **Proposed fix:** Give cost.rs a budget per world that matches the owner’s rule (tube levels: 30 s preview, minutes for the verification), and close TUBES.md’s question. Thermal noise (42 s, 169 s) shows red on today’s meters by design.

## J1 (high, stale status): Eddy currents “out of reach” while three levels ship them

- **A** (JACKSON.md:247, :411): “§5.18 eddy currents. OUT (conductors as media).” and, under “Out of reach (all dimensions)”: “eddy currents (§5.18)”.
- **B** (CURRICULUM.md arc 13; levels/118–120): Eddy currents, Eddy currents in silicon and Laminations are built, in the Drude metals of the tube world.
- **Proposed fix:** Mark §5.18 built (tube world) and move it out of “Out of reach”.

## S4 (medium, stale status): Section headers still say “planned” above status lines that say built

- **A** (SPEC.md:75, :87, :96): “Beams (planned, with Stage 2)”, “Circuits (planned stage, after beams and gates)”, “Inside the components: electrons (planned, in this order)”.
- **B** (SPEC.md:80, :93, :97): “Status: implemented”; the circuit engine “in place” with its levels; “steps 1 and 2 are built”.
- **Proposed fix:** Update the three headers.

## S7 (medium, live conflict): A wave solver “possibly on the GPU” against “the GPU is for visuals only”

- **A** (SPEC.md:156): “A full-wave solver (e.g. FDTD on a grid, possibly on the GPU) would lift it and unlock Jackson Ch. 8 …”
- **B** (CLAUDE.md:11): “The authoritative trajectory path is f64 on the CPU and deterministic … The GPU is for visuals only.” `fdtd2d` is CPU f64.
- **Proposed fix:** Drop the GPU option for any field that can decide a verdict; keep it for display only.

## S8 (medium, live conflict): Optics’ main method: a separate boundary-integral solver, or the shared FDTD

- **A** (SPEC.md:162; JACKSON.md:75): “Method (chosen by accuracy, then cost): a frequency-domain boundary integral solver … Pulses and animation: Fourier synthesis over a band, or FDTD.”
- **B** (HANDOFF.md, Optics; DRUDE.md:450; the owner, 2026-11-27): The optics inventory builds on `physics::fdtd2d` (“a 2D run of ~10⁹ cell updates takes seconds”); “every element cooperating with every other”; the owner: extend the shared engine, a separate one only when necessary.
- **Proposed fix:** Rewrite SPEC §8’s method: optics in the tube world’s FDTD, the preview and the verdict at two resolutions; Mie series and Fresnel as test references. Record it in DECISIONS.md and mirror the principle in the playbook.

## T1 (medium, superseded, not annotated): Leads: straight, or routed with right-angle bends

- **A** (TUBES.md:246): Decision (2026-10-12) 1: “straight leads from each electrode to the nearest point of the envelope, drawn on the map”.
- **B** (crates/level/src/tube_em.rs:9–14; DEC-26): “routed along x and y with right-angle bends clear of every other electrode … (the owner, 2026-10-27; until then the shortest straight segment …)”.
- **Proposed fix:** Append a dated line to TUBES.md’s decision pointing to DEC-26.

## T3 (medium, superseded, not annotated): Tube verification: “the exact model”, or the same model at a finer resolution

- **A** (TUBES.md:139): “Speed decides the method: exact pairwise interaction where it is interactive, otherwise a mean field as the preview (with the exact model in the verification).”
- **B** (CLAUDE.md:34; PHYSICS.md §2.11): “`--refine 2` runs at the verification’s resolution”: the verdict compares the same macroparticle model at two resolutions, with an error bar from their difference.
- **Proposed fix:** Annotate TUBES.md’s decision 2 with what was built and when.

## H1 (medium, stale status): “Nothing pushed” against “main = worktree = origin/main”

- **A** (HANDOFF.md:126 (the session of 2026-11-15)): “Nothing pushed. 1d483cc … and the later commits are on worktree-tubes-next only; pushing, fast-forwarding main … wait for the owner.”
- **B** (HANDOFF.md, Start here (2026-11-26)): “main = worktree-tubes-next = origin/main at this handoff’s commit.”
- **Proposed fix:** Move the 2026-11-15 section to the history, or mark its items done.

## D2 (medium, finding overrides plan): The Generator’s cut ring, after the finding that a cut is a capacitor

- **A** (DRUDE.md:377; HANDOFF.md:249): “Generator (a cut ring in the swinging solenoid, contacts either side of the cut on a load: Faraday’s law driving a circuit)”; “the slit’s own capacitance may carry the current past a load across it; not measured”.
- **B** (DEC-45; prototypes/noise/DESIGN.md): Measured: at the levels’ frequencies a cut is a capacitor (about 0.6 across a 4-cell slit; the faces a screening length apart), and a partial cut’s neck changes with each realization.
- **Proposed fix:** Mark the Generator’s design at risk in DRUDE.md with the measurement; change HANDOFF.md’s “not measured” to “measured on strips (DEC-45)”.

## J2 (medium, stale status): “The game does not have line charges”

- **A** (JACKSON.md:289, :20): “Pr. 11.13 moving line charge. E and B transform. Needs line charges, which the game does not have.” Set aside: “Pr. 11.13 (line charges)”.
- **B** (PHYSICS.md §2.11): Every carrier and projectile of the tube world is a line charge (charge per unit length).
- **Proposed fix:** Re-examine Pr. 11.13 in the tube world and update the entry.

## B1 (medium, stale status): Blackbody radiation “out” while its classical half is planned

- **A** (BRAU.md:103): “§4.2.4 (blackbody radiation, Einstein coefficients): OUT (statistical, quantum).”
- **B** (DRUDE.md:426): “Classical blackbody radiation (after item 3 …; the owner, 2026-10-27)”: equipartition, the Rayleigh–Jeans law, “The ultraviolet catastrophe”.
- **Proposed fix:** Split the entry: the classical cavity planned (DRUDE.md Phase 3 item 4); Einstein coefficients out.

## P1 (medium, live conflict): Open questions that block levels are not in OPEN_PROBLEMS.md

- **A** (CLAUDE.md:9): “Open problems (questions the literature does not answer and that could not be derived in reasonable time) go into docs/OPEN_PROBLEMS.md, with what was searched and tried and the workaround in use.”
- **B** (OPEN_PROBLEMS.md; HANDOFF.md:240, :397): OPEN_PROBLEMS.md holds only OP-1 (resolved). HANDOFF.md: “The two open numerical questions that block levels”: the AC mobility’s phase, and the dense coupled rings (V-D10).
- **Proposed fix:** Log both as OP-2 and OP-3 with what was ruled out (from DRUDE.md Progress) and the workaround.

## S13 (low, live conflict): “Every outcome … re-checked at a tolerance 100× tighter”

- **A** (SPEC.md:34): “Every outcome (hit / miss / lost) is computed at a working tolerance and re-checked at a tolerance at least 100× tighter.”
- **B** (CLAUDE.md:34; PHYSICS.md §2.11): Tube levels re-check at a finer resolution (`--refine 2`), with an error bar from the preview–verification difference, not a tolerance.
- **Proposed fix:** SPEC §2.3: state the rule for each world (tolerance for flights, resolution and error bar for tube runs).

## S6 (low, superseded, not annotated): The mean-field plan “a slice of 3D”, built as a z-invariant world

- **A** (SPEC.md:109): “Their field is the 3D Green’s function convolved over sources confined to the plane (FFT), not a 2D Poisson solution: the world is a slice of 3D.”
- **B** (SPEC.md:97–99): “built, in a z-invariant world … not the slice of 3D that the mean-field plan below assumed”.
- **Proposed fix:** Mark the plan superseded, or move it to a history note.

## S9 (low, stale status): Optics “unlike the game’s other bodies, which are 3D”

- **A** (SPEC.md:161): “In the 2D slice optical elements are taken as uniform along z … a stated difference from the game’s other bodies, which are 3D.”
- **B** (PHYSICS.md §2.11): The tube world’s electrodes and metals are already uniform along z.
- **Proposed fix:** Reword with S8’s rewrite.

## S10 (low, stale status): Level number ranges in SPEC

- **A** (SPEC.md:100): “Levels 100–108 are the vacuum tubes … and 125–128 circuits in that world”.
- **B** (levels/; HANDOFF.md header): `99_vacuum_diode` is a tube level and `129_thermal_noise` is new. HANDOFF.md: “Levels are named here, not numbered: the numbers move.”
- **Proposed fix:** Name the arcs instead of number ranges.

## S11 (low, superseded, not annotated): “Order of the next work” from September

- **A** (SPEC.md:95): “Order of the next work (owner, 2026-09-27): realistic iterations of the instrument levels, then the Jackson series, then circuits, then the inside of the components.”
- **B** (HANDOFF.md, the plan (owner, 2026-11-26)): All four are done; the current order lives in the handoff’s plan.
- **Proposed fix:** Replace with a pointer to the handoff.

## S12 (low, stale status): SPEC’s status line: “draft v2, before writing code”

- **A** (SPEC.md:3): “Status: draft v2 … Before writing code, Claude Code presents a Stage 1 plan … and waits for approval.”
- **B** (STAGE1_PLAN.md): “Approved 2026-09-25.” 129 levels ship.
- **Proposed fix:** Update the status line.

## T4 (low, superseded, not annotated): TUBES.md’s open questions, answered below them

- **A** (TUBES.md:213–242): “Next, and questions for the owner”, items 1–4, each marked (owner).
- **B** (TUBES.md:244): Decisions (owner, 2026-10-12) answer items 1–3; item 4 (the preview budget) has no answer (see T2).
- **Proposed fix:** Mark items 1–3 answered; resolve item 4 with T2.

## D1 (low, superseded, not annotated): “Every step … the full suite”

- **A** (DRUDE.md:250): “Every step, done (CLAUDE.md): … golden hash, docs/LEVELS.md, its scales, a capture; the full suite; fast-forwarded to main.”
- **B** (CLAUDE.md:23): Heavy tests selected by `affected.py`; a full run “when the toolchain or Cargo.lock changes, on request, or when a bug escapes … no fixed cadence”.
- **Proposed fix:** Reword to “the fast tier and the affected heavy tests”.

## X1 (low, stale status): Level numbers in decision titles

- **A** (DECISIONS.md DEC-5, 6, 7, 9, 10): “Amplifier (level 123)”, “Wheatstone bridge (level 116)”, “Ringing tank (level 124)”, “Field-tuned damping (level 125)”, “Lock-in Hall (level 126)”.
- **B** (levels/): Now 124, 117, 125, 127 and 128.
- **Proposed fix:** Append a dated history line to each (entries are not rewritten) or drop numbers from new titles.

## X2 (low, stale status): DEC-42 says its level is “in design”

- **A** (DECISIONS.md:1565): DEC-42: “Status: in use (the measures since 2026-11-15; their level, Thermal noise, in design)”.
- **B** (DEC-45; levels/129_thermal_noise.json): Thermal noise is built and in use since 2026-11-26.
- **Proposed fix:** Update the status in the Thermal noise commit (this session’s own work).

## C1 (low, live conflict): “Each arc ends in a multi-stage level (gates)”

- **A** (CURRICULUM.md, principle 4): “Each arc ends in a multi-stage level (gates) that needs several modules at once: 5–10 elements.”
- **B** (CURRICULUM.md, arcs 12–13): The masters Magnetron and Strength and sign are single-stage tube levels with sliders.
- **Proposed fix:** Write the finale rule per world (gates for flights; combined controls and goals for tube levels).

