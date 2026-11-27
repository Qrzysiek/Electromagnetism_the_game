# Resolution: design documents' contradictions (2026-11-27)

The verdicts and fixes, one per finding of `AUDIT.md`. The owner decided every finding on
the audit's page (https://claude.ai/artifact/JYXUYLPshzgfk7HpYanCyj, its `decisions.json`,
2026-11-27 11:07–12:07 UTC): 25 as proposed, S1 and S7 with fixes of the owner's own
(quoted below). The documentation went in one commit (*docs*: "Design documents' audit
resolved"), T2's code in a second (*T2*), after its heavy tests (all 533 selected by a
declaration change; the owner chose to run them unattended). *docs* is `092337c`; *T2* the
commit after it (`audits/README.md`).

| Finding | Verdict | Fix | Fixed in |
|---|---|---|---|
| S1 (3D against the z-invariant world) | the owner's fix: "The goal is in the end so that the engine is able of full 3d computations. We have for now only 2D visualisation. It is most efficient approach to show most of the physics in the symmetry that reduces the computational cost for the phenomena which can be shown in this way. Later we can think of something 3d for the things that cannot be shown strictly with reduction to 2D. We can consider though different reductions than z-invariance." | SPEC.md §2.1 and §4 rewritten (real 3D physics, reduced by a symmetry where the phenomenon allows; the mirror slice and z-invariance in use, others possible; full 3D the goal); DEC-46 | docs |
| S2 (FDTD and PIC "far future") | agreed | SPEC.md §2.4 rung 4 and Stage 7: PIC in use, FDTD built one-way, coupling planned | docs |
| S3 (Liénard–Wiechert "later") | agreed | "(later)" dropped | docs |
| S5 (semiconductors) | agreed | SPEC.md §3 step 3 and §8 adopt DRUDE.md's particle model (two species in the lattice, ~3 weeks, Phase 3 item 2); drift–diffusion its tests; §3's first-principles line and §8's methods line with it | docs |
| T2 (two preview budgets) | agreed | `cost.rs`: the preview and verification meters take the level's world's budgets (tube levels 30 s and 3 min, high within the 100 % allowance); test `budgets_per_world`; DEC-49; CLAUDE.md's budgets line; TUBES.md's question 4 closed | T2 |
| J1 (eddy currents "out") | agreed | JACKSON.md §5.18 built (tube world), out of "Out of reach" | docs |
| S4 (headers "planned") | agreed | the three headers updated | docs |
| S7 (GPU for a wave solver) | the owner's fix: "GPU can be used for the full-wave solver if it would bring benefit without impacting visualisation much." | SPEC.md §8 (Metals), CLAUDE.md (the authoritative path) and the playbook (P-12 and its rule) allow it; how its results stay reproducible where they decide a verdict is settled with its design (noted, not decided); DEC-48 with the GPU's measured load; widened the same day by the owner ("if you find that you can gain some performance for the simulations, I don't know for example as some initial solver which is then passed to cpu for refinement in iterative algorithms or something and additionally this does not create bottleneck hindering the visual computation"): any simulation, DEC-48's history | docs; the widening after `b52ce4e` |
| S8 (optics' method) | agreed | SPEC.md §8's Method rewritten (the shared FDTD, two resolutions, Mie and Fresnel as references); JACKSON.md's F:optics; DEC-47; playbook P-18 (one shared engine) | docs |
| T1 (leads straight or routed) | agreed | dated line on TUBES.md's decision 1 (2026-10-12) pointing to DEC-26 | docs |
| T3 (verification "exact model") | agreed | TUBES.md's decision 2 (2026-10-07) annotated with what was built | docs |
| H1 ("nothing pushed") | agreed (move to history) | HANDOFF.md's 2026-11-15 section moved to a new *History* section, marked as since pushed; its open findings listed in *Start here* | docs |
| D2 (the Generator's cut) | agreed | DRUDE.md's Generator marked at risk with DEC-45's measurement; HANDOFF.md's "not measured" now "measured on strips" | docs |
| J2 (no line charges) | agreed | Pr. 11.13 re-examined: the tube world's line charges move across their length and its B is B_z; the problem needs a current along z and B in the plane: still set aside until those exist | docs |
| B1 (blackbody "out") | agreed | BRAU.md §4.2.4 split: the classical cavity planned (DRUDE.md Phase 3 item 4), the Einstein coefficients out | docs |
| P1 (open problems not logged) | agreed | OP-2 (the AC mobility's phase) and OP-3 (dense coupled rings), with a short literature search each; HANDOFF.md cites them | docs |
| S13 (100× tighter for every outcome) | agreed | SPEC.md §2.3: flights by tolerance, tube runs by resolution and error bar (met, missed, uncertain) | docs |
| S6 (mean field "a slice of 3D") | agreed (superseded in place) | SPEC.md's plan marked superseded for the tubes, kept as written | docs |
| S9 (optics "unlike the other bodies") | agreed | SPEC.md §8's Model reworded with S8 | docs |
| S10 (level number ranges) | agreed | SPEC.md names the five arcs | docs |
| S11 (the September order) | agreed | replaced by a pointer to HANDOFF.md | docs |
| S12 (status "draft v2") | agreed | SPEC.md's status line | docs |
| T4 (TUBES.md's open questions) | agreed | items 1–3 marked answered (docs); item 4 closed with T2 (T2) | docs, T2 |
| D1 ("the full suite") | agreed | DRUDE.md: "the fast tier and the affected heavy tests" | docs |
| X1 (level numbers in titles) | agreed (history lines) | dated history lines on DEC-5, 6, 7, 9, 10 | docs |
| X2 (DEC-42 "in design") | agreed | DEC-42's status | `e9e2d13` |
| C1 (finales multi-stage) | agreed | CURRICULUM.md principle 4 and the Master tier per world | docs |
