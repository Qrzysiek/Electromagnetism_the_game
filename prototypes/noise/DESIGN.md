# Thermal noise: the level's design with the player's capacitor (2026-11-26)

The owner (2026-11-26): start the new levels with Thermal noise, its size control a capacitor
on the floating contact on a logarithmic slider (DEC-44; the options were in
`LEVEL_CHECKS.md`). Runs: `proto3.py` (two strips, a kicker, lumped capacitances, cuts),
`proto4.py` (strip B as parallel branches strapped into one node), `scan3.py` (one line per
run in `runs3.out`), `kick.py`, `acf_long.py`, `verdict_mc.py`. Preview times below are with
16 cores, other runs sometimes sharing them.

## What the measurements decided

1. **A capacitor works as the size control.** B's lumped capacitance 0, 1, 3, 10 on the
   `proto2` geometry: the spread ratio 0.842, 0.474, 0.323, 0.209 (equipartition: C_A ≈ 0.33,
   C_B ≈ 0.46 alone); the decay 2.41, 4.49, 7.74, 18.9.
2. **The time goal needs a fold.** One kick's decay scattered by 16 % between seeds (2.30–3.38
   at a kick of 16 noise widths; a smaller kick 1.59–3.56); the pace 12–17 %. A square-wave
   kicker through the whole window, the goal folded at its period (DEC-42's history,
   `PotentialGoal::period`): 2.66–2.73 over five runs at ±10 and ±20 (linear), the unkicked
   pace over a window five times as long 2.60. The spread ratio of the residual (the kicks'
   mean response removed) agrees with the unkicked one.
3. **The ratio's statistics set the scale.** Each spread's relative error is about
   `√(τ/T)`: over 390 time units with B's τ ≈ 2.6 the batches scatter by 8 %
   (`acf_long.py` on a run to t = 2010). The first ~60–100 time units are a warm-up (the
   spreads 70–80 % of their later value): windows start at 60. Monte Carlo of the verdict
   rule (`verdict_mc.py`, OU noise): a ratio scattering 6.5 % meets a ±30 % window 90 % of
   the time.
4. **R0·C0 must be small.** With both controls mattering by ~2× the answer's τ is ~5 R0 C0.
   The levels' metal (density 2) gave R0 ≈ 1.3 and the kicker beside the contact half of
   C_B0: τ_min ≈ 1.4. Density 4 (step 0.028, `ω_p dt` 0.2) halves R0 (R ∝ v/(n W): Sharvin's
   contact resistance and the bulk's both); the kicker 2 from the strip lowers C_B0. Density 4,
   W 8: decays 0.44, 1.11, 3.17 at capacitors 0, 1, 3.
5. **A partial cut's neck is a lottery.** Cuts beside the contact (x = 7) at capacitor 1: decay
   1.11 (none), 1.27, 2.64, 3.16 at cuts 4, 6, 7 of 8. But between the preview and the
   verification: +23 % (cut 5), −11 % (6), −24 % (7), the uncut −2.4 %; and between seeds at
   cut 6, preview resolution: 2.57, 1.92, 1.61. The uncut strip agrees across seeds to 1 %.
   The neck's resistance depends on the realization (its few cores and carriers), so the
   player's cuts go fully through branches instead (`proto4.py`).
6. **The ratio verifies.** `cand1.json` (W 8 B, W 4 A, density 4, cut 7, capacitor 1): the
   ratio 0.503 ± 0.020 (preview 0.490); preview 43.5 s, verification 172 s.

## Parallel branches (`proto4.py`), and why no cut will do

B: three strips 4 × 4, their contacts strapped (one floating node), the capacitor on it; two
cuts, each through a branch beside its contact. Expected R × 1.5 and × 3; measured at
capacitor 1 (preview): decays 0.93 (none), 1.11 (one branch cut, × 1.2), 1.78 (two, × 1.9).

**In this model a cut is a capacitor at the levels' frequencies** (HANDOFF.md's finding for
rings: a cut does not open a ring). The slit's faces face each other a screening length
apart (`v/ω_p` ≈ 0.28 at density 4): about `L/(4π · 2λ_D)` ≈ 0.6 per unit length across a
slit 4 long, as large as the contact's own capacitance, and at ω ≈ 1/RC it passes about as
much current as the branch it cuts. That is why a cut changes the decay so little and so
irregularly (the necks above): the slit's capacitance rests on the screening layers, which
each realization and resolution resolves differently. A cut opens a branch only for paces
much longer than `R_branch C_slit` ≈ 0.6, where the spreads' statistics fail.

## The resistance through the field instead (magnetoresistance)

A short wide strip's resistance grows with |B| (Magnetoresistance's 4 × 10 strip: × 1.5, 2.6,
5.9 at B = 4, 8, 16 against B = 1; Strength and sign's: × 2.5 at 8, × 5.8 at 16), converged
and verified in those levels. Classically a magnetic field does no work and leaves the
equilibrium as it was (Bohr–van Leeuwen): `⟨V²⟩ = kT/C` at any B, so the field sets the pace
and not the size, the level's point, with a slider instead of a cut.

## Files

The level variants and placement sets behind the measurements above (each a level file for
`generator scan`/`check`, or a list of placements), by finding:

1. `c3_b0.json`, `c3_b1.json`, `c3_b3.json`, `c3_b10.json`: B's lumped capacitance 0, 1, 3, 10.
2. `s1_k15.json`, `s2_k15.json`, `s3_k15.json`, `s4_k15.json`, `s1_k40.json`, `s2_k40.json`,
   `s3_k40.json`, `s4_k40.json`: one kick of 15 or 40 at four seeds; `q10_s1.json`,
   `q10_s2.json`, `q20_s1.json`, `q20_s2.json`, `q20_s3.json`: the square-wave kicker at ±10
   and ±20, the folded goals.
3. `long_w8_c1.json`: the run to t = 2010 that `acf_long.py` reads.
4. `g0.json`, `g_L2W4.json`, `g_L2W8m2.json`, `g_L4W8m2.json`: strip shapes at density 2;
   `g_cpa12.json`: half the carriers per area; `far_n2.json` against `far_n4.json`: density 2
   against 4; `near_n4.json` against `far_n4.json`: the kicker two cells nearer;
   `far_n4_c0.json`, `far_n4_c3.json`: capacitors 0 and 3; `w8_c0.json`, `w8_c1.json`,
   `w8_c3.json`: density 4, W 8, capacitors 0, 1, 3.
5. `cut_w8.json` with `cuts_w8.json`, and `x7_n4_c1.json` with `cuts_x7.json`: the cut depths
   (`cut6.json`: cut 6 alone); `c6_s21.json`, `c6_s31.json`, `c6_s41.json`: cut 6 at three seeds.
6. `cand1.json` with `cand1_ref.json` (its reference) and `cand1_cuts.json` (its cut depths at
   both resolutions).

Parallel branches: `p4.json` with `p4_cuts.json`. The field scan (DEC-45: the ratio 0.545, 0.509,
0.572, 0.476, 0.535 and the decay 1.09–5.02 at B = 0, 4, 8, 12, 16): `mr_b0.json`,
`mr_b4.json`, `mr_b8.json`, `mr_b12.json`, `mr_b16.json`.
