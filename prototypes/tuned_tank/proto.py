"""Tuned tank (AC arc prototype): Ringing tank's parallel tank (a coil L from the player's
supply to the strip's left contact, a capacitor C from it to ground, the strip's right contact
grounded) driven by a sine, A sin(w t), the supply setting A and w (DEC-30). Goals measured
over t = start..end: the tank node's swing (half its peak-to-peak), its mean, and the strip's
heat. Writes target/scratch/tt_<tag>.json and tt_<tag>_pl.json (one placement per (A, w)).

    python prototypes/tuned_tank/proto.py tag L C start end t_max A1,A2,... w1,w2,...
then
    cargo run --release -p generator -- tube-scan target/scratch/tt_<tag>.json \
        target/scratch/tt_<tag>_pl.json [--refine 2]
"""
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from designs import common as L  # noqa: E402
tag = sys.argv[1]
ind, cap, start, end, t_max = (float(a) for a in sys.argv[2:7])
amps = [float(a) for a in sys.argv[7].split(",")]
omegas = [float(w) for w in sys.argv[8].split(",")]
w0 = 1.0 / math.sqrt(ind * cap)
lvl = L.level(
    "Tuned tank (prototype)", "scratch",
    grid=(24, 20), c=None, t_max=t_max,
    electrodes=[L.contact(3, 10, 4, tunable=True), L.contact(21, 10, 4)],
    supplies=L.slider(50.0, amps[0]),
    supply_omegas=L.omega_slider(0.05, 2.0, *omegas),
    tube=L.tube(0, None, 0, 0, 0, 0, step=L.METAL_STEP,
                circuits=[L.tube_circuit(0, L.sine(1.0, 0.05), resistance=0.0,
                                         inductance=ind, capacitance=cap)],
                potentials=[L.potential_goal(0, "swing", 0.0, 1e3, start, end),
                            L.potential_goal(0, "mean", -1e3, 1e3, start, end)],
                heat_goals=[L.heat_goal(0, 0.0, 1e6, start, end)],
                metals=[L.metal((4, 8), (20, 12), [0, 1], seed=11, **L.METAL)]),
    reference=[L.supply(3, 10, amps[0], omegas[0])])
out = os.path.join(ROOT, "target", "scratch")
os.makedirs(out, exist_ok=True)
json.dump(lvl, open(os.path.join(out, f"tt_{tag}.json"), "w"), indent=1)
json.dump([[L.supply(3, 10, a, w)] for a in amps for w in omegas],
          open(os.path.join(out, f"tt_{tag}_pl.json"), "w"))
print(f"tt_{tag}.json: L {ind}, C {cap}, ideal w0 {w0:.4f} (period {2 * math.pi / w0:.1f}), "
      f"window {start}-{end}, t_max {t_max}; A {amps}; w {omegas}")
