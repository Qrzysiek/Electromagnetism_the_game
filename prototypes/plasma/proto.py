"""Plasma resonance (AC arc prototype): an isolated metal plate (no contacts) between two
plates, the left one driven by the player's sine A sin(w t), the right one grounded. The
plate's carriers slosh in the drive's field; near the plate's plasma resonance (the bulk
omega_p = sqrt(n q^2 / m) reduced by the plate's shape, the depolarization) they swing
furthest and the plate absorbs the most: its Joule heat over the window. Writes
target/scratch/pl_<tag>.json and pl_<tag>_pl.json (one placement per w).

    python prototypes/plasma/proto.py tag size density mfp A start end t_max w1,w2,...
"""
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from designs import common as L  # noqa: E402

tag = sys.argv[1]
size = int(sys.argv[2])
density, mfp, amp = float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
start, end, t_max = (float(a) for a in sys.argv[6:9])
omegas = [float(w) for w in sys.argv[9].split(",")]
x0, y0 = 12 - size // 2, 10 - size // 2
mat = dict(L.METAL, density=density, mean_free_path=mfp, carriers_per_area=50.0 * 2.0 / density)
wp = math.sqrt(density)  # q/m = -1, n q in charge per area: omega_p^2 = n q^2 / m
step = min(0.035, 0.18 / wp)
lvl = L.level(
    "Plasma resonance (prototype)", "scratch",
    grid=(24, 20), c=None, t_max=t_max,
    electrodes=[L.plate(x0 - 3, 10, size + 4, thickness=1.0, angle_deg=90.0, tunable=True),
                L.plate(x0 + size + 3, 10, size + 4, thickness=1.0, angle_deg=90.0)],
    supplies=L.slider(50.0, amp),
    supply_omegas=L.omega_slider(0.3, 30.0, *omegas),
    tube=L.tube(0, None, 0, 0, 0, 0, saturation=0.0, step=step,
                circuits=[L.tube_circuit(0, L.sine(0.0, 0.3), resistance=0.0)],
                heat_goals=[L.heat_goal(0, 0.0, 1e9, start, end)],
                metals=[L.metal((x0, y0), (x0 + size, y0 + size), [], seed=11, **mat)]),
    reference=[L.supply(x0 - 3, 10, amp, omegas[0])])
out = os.path.join(ROOT, "target", "scratch")
os.makedirs(out, exist_ok=True)
json.dump(lvl, open(os.path.join(out, f"pl_{tag}.json"), "w"), indent=1)
json.dump([[L.supply(x0 - 3, 10, amp, w)] for w in omegas],
          open(os.path.join(out, f"pl_{tag}_pl.json"), "w"))
print(f"pl_{tag}.json: plate {size} x {size}, density {density} (bulk omega_p ~{wp:.2f}, "
      f"omega_p tau {wp * mfp / 2.0:.2f}), step {step:.4f}, A {amp}, window {start}-{end}; w {omegas}")
