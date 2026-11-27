"""Relaxation (AC arc prototype): does a kicked floating contact ring, or only creep back?

A strip `length` along x and `width` across, grounded at its left contact; its right contact
floating with the player's capacitor (DEC-44) to ground. A kicker plate 2 above the floating
contact steps from 0 to `kick` at t = 1 (and stays): the step pushes the contact's potential,
which then relaxes as the strip carries the induced charge to ground. Lumped picture: the
strip a resistance R = l/(sigma w) in series with its carriers' inertia L = l m/(n q^2 w)
(R = L/tau), the contact a capacitance C: it rings at 1/sqrt(LC) when tau/sqrt(LC) > 1/2,
else creeps with RC. Writes target/scratch/rx_<tag>.json and rx_<tag>_pl.json (one placement
per capacitance); trace the contact (electrode 2) with `tube-scan --trace 2`.

    python prototypes/relaxation/proto.py tag length width density thermal(0/1) kick t_max C1,C2,...
"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from designs import common as L  # noqa: E402

tag = sys.argv[1]
length, width = int(sys.argv[2]), int(sys.argv[3])
density = float(sys.argv[4])
thermal = sys.argv[5] == "1"
kick, t_max = float(sys.argv[6]), float(sys.argv[7])
caps = [float(c) for c in sys.argv[8].split(",")]
x0 = 12 - length // 2
x1 = x0 + length
yc = 10
y0, y1 = yc - width // 2, yc - width // 2 + width
mat = dict(L.METAL, density=density, carriers_per_area=50.0 * 2.0 / density)
step = 0.035 * (2.0 / density) ** 0.5  # omega_p dt as the levels' metal's
lvl = L.level(
    "Relaxation (prototype)", "scratch",
    grid=(24, 20), c=None, t_max=t_max,
    electrodes=[L.contact(x0 - 1, yc, width), L.contact(x1 + 1, yc, width),
                L.plate(x1 + 1, y1 + 2, 2.0, thickness=1.0)],
    capacitances=L.capacitor_slider(0.01, 10.0, *caps),
    tube=L.tube(0, None, 0, 0, 0, 0, step=step,
                # Electrode 0 has no circuit: grounded (a circuit without a resistance would
                # float it, and the whole strip with it).
                circuits=[L.tube_circuit(1, L.dc(0.0), tunable_capacitance=True),
                          L.tube_circuit(2, {"kind": "pulse", "low": 0.0, "high": kick,
                                             "delay": 1.0, "rise": 0.05, "width": 1e6,
                                             "fall": 0.05, "period": 0.0},
                                         resistance=0.0)],
                potentials=[L.potential_goal(1, "decay", 0.0, 1e3, 0.5, t_max),
                            L.potential_goal(1, "swing", 0.0, 1e3, 0.5, t_max)],
                metals=[L.metal((x0, y0), (x1, y1), [0, 1], seed=11, thermal_contacts=thermal,
                                **mat)]),
    reference=[L.capacitor(x1 + 1, yc, caps[0])])
out = os.path.join(ROOT, "target", "scratch")
os.makedirs(out, exist_ok=True)
json.dump(lvl, open(os.path.join(out, f"rx_{tag}.json"), "w"), indent=1)
json.dump([[L.capacitor(x1 + 1, yc, c)] for c in caps],
          open(os.path.join(out, f"rx_{tag}_pl.json"), "w"))
sigma = density * 0.5  # n q^2 tau / m, tau = mean free path / thermal speed = 0.5
r, ind = length / (sigma * width), length / (density * width)
print(f"rx_{tag}.json: strip {length} x {width}, density {density}, thermal {thermal}, step "
      f"{step:.4f}; lumped R {r:.3f}, L {ind:.3f}; ring if C < {1.0 / ind:.2f} (C + own); "
      f"caps {caps}")
