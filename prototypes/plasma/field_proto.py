"""Plasma resonance on the uniform AC field (DEC-52; the level's design scan). An isolated
square plate of a dense metal with a long free path (U4's resonant metal: density 8, thermal
speed 2, mean free path 4; omega_p = 10), the board's uniform field E0 sin(w t) along x from
the player's supply on its terminal (the level sets E0, the frequency slider w). The plate's
carriers slosh; near its plasma resonance (omega_p reduced by the square's shape, spread by
its corners over a band of modes: U4) it absorbs the most, (w/2)|Im chi| E0^2 per unit
length: its heat over the window, the goal. Writes target/scratch/pr_<tag>.json and
pr_<tag>_pl.json (one placement per (E0, w)).

    py -3.14 prototypes/plasma/field_proto.py tag start end t_max E0s w1,w2,... [per_area] [gap]

`gap`: the cells between the plate and the board's envelope (default 4: the board 24 x 22).
"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from designs import common as L  # noqa: E402
from designs.components import cold_electrode  # noqa: E402

tag = sys.argv[1]
start, end, t_max = (float(a) for a in sys.argv[2:5])
amps = [float(a) for a in sys.argv[5].split(",")]
omegas = [float(w) for w in sys.argv[6].split(",")]
per_area = float(sys.argv[7]) if len(sys.argv) > 7 else 25.0
gap = int(sys.argv[8]) if len(sys.argv) > 8 else 4
nx, ny = 16 + 2 * gap, 16 + 2 * gap - 2
DENSE = dict(density=8.0, thermal_speed=2.0, mean_free_path=4.0, core_radius=0.00125,
             carriers_per_area=per_area)
terminal = (nx - 1, ny - 1)
lvl = L.level(
    "Plasma resonance (prototype)", "scratch",
    grid=(nx, ny), c=None, t_max=t_max,
    electrodes=[cold_electrode(1, 1)],
    uniform_fields=L.slider(1.0, amps[0]),
    supply_omegas=L.omega_slider(0.5, 30.0, *omegas),
    tube=L.tube(0, None, 0, 0, 0, 0, saturation=0.0, step=0.019,
                uniform_field=L.uniform_field(L.sine(0.0, 1.0), terminal=terminal),
                heat_goals=[L.heat_goal(0, 0.0, 1e9, start, end)],
                metals=[L.metal((gap, gap - 1), (gap + 16, gap + 15), [], seed=11, **DENSE)]),
    reference=[L.supply(terminal[0], terminal[1], amps[0], omegas[0])])
out = os.path.join(ROOT, "target", "scratch")
os.makedirs(out, exist_ok=True)
json.dump(lvl, open(os.path.join(out, f"pr_{tag}.json"), "w", newline="\n"), indent=1)
placements = [[L.supply(terminal[0], terminal[1], a, w)] for a in amps for w in omegas]
json.dump(placements, open(os.path.join(out, f"pr_{tag}_pl.json"), "w", newline="\n"))
print(f"target/scratch/pr_{tag}.json: {len(placements)} placements; window {start}-{end}, "
      f"t_max {t_max}; E0 {amps}; w {omegas}")
