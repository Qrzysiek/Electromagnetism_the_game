"""The thermal-noise level's prototype with parallel strips (2026-11-26): a partial cut's neck
has a resistance that changes from one realization to the next (cut 6 of 8: decays 2.57 and
1.92 at seeds 11 and 21, `runs3.out`), so the player's cuts go fully through branches
instead. Strip A (the reference) with its floating contact; B: `branches` strips side by side,
each grounded at its left end, their right-end contacts strapped into one floating node
(`linked`), which takes the player's capacitor (DEC-44); a kicker beside the middle branch's
contact as a square wave, both goals folded at its period (DEC-42). Thermal-wall contacts.

    python proto4.py NAME [--branches N] [--width W] [--length L] [--cpa N] [--density D]
                          [--step DT] [--kick V] [--square P] [--start T] [--end T]
                          [--socket LO HI] [--ratio LO HI] [--decay LO HI] [--seed S]

Writes NAME.json beside this script; placements: `cuts4.py`.
"""
import argparse
import copy
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = HERE
while not os.path.isdir(os.path.join(ROOT, "levels")):
    ROOT = os.path.dirname(ROOT)

X0 = 4  # the strips' left ends


def layout(branches=3, width=4, length=4):
    """Each strip's lower edge: A, then the branches, gaps of 3 then 2."""
    ys = [2]
    y = 2 + width + 3
    for _ in range(branches):
        ys.append(y)
        y += width + 2
    return ys, y + 1  # the board's height


def build(branches=3, width=4, length=4, cpa=12.5, density=4.0, step=0.028, kick=40.0,
          square=16.0, start=60.0, end=420.0, socket=(0.1, 10.0), ratio=(0.4, 0.7),
          decay=(2.0, 3.0), seed=1, mfp=1.0, thermal_speed=2.0):
    with open(os.path.join(ROOT, "levels", "112_hall_probe.json"), encoding="utf-8") as f:
        base = json.load(f)
    lvl = copy.deepcopy(base)
    lvl["name"] = "noise prototype 4"
    ys, ny = layout(branches, width, length)
    x1 = X0 + length
    nx = x1 + 6
    lvl["grid"] = {"nx": nx, "ny": ny, "nz": 0, "subdivision": 1}
    box = {"thickness": 2.0, "height": 4.0, "angle_deg": 90.0, "bias": {"kind": "grounded"}}
    electrodes, metals = [], []
    for k, y0 in enumerate(ys):
        ym = y0 + width // 2
        name = "A" if k == 0 else f"B{k}"
        electrodes += [
            dict(box, center=[X0 - 1, ym, 0], length=width, label=f"strip {name}'s grounded end"),
            dict(box, center=[x1 + 1, ym, 0], length=width, label=f"contact {name} (floating)"),
        ]
        m = dict(base["tube"]["metals"][0], corners=[[X0, y0, 0], [x1, y0 + width, 0]],
                 contacts=[2 * k, 2 * k + 1], seed=seed + k, carriers_per_area=cpa,
                 mean_free_path=mfp, thermal_speed=thermal_speed, density=density,
                 label=f"strip {name}", thermal_contacts=True)
        metals.append(m)
    # The kicker beside the middle branch's contact (a vertical bar 1 thick, 1.5 away).
    mid = 1 + (branches - 1) // 2  # the middle branch's index among the strips
    kicker = len(electrodes)
    electrodes.append(dict(box, center=[x1 + 4, ys[mid] + width // 2, 0], length=float(width),
                           thickness=1.0, label="kicker"))
    lvl["electrodes"] = electrodes
    lvl["reference_solution"] = []
    lvl["limits"] = {"max_charges": 0, "magnitudes": [], "allow_positive": True,
                     "allow_negative": True, "max_magnets": 0, "magnet_strengths": [],
                     "max_cuts": 2, "capacitances": list(socket)}
    t = lvl["tube"]
    t["solenoid"] = None
    t["step"] = step
    t["metals"] = metals
    b_contacts = [2 * k + 1 for k in range(1, branches + 1)]
    t["circuits"] = [
        {"electrode": 1, "source": {"kind": "dc", "value": 0.0}},
        {"electrode": b_contacts[0], "source": {"kind": "dc", "value": 0.0},
         "linked": b_contacts[1:], "tunable_capacitance": True},
        {"electrode": kicker, "resistance": 0.0,
         "source": {"kind": "pulse", "low": -kick, "high": kick, "delay": 0.0, "rise": 0.1,
                    "width": square / 2 - 0.1, "fall": 0.1, "period": square}},
    ]
    t["goals"] = []
    t["potential_goals"] = [
        {"electrode": b_contacts[0], "reference": 1, "measure": "spread_ratio",
         "min": ratio[0], "max": ratio[1], "start": start, "end": end, "period": square},
        {"electrode": b_contacts[0], "measure": "decay", "min": decay[0], "max": decay[1],
         "start": start, "end": end, "period": square},
    ]
    return lvl


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--branches", type=int, default=3)
    ap.add_argument("--width", type=int, default=4)
    ap.add_argument("--length", type=int, default=4)
    ap.add_argument("--cpa", type=float, default=12.5)
    ap.add_argument("--density", type=float, default=4.0)
    ap.add_argument("--step", type=float, default=0.028)
    ap.add_argument("--kick", type=float, default=40.0)
    ap.add_argument("--square", type=float, default=16.0)
    ap.add_argument("--start", type=float, default=60.0)
    ap.add_argument("--end", type=float, default=420.0)
    ap.add_argument("--socket", type=float, nargs=2, default=(0.1, 10.0))
    ap.add_argument("--ratio", type=float, nargs=2, default=(0.4, 0.7))
    ap.add_argument("--decay", type=float, nargs=2, default=(2.0, 3.0))
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    lvl = build(a.branches, a.width, a.length, a.cpa, a.density, a.step, a.kick, a.square,
                a.start, a.end, a.socket, a.ratio, a.decay, a.seed)
    path = os.path.join(HERE, a.name + ".json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(lvl, f, indent=1, ensure_ascii=False)
    print(path)
