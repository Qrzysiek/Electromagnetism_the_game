"""The thermal-noise level's prototype with a capacitor as the player's control (the owner,
2026-11-26: a lumped capacitance on the floating contact, a log slider). As `proto2.py
--thermal` (two strips grounded at their left ends, a floating contact at each right end, A
the reference, B the player's with a kicker above its contact; thermal-wall contacts, DEC-43),
with each contact's lumped capacitance to ground set on its own (`--cap-a`, `--cap-b`), each
strip's size, the metal's mean free path and the step free, and the board sized to fit.

    python proto3.py NAME [--cap-a C] [--cap-b C] [--length L] [--width W] [--length-a L]
                          [--width-a W] [--kick V] [--at T] [--end T] [--start T] [--cpa N]
                          [--mfp L] [--step DT] [--seed S] [--square P]

Writes NAME.json beside this script; run it with `generator tube-scan NAME.json
placements.json [--refine 2] [--trace 4]` (electrode 4, 1-based, is B's contact).
"""
import argparse
import copy
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = HERE  # the checkout: the nearest folder up holding `levels/`
while not os.path.isdir(os.path.join(ROOT, "levels")):
    ROOT = os.path.dirname(ROOT)


def build(cap_a=0.0, cap_b=0.0, length=4, width=4, length_a=None, width_a=None, kick=40.0,
          at=400.0, end=420.0, start=10.0, cpa=25.0, mfp=1.0, step=None, seed=1,
          ratio=(0.5, 0.7), decay=(2.0, 3.0), square=None, density=None, kick_gap=0.5,
          socket=None, bz=0.0):
    with open(os.path.join(ROOT, "levels", "112_hall_probe.json"), encoding="utf-8") as f:
        base = json.load(f)
    lvl = copy.deepcopy(base)
    lvl["name"] = "noise prototype 3"
    la = length if length_a is None else length_a
    wa = width if width_a is None else width_a
    x0 = 4  # the strips' left ends (their grounded contacts 2 thick to the left)
    ya = 2
    yb = ya + wa + 3  # B's lower edge: a gap of 3 between the strips
    nx = x0 + max(la, length) + 2 + 4
    ny = yb + width + 4 + int(kick_gap - 0.5 + 0.999)  # room for the kicker above B's contact
    lvl["grid"] = {"nx": nx, "ny": ny, "nz": 0, "subdivision": 1}
    box = {"thickness": 2.0, "height": 4.0, "angle_deg": 90.0, "bias": {"kind": "grounded"}}
    electrodes, metals = [], []
    for k, (y0, ln, w) in enumerate(((ya, la, wa), (yb, length, width))):
        x1 = x0 + ln
        ym = y0 + w // 2  # a node: the widths are even
        name = "AB"[k]
        electrodes += [
            dict(box, center=[x0 - 1, ym, 0], length=w, label=f"strip {name}'s grounded end"),
            dict(box, center=[x1 + 1, ym, 0], length=w, label=f"contact {name} (floating)"),
        ]
        metal = dict(base["tube"]["metals"][0], corners=[[x0, y0, 0], [x1, y0 + w, 0]],
                     contacts=[2 * k, 2 * k + 1], seed=seed + k, carriers_per_area=cpa,
                     mean_free_path=mfp, label=f"strip {name}", thermal_contacts=True)
        if density is not None:
            metal["density"] = density
        metals.append(metal)
    # The kicker above B's contact, `kick_gap` from the strip's top edge (1 thick).
    electrodes.append(dict(box, center=[x0 + length + 1, yb + width + round(kick_gap + 0.5), 0],
                           length=2.0, thickness=1.0, angle_deg=0.0, label="kicker"))
    lvl["electrodes"] = electrodes
    lvl["reference_solution"] = []
    lvl["limits"] = {"max_charges": 0, "magnitudes": [], "allow_positive": True,
                     "allow_negative": True, "max_magnets": 0, "magnet_strengths": [],
                     "max_cuts": 1}
    t = lvl["tube"]
    t["solenoid"] = None
    t["b_z"] = bz  # a uniform field along z (the player's solenoid, fixed here)
    if step is not None:
        t["step"] = step
    t["metals"] = metals
    if square is None:
        kicker = {"kind": "pulse", "low": 0.0, "high": kick, "delay": at, "rise": 0.2,
                  "width": 100000.0, "fall": 0.0}
    else:
        # A square wave +-kick of period `square` from t = 0, both goals folded at it over
        # start..end (DEC-42).
        kicker = {"kind": "pulse", "low": -kick, "high": kick, "delay": 0.0, "rise": 0.1,
                  "width": square / 2 - 0.1, "fall": 0.1, "period": square}
    t["circuits"] = [
        {"electrode": 1, "source": {"kind": "dc", "value": 0.0}, "capacitance": cap_a},
        {"electrode": 3, "source": {"kind": "dc", "value": 0.0}, "capacitance": cap_b},
        {"electrode": 4, "resistance": 0.0, "source": kicker},
    ]
    if socket is not None:
        # B's contact takes the player's capacitor (DEC-44) on a log slider over `socket`.
        t["circuits"][1]["tunable_capacitance"] = True
        lvl["limits"]["capacitances"] = list(socket)
    t["goals"] = []
    if square is None:
        t["potential_goals"] = [
            {"electrode": 3, "reference": 1, "measure": "spread_ratio", "min": ratio[0],
             "max": ratio[1], "start": start, "end": at},
            {"electrode": 3, "measure": "decay", "min": decay[0], "max": decay[1], "start": at,
             "end": end},
        ]
    else:
        t["potential_goals"] = [
            {"electrode": 3, "reference": 1, "measure": "spread_ratio", "min": ratio[0],
             "max": ratio[1], "start": start, "end": end, "period": square},
            {"electrode": 3, "measure": "decay", "min": decay[0], "max": decay[1],
             "start": start, "end": end, "period": square},
        ]
    return lvl


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--cap-a", type=float, default=0.0)
    ap.add_argument("--cap-b", type=float, default=0.0)
    ap.add_argument("--length", type=int, default=4)
    ap.add_argument("--width", type=int, default=4)
    ap.add_argument("--length-a", type=int)
    ap.add_argument("--width-a", type=int)
    ap.add_argument("--kick", type=float, default=40.0)
    ap.add_argument("--at", type=float, default=400.0)
    ap.add_argument("--end", type=float, default=420.0)
    ap.add_argument("--start", type=float, default=10.0)
    ap.add_argument("--cpa", type=float, default=25.0)
    ap.add_argument("--mfp", type=float, default=1.0)
    ap.add_argument("--step", type=float)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--density", type=float)
    ap.add_argument("--kick-gap", type=float, default=0.5)
    ap.add_argument("--socket", type=float, nargs=2, help="B takes the player's capacitor "
                    "on a log slider over these")
    ap.add_argument("--bz", type=float, default=0.0, help="a uniform field along z")
    ap.add_argument("--ratio", type=float, nargs=2, default=(0.5, 0.7))
    ap.add_argument("--decay", type=float, nargs=2, default=(2.0, 3.0))
    ap.add_argument("--square", type=float, help="a square-wave kicker of this period, +-kick; "
                    "both goals folded at it over --start..--end")
    a = ap.parse_args()
    lvl = build(a.cap_a, a.cap_b, a.length, a.width, a.length_a, a.width_a, a.kick, a.at, a.end,
                a.start, a.cpa, a.mfp, a.step, a.seed, square=a.square, density=a.density,
                kick_gap=a.kick_gap, socket=a.socket, ratio=a.ratio, decay=a.decay,
                bz=a.bz)
    path = os.path.join(HERE, a.name + ".json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(lvl, f, indent=1, ensure_ascii=False)
    print(path)
