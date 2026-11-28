"""Pairwise element check: every kind of element next to every other, run by the game.

    python scripts/pairs.py            # generate the cases, run them through the physics worker
    python scripts/pairs.py --gui      # also open each case in the game (capture mode)
    python scripts/pairs.py --only sphere_grounded   # cases with this element only

Every element the level format or the player can place (fixed charges, magnets, antennas,
metal spheres of each bias, clouds, electrodes fixed, tunable and driven, dielectric boxes and spheres, ferrites,
coils steady, ramped, driven, tunable (with a player's supply) and polygonal (also
driven), free particles at rest and thrown, gates, the launch, the
detector, a beam, a tube level's cathode and anode (also with the player's solenoid on,
and with circuits: an AC anode and an RC cathode node with goals on its potential; and
with the player's frequencies: a tunable AC anode and a swinging solenoid on frequency
sliders, also one whose supply sets only the frequency),
player charges, magnets, antennas, plates and free charges, stray fields
and waves) is put next to every other at several separations, from far to overlapping,
in a Newtonian world and in a relativistic one with radiation reaction. A pair the game
refuses (a player element on an occupied node, metal overlapping metal, a particle
starting on a wire: `Level::setup_issues`) is fine; one that it accepts must not crash
or produce non-finite numbers. Cases without a verdict within the time limit are listed
as slow.

The physics layer is the game's own worker (`crates/game/src/worker.rs`, test
`pairwise_cases`, run in release); the GUI layer (`--gui`) opens each case with
`EM_LEVEL_FILE` and `EM_PLACE` in capture mode and also catches crashes of the render
thread and rows that overflow the side panel. Cases go to `target/pairs/`, the report to
`target/pairs/report.json`; the exit code is 1 if any case failed.
"""

import argparse
import copy
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TARGET = os.environ.get("CARGO_TARGET_DIR") or os.path.join(ROOT, "target")
OUT = os.path.join(ROOT, "target", "pairs")

# The first element sits at A, the second at A + (d, 0) for each d (cells): overlapping,
# touching, near and far.
A = (14, 10)
SEPARATIONS = [1, 2, 4]
WORLDS = {
    "newton": {"c": None},
    "rel": {"c": 20.0, "radiation_reaction": True},
}


def node(p):
    return [p[0], p[1], 0]


def base_level(world):
    physics = {
        "c": world["c"],
        "charge_radius": 0.3,
        "magnet_radius": 0.3,
        "wire_radius": 0.1,
        "antenna_radius": 0.3,
        "t_max": 60.0,
        "tolerances": {"preview": 1e-10, "verify": 1e-12},
    }
    if world.get("radiation_reaction"):
        physics["radiation_reaction"] = True
    return {
        "format_version": 2,
        "engine_version": "0.1.0",
        "name": "Pair",
        "description": "",
        "grid": {"nx": 30, "ny": 20, "nz": 0, "subdivision": 1},
        "physics": physics,
        "shots": [{
            "particle": {"charge": 1.0, "mass": 1.0, "radius": 0.0},
            "launch": {"node": [1, 4, 0], "direction": [1.0, 0.0, 0.0], "kinetic_energy": 0.5},
            "detector": {"min": [27, 2, 0], "max": [29, 6, 0]},
        }],
        "elements": [],
        "coils": [],
        # Only what the pair's player elements need (`player` adds it): allowing free
        # charges alone makes every flight a beam flight.
        "limits": {
            "max_charges": 0, "magnitudes": [], "allow_positive": True,
            "allow_negative": True, "max_magnets": 0, "magnet_strengths": [],
            "supply_voltages": [-1.0, 1.0],
        },
        "reference_solution": [],
    }


def toward(p, q):
    """Angle (degrees) from p to q; 0 if they coincide."""
    dx, dy = q[0] - p[0], q[1] - p[1]
    return 0.0 if dx == 0 and dy == 0 else math.degrees(math.atan2(dy, dx)) % 360.0


def velocity(p, q, speed):
    a = math.radians(toward(p, q))
    return [speed * math.cos(a), speed * math.sin(a)]


def coil_drive(world, kappa):
    # A DC source through R: kappa(t) -> V / (R c^2) (PHYSICS.md 2.10). c = inf: the
    # circuit is ill-posed; the game must say so, not crash.
    c = world["c"] or 1e4
    return {"source": {"kind": "dc", "value": kappa * c * c}, "resistance": 1.0}


def electrode(p, **kw):
    e = {"center": node(p), "length": 3.0, "thickness": 0.4, "height": 3.0,
         "angle_deg": 90.0, "bias": {"kind": "potential", "value": 1.0}}
    e.update(kw)
    return e


# Each element: (level, placement, its node, the other element's node, world) -> None.
def add(key, item):
    return lambda lv, pl, p, o, w: lv.setdefault(key, []).append(copy.deepcopy(item(p, o, w)))


PLAYER_LIMITS = {
    "charge": {"max_charges": 4, "magnitudes": [0.5, 1.0]},
    "magnet": {"max_magnets": 2, "magnet_strengths": [1.0, 2.0]},
    "antenna": {"max_antennas": 2, "antenna_amplitudes": [0.5, 1.0], "antenna_omegas": [1.0]},
    "plate": {"max_plates": 2, "plate_voltages": [-1.0, 1.0]},
    "free": {"max_free": 2, "free_charges": [-1.0, 1.0], "free_speeds": [0.0, 1.0]},
    "cut": {"max_cuts": 2},
}


def player(item):
    def f(lv, pl, p, o, w):
        e = item(p, o, w)
        lv["limits"].update(PLAYER_LIMITS[e["kind"]])
        pl.append(e)
    return f


def set_launch(beam):
    def f(lv, pl, p, o, w):
        if not lv["shots"]:
            return  # a tube level (no shots)
        lv["shots"][0]["launch"]["node"] = node(p)
        if beam:
            lv["shots"][0]["beam"] = {"count": 8, "energy_spread": 0.01, "angle_spread_deg": 2.0,
                                      "width": 0.2, "length": 0.2, "distribution": "gaussian",
                                      "transmission": 0.5, "seed": 0}
            lv["physics"]["beam_interaction"] = True
    return f


def set_detector(lv, pl, p, o, w):
    if not lv["shots"]:
        return  # a tube level (no shots)
    lv["shots"][0]["detector"] = {"min": [p[0], p[1] - 1, 0], "max": [p[0] + 1, p[1] + 1, 0]}


def make_tube_solenoid(lv, pl, p, o, w):
    """A tube level (`make_tube`) with the player's solenoid switched on (B = 1 along z:
    the electrons' cycloids are a few cells high, near Hull's cutoff of this gap)."""
    make_tube(lv, pl, p, o, w)
    lv["tube"]["solenoid"] = [30, 20, 0]
    lv["limits"]["solenoid_fields"] = [-2.0, 2.0]
    pl.append({"node": [30, 20, 0], "kind": "supply", "value": 1.0})


def make_tube_circuit(lv, pl, p, o, w):
    """A tube level (`make_tube`) whose anode follows an AC source, with a grid wire linked
    to it, and whose cathode is a circuit node (R and C to ground), with goals on the
    cathode's potential (its mean and its oscillation's amplitude): the circuit machinery of
    PHYSICS.md 2.11."""
    make_tube(lv, pl, p, o, w)
    k = lv["tube"]["cathode"]
    # A grid wire between them, linked to the anode's ideal source (a triode's wires).
    lv["electrodes"].append(electrode((p[0] - 3, p[1] + 2), length=0.6, thickness=0.5))
    lv["tube"]["circuits"] = [
        {"electrode": k + 1, "source": {"kind": "sine", "amplitude": 1.0, "omega": 0.5},
         "resistance": 0.0, "linked": [k + 2]},
        {"electrode": k, "source": {"kind": "dc", "value": 0.0}, "resistance": 10.0,
         "capacitance": 1.0},
    ]
    lv["tube"]["potential_goals"] = [
        {"electrode": k, "measure": "mean", "min": -10.0, "max": 10.0, "start": 5.0,
         "end": 10.0},
        {"electrode": k, "measure": "amplitude", "omega": 0.5, "min": 0.0, "max": 10.0,
         "start": 5.0, "end": 10.0},
    ]


def make_tube_tuned(lv, pl, p, o, w):
    """A tube level (`make_tube`) whose frequencies the player sets (`limits.supply_omegas`,
    a supply's frequency slider): the anode tunable on an ideal sine, its supply setting the
    amplitude and the frequency, and the solenoid swinging, its supply setting B₀ and its
    frequency."""
    make_tube(lv, pl, p, o, w)
    k = lv["tube"]["cathode"]
    anode = lv["electrodes"][k + 1]
    anode["tunable"] = True
    lv["tube"]["circuits"] = [
        {"electrode": k + 1, "source": {"kind": "sine", "amplitude": 0.0, "omega": 0.5},
         "resistance": 0.0}]
    lv["tube"]["solenoid"] = [30, 20, 0]
    lv["tube"]["solenoid_drive"] = {"kind": "sine", "amplitude": 1.0, "omega": 0.5}
    lv["limits"].update({"supply_voltages": [-1.0, 1.0], "solenoid_fields": [-2.0, 2.0],
                         "supply_omegas": [0.1, 2.0]})
    pl.append({"node": anode["center"], "kind": "supply", "value": 0.8, "omega": 1.3})
    pl.append({"node": [30, 20, 0], "kind": "supply", "value": 0.5, "omega": 0.3})


def make_tube_uniform(lv, pl, p, o, w):
    """A tube level (`make_tube`) in a uniform electric field (DEC-52): a sine at 45 degrees
    over the board, which the electrodes answer and the particles feel. Its amplitude, 0.02
    (about 0.6 across the board), is of the tube's own volt: at 0.5 (15 across) it pulled the
    cathode's electrons out a thousandfold, and a case beside a tunable electrode took 22 s
    alone, past the time limit when the cases share the machine."""
    make_tube(lv, pl, p, o, w)
    lv["tube"]["uniform_field"] = {"source": {"kind": "sine", "amplitude": 0.02, "omega": 0.7},
                                   "angle_deg": 45.0}


def make_tube_uniform_supply(lv, pl, p, o, w):
    """A uniform field the player powers (its terminal in the board's corner): the source a
    sine at rest, the supply setting its amplitude and frequency (`limits.uniform_fields`,
    `supply_omegas`), as `make_tube_uniform`'s field. Over the tube an earlier element made
    (it comes after every other tube in `ELEMENTS`: the metals', the circuits', the
    solenoid's boards get the field), else over `make_tube`'s."""
    if "tube" not in lv:
        make_tube(lv, pl, p, o, w)
    lv["tube"]["uniform_field"] = {"source": {"kind": "sine", "amplitude": 0.0, "omega": 0.7},
                                   "angle_deg": 45.0, "terminal": [0, 0, 0]}
    omegas = lv["limits"].get("supply_omegas") or [0.1, 2.0]
    lv["limits"].update({"uniform_fields": [-0.04, 0.04],
                         "supply_omegas": [min(omegas + [0.1]), max(omegas + [2.0])]})
    pl.append({"node": [0, 0, 0], "kind": "supply", "value": 0.02, "omega": 0.9})


def make_tube_frequency_only(lv, pl, p, o, w):
    """A tube level (`make_tube`) whose player's solenoid swings at its own amplitude, its
    supply setting only the frequency (`Level::frequency_only`: the level lists frequencies
    but no fields; the self-inductance introduction's control)."""
    make_tube(lv, pl, p, o, w)
    lv["tube"]["solenoid"] = [30, 20, 0]
    lv["tube"]["solenoid_drive"] = {"kind": "sine", "amplitude": 1.0, "omega": 0.5}
    lv["limits"].update({"supply_omegas": [0.1, 2.0]})
    lv["limits"].pop("solenoid_fields", None)
    pl.append({"node": [30, 20, 0], "kind": "supply", "value": 0.0, "omega": 0.3})


def make_tube_tank(lv, pl, p, o, w):
    """A tube level (`make_tube`) whose anode is an LC tank biased by its supply (a DC
    source through R and a coil, C to ground: a cavity) with a third electrode strapped to
    it (one node: a magnetron's vanes), and a second electrode joined to it by a coil (a
    tank between two electrodes), the tank's load radiating (an output): the inductors,
    straps and outputs of PHYSICS.md 2.11."""
    make_tube(lv, pl, p, o, w)
    k = lv["tube"]["cathode"]
    lv["electrodes"].append(electrode((p[0] - 3, p[1] + 2), length=0.6, thickness=0.5))
    lv["electrodes"].append(electrode((p[0] - 3, p[1] - 2), length=0.6, thickness=0.5))
    lv["tube"]["circuits"] = [
        {"electrode": k + 1, "source": {"kind": "dc", "value": 1.0}, "resistance": 1.0,
         "capacitance": 1.0, "inductance": 2.0, "linked": [k + 3]},
        {"electrode": k + 2, "source": {"kind": "dc", "value": 0.0}, "resistance": 0.5,
         "inductance": 1.0, "return_to": k + 1},
    ]
    lv["tube"]["potential_goals"] = [
        {"electrode": k + 1, "measure": "amplitude", "omega": 0.5, "min": 0.0, "max": 10.0,
         "start": 5.0, "end": 10.0},
    ]
    # The tank's load radiates (a magnetron's output; display only).
    lv["tube"]["output"] = {"circuit": 0, "c": 50.0}


def make_tube(lv, pl, p, o, w):
    """Makes the case a tube level (PHYSICS.md 2.11): no shots; a grounded cathode six
    cells left of p emitting toward +x and an anode at p (1 V) collecting the goal's
    current, so that the other element lands on, beside or near the anode. Everything
    that breaks z-invariance must be refused (`tube_issues`)."""
    lv["shots"] = []
    es = lv.setdefault("electrodes", [])
    k = len(es)
    es.append(electrode((p[0] - 6, p[1]), length=8.0, thickness=1.0, bias={"kind": "grounded"}))
    es.append(electrode(p, length=8.0, thickness=1.0))
    lv["tube"] = {"cathode": k, "charge_per_mass": -1.0, "emit_toward_deg": 0.0,
                  "goal": {"electrode": k + 1, "min": 0.0, "max": 1.0, "start": 5.0,
                           "end": 10.0}}


def make_tube_metal(lv, pl, p, o, w):
    """A tube level whose current flows through a metal (PHYSICS.md 2.11, the Drude
    metal): a 4 x 4 conductor ending two cells left of p between two contacts (boxes along
    its sides), the right one at 1 V collecting the goal's net current, so that the other
    element lands beside, on or inside it. A metal must refuse electrodes, metals and
    charges inside it (`metal_issues`)."""
    lv["shots"] = []
    es = lv.setdefault("electrodes", [])
    k = len(es)
    es.append(electrode((p[0] - 7, p[1]), length=4.0, thickness=2.0, bias={"kind": "grounded"}))
    es.append(electrode((p[0] - 1, p[1]), length=4.0, thickness=2.0))
    lv["tube"] = {"cathode": k, "charge_per_mass": -1.0, "step": 0.05,
                  "goals": [{"electrode": k + 1, "min": 0.0, "max": 1.0, "start": 2.0,
                             "end": 4.0, "carriers": "net"}],
                  "metals": [{"corners": [node((p[0] - 6, p[1] - 2)), node((p[0] - 2, p[1] + 2))],
                              "contacts": [k, k + 1], "density": 1.0, "charge_per_mass": -1.0,
                              "thermal_speed": 1.0, "mean_free_path": 0.5,
                              "core_radius": 0.005, "carriers_per_area": 20.0, "seed": 1}]}


def make_tube_noise(lv, pl, p, o, w):
    """A thermal-noise tube level (DRUDE.md Phase 2 item 1; DEC-42, DEC-43): the metal of
    `make_tube_metal` with thermal-wall contacts, its right contact floating (a circuit node
    of capacitance 1) and a third contact along its top floating too (0.5), the reference of
    a spread-ratio goal, with a decay goal on the right contact, so that the other element
    lands beside, on or inside it."""
    make_tube_metal(lv, pl, p, o, w)
    t = lv["tube"]
    k = t["cathode"]
    lv["electrodes"].append(electrode((p[0] - 4, p[1] + 3), length=2.0, thickness=2.0,
                                      angle_deg=0.0))
    metal = t["metals"][0]
    metal["thermal_contacts"] = True
    metal["contacts"].append(k + 2)
    t["circuits"] = [
        {"electrode": k + 1, "source": {"kind": "dc", "value": 0.0}, "capacitance": 1.0},
        {"electrode": k + 2, "source": {"kind": "dc", "value": 0.0}, "capacitance": 0.5},
    ]
    t["goals"] = []
    t["potential_goals"] = [
        {"electrode": k + 1, "reference": k + 2, "measure": "spread_ratio", "min": 0.0,
         "max": 10.0, "start": 1.0, "end": 4.0},
        {"electrode": k + 1, "measure": "decay", "min": 0.0, "max": 10.0, "start": 1.0,
         "end": 4.0},
    ]


def make_tube_capacitor(lv, pl, p, o, w):
    """`make_tube_noise` with the player's capacitor (DEC-44) on its right contact (a log
    slider over [0.2, 5], placed at 1.3) and both goals folded at a period of 1.5 (DEC-42),
    so that the other element lands beside, on or inside the contact that takes it."""
    make_tube_noise(lv, pl, p, o, w)
    t = lv["tube"]
    k = t["cathode"]
    t["circuits"][0]["tunable_capacitance"] = True
    lv["limits"]["capacitances"] = [0.2, 5.0]
    for g in t["potential_goals"]:
        g["period"] = 1.5
    pl.append({"node": lv["electrodes"][k + 1]["center"], "kind": "capacitor", "value": 1.3})


def make_tube_ring(lv, pl, p, o, w):
    """A tube level with a ring (PHYSICS.md 2.11, the Drude metal's rings: `hole`): an
    isolated 6 x 6 conductor about p with a 2 x 2 hole (walls 2) in the solenoid's swinging
    field, its eddy currents circulating round the hole, heated as its goal measures; a small
    floating cathode that emits nothing (an isolated metal needs every electrode floating),
    so that the other element lands in the hole, on the wall or beside it. A metal must
    refuse what lies inside it, its hole included, and accept another metal wholly in the
    hole (`metal_issues`)."""
    lv["shots"] = []
    es = lv.setdefault("electrodes", [])
    k = len(es)
    es.append(electrode((p[0] - 6, p[1] - 5), length=0.5, thickness=0.5,
                        bias={"kind": "charge", "value": 0.0}))
    lv["tube"] = {"cathode": k, "charge_per_mass": -1.0, "step": 0.05, "saturation": 0.0,
                  "b_z": 0.5, "solenoid_drive": {"kind": "sine", "amplitude": 1.0, "omega": 0.5},
                  "heat_goals": [{"metal": 0, "min": 0.0, "max": 1.0, "start": 2.0, "end": 4.0}],
                  "metals": [{"corners": [node((p[0] - 3, p[1] - 3)), node((p[0] + 3, p[1] + 3))],
                              "hole": [node((p[0] - 1, p[1] - 1)), node((p[0] + 1, p[1] + 1))],
                              "contacts": [], "density": 1.0, "charge_per_mass": -1.0,
                              "thermal_speed": 1.0, "mean_free_path": 0.5,
                              "core_radius": 0.005, "carriers_per_area": 20.0, "seed": 1}]}


def make_tube_corbino(lv, pl, p, o, w):
    """A Corbino disc (PHYSICS.md 2.11, contacts in a ring's hole; DRUDE.md Phase 2 item 3): a
    6 x 6 conductor about p with a 2 x 2 hole (walls 2), its inner contact a box filling the
    hole at 1 V collecting the goal's net current (its lead drawn across the ring), a grounded
    contact along its left side, in a steady field, so that the other element lands in the
    hole (on the contact), on the wall or outside. A metal must refuse what lies inside it
    but its contacts and electrodes wholly in its hole (`metal_issues`)."""
    lv["shots"] = []
    es = lv.setdefault("electrodes", [])
    k = len(es)
    # Along x (`electrode` defaults to 90°): the side contact 2 wide, the hole's 2 x 2.
    es.append(electrode((p[0] - 4, p[1]), length=2.0, thickness=6.0, angle_deg=0.0,
                        bias={"kind": "grounded"}))
    es.append(electrode(p, length=2.0, thickness=2.0, angle_deg=0.0))
    lv["tube"] = {"cathode": k, "charge_per_mass": -1.0, "step": 0.05, "b_z": 0.5,
                  "goals": [{"electrode": k + 1, "min": 0.0, "max": 1.0, "start": 2.0,
                             "end": 4.0, "carriers": "net"}],
                  "metals": [{"corners": [node((p[0] - 3, p[1] - 3)), node((p[0] + 3, p[1] + 3))],
                              "hole": [node((p[0] - 1, p[1] - 1)), node((p[0] + 1, p[1] + 1))],
                              "contacts": [k, k + 1], "density": 1.0, "charge_per_mass": -1.0,
                              "thermal_speed": 1.0, "mean_free_path": 0.5,
                              "core_radius": 0.005, "carriers_per_area": 20.0, "seed": 1}]}


def make_player_cut(lv, pl, p, o, w):
    """The player's insulating cut (PHYSICS.md 2.11): from edge to edge across the middle of
    the level's first metal if it has one, so that the cut metal's physics runs beside the
    other element (a ring's: across its lower wall, opening the turn); else at p, where it
    must be refused."""
    lv["limits"].update(PLAYER_LIMITS["cut"])
    metals = (lv.get("tube") or {}).get("metals") or []
    if metals:
        # From edge to edge across its middle (a ring's: up to its hole).
        (x0, y0, _), (x1, y1, _) = metals[0]["corners"]
        hole = metals[0].get("hole")
        top = min(hole[0][1], hole[1][1]) if hole else y1
        at, length = ((x0 + x1) // 2, y0), top - y0
    else:
        at, length = p, 2.0
    pl.append({"node": node(at), "kind": "cut", "value": float(length), "angle_deg": 90.0})


def make_tube_coax(lv, pl, p, o, w):
    """A coaxial tube level: a rod cathode (diameter 2) at p inside a ring anode
    (mid-diameter 7, wall 1, at 1 V) collecting the goal's current, so that the other
    element lands inside the ring, on its wall or outside it: rods and rings (PHYSICS.md
    2.11)."""
    lv["shots"] = []
    es = lv.setdefault("electrodes", [])
    k = len(es)
    es.append(electrode(p, length=2.0, thickness=2.0, shape="rod", bias={"kind": "grounded"}))
    es.append(electrode(p, length=7.0, thickness=1.0, shape="ring"))
    lv["tube"] = {"cathode": k, "charge_per_mass": -1.0,
                  "goals": [{"electrode": k + 1, "min": 0.0, "max": 1.0, "start": 5.0,
                             "end": 10.0}]}


ELEMENTS = {
    "charge": add("elements", lambda p, o, w: {"node": node(p), "kind": "charge", "value": 1.0}),
    "magnet": add("elements", lambda p, o, w: {"node": node(p), "kind": "magnet", "value": 2.0}),
    "antenna": add("elements", lambda p, o, w: {"node": node(p), "kind": "antenna", "value": 1.0,
                                                "angle_deg": 90.0, "omega": 1.0}),
    "sphere_grounded": add("conductors", lambda p, o, w: {
        "center": node(p), "radius": 1.5, "bias": {"kind": "grounded"}}),
    "sphere_charged": add("conductors", lambda p, o, w: {
        "center": node(p), "radius": 1.5, "bias": {"kind": "charge", "value": 1.0}}),
    "sphere_potential": add("conductors", lambda p, o, w: {
        "center": node(p), "radius": 1.5, "bias": {"kind": "potential", "value": 1.0}}),
    "cloud": add("clouds", lambda p, o, w: {"center": node(p), "radius": 2.0, "charge": -2.0}),
    "electrode": add("electrodes", lambda p, o, w: electrode(p)),
    # A ring (tube levels only: the 3D levels must refuse it).
    "electrode_ring": add("electrodes", lambda p, o, w: electrode(p, length=3.0, thickness=0.4,
                                                                  shape="ring")),
    "electrode_tunable": lambda lv, pl, p, o, w: (
        lv.setdefault("electrodes", []).append(electrode(p, tunable=True)),
        pl.append({"node": node(p), "kind": "supply", "value": -1.0})),
    "electrode_driven": add("electrodes", lambda p, o, w: electrode(
        p, bias={"kind": "grounded"},
        drive={"source": {"kind": "dc", "value": 1.0}, "resistance": 3.0})),
    "dielectric": add("dielectrics", lambda p, o, w: {
        "center": node(p), "length": 3.0, "thickness": 1.0, "height": 3.0, "angle_deg": 90.0,
        "permittivity": 4.0}),
    "dielectric_sphere": add("dielectric_spheres", lambda p, o, w: {
        "center": node(p), "radius": 1.5, "permittivity": 4.0}),
    "ferrite": add("ferrites", lambda p, o, w: {
        "center": node(p), "length": 3.0, "thickness": 1.0, "height": 3.0, "angle_deg": 90.0,
        "permeability": 1000.0}),
    "coil": add("coils", lambda p, o, w: {"shape": "circle", "center": node(p), "radius": 2.5,
                                          "kappa": 0.2}),
    "coil_ramped": add("coils", lambda p, o, w: {"shape": "circle", "center": node(p),
                                                 "radius": 2.5, "kappa": 0.0, "rate": 0.01}),
    "coil_driven": add("coils", lambda p, o, w: {"shape": "circle", "center": node(p),
                                                 "radius": 2.5, "kappa": 0.0,
                                                 "drive": coil_drive(w, 0.2)}),
    "coil_polygon": add("coils", lambda p, o, w: {"shape": "polygon", "kappa": 0.2, "vertices": [
        [p[0] - 2, p[1] - 2, 0], [p[0] + 2, p[1] - 2, 0], [p[0] + 2, p[1] + 2, 0],
        [p[0] - 2, p[1] + 2, 0]]}),
    "coil_tunable": lambda lv, pl, p, o, w: (
        lv.setdefault("coils", []).append({"shape": "circle", "center": node(p), "radius": 3.0,
                                           "kappa": 0.1, "tunable": True}),
        lv["limits"].update({"coil_rates": [-0.02, 0.02]}),
        pl.append({"node": node((p[0] + 3, p[1])), "kind": "supply", "value": 0.013})),
    "coil_polygon_driven": add("coils", lambda p, o, w: {
        "shape": "polygon", "kappa": 0.0, "drive": coil_drive(w, 0.2), "vertices": [
            [p[0] - 2, p[1] - 2, 0], [p[0] + 2, p[1] - 2, 0], [p[0] + 2, p[1] + 2, 0],
            [p[0] - 2, p[1] + 2, 0]]}),
    "free_level": add("free_particles", lambda p, o, w: {
        "particle": {"charge": -1.0, "mass": 1.0, "radius": 0.3}, "node": node(p)}),
    "free_level_thrown": add("free_particles", lambda p, o, w: {
        "particle": {"charge": -1.0, "mass": 1.0, "radius": 0.3}, "node": node(p),
        "velocity": velocity(p, o, 1.0)}),
    "gate": add("gates", lambda p, o, w: {"min": [p[0] - 1, p[1] - 1, 0],
                                          "max": [p[0] + 1, p[1] + 1, 0]}),
    "launch": set_launch(False),
    "beam": set_launch(True),
    "detector": set_detector,
    "tube": make_tube,
    "tube_solenoid": make_tube_solenoid,
    "tube_circuit": make_tube_circuit,
    "tube_tuned": make_tube_tuned,
    "tube_uniform": make_tube_uniform,
    "tube_frequency_only": make_tube_frequency_only,
    "tube_tank": make_tube_tank,
    "tube_coax": make_tube_coax,
    "tube_metal": make_tube_metal,
    "tube_noise": make_tube_noise,
    "tube_capacitor": make_tube_capacitor,
    "tube_ring": make_tube_ring,
    "tube_corbino": make_tube_corbino,
    "tube_uniform_supply": make_tube_uniform_supply,
    "player_charge": player(lambda p, o, w: {"node": node(p), "kind": "charge", "value": -1.0}),
    "player_magnet": player(lambda p, o, w: {"node": node(p), "kind": "magnet", "value": 2.0}),
    "player_antenna": player(lambda p, o, w: {"node": node(p), "kind": "antenna", "value": 1.0,
                                              "angle_deg": 45.0, "omega": 1.0}),
    "player_plate": player(lambda p, o, w: {"node": node(p), "kind": "plate", "value": 1.0,
                                            "angle_deg": 90.0}),
    "player_cut": make_player_cut,
    "player_free": player(lambda p, o, w: {"node": node(p), "kind": "free", "value": 1.0,
                                           "angle_deg": 0.0, "speed": 0.0}),
    "player_free_thrown": player(lambda p, o, w: {"node": node(p), "kind": "free", "value": 1.0,
                                                  "angle_deg": toward(p, o), "speed": 1.0}),
    "stray_field": lambda lv, pl, p, o, w: lv.setdefault("disturbances", []).append(
        {"name": "stray", "e": [0.0, 0.02], "bz": 0.02}),
    "wave": lambda lv, pl, p, o, w: lv.setdefault("disturbances", []).append(
        {"name": "wave", "waves": [{"amplitude": 0.05, "direction_deg": 30.0, "omega": 1.0,
                                    "phase_deg": 0.0}]}),
}
# Elements without a position: one separation is enough.
GLOBAL = {"stray_field", "wave"}


def cases(only, separations=None):
    names = list(ELEMENTS)
    seen = set()
    separations = separations or SEPARATIONS
    for i, a in enumerate(names):
        for b in names[i:]:
            if only and only not in (a, b):
                continue
            for wname, world in WORLDS.items():
                for d in separations:
                    if (a in GLOBAL or b in GLOBAL) and d != separations[-1]:
                        continue
                    pa, pb = A, (A[0] + d, A[1])
                    level, placement = base_level(world), []
                    ELEMENTS[a](level, placement, pa, pb, world)
                    ELEMENTS[b](level, placement, pb, pa, world)
                    name = f"{a}+{b}@{d}-{wname}"
                    level["name"] = name
                    key = hashlib.sha1(json.dumps([level, placement], sort_keys=True)
                                       .replace(name, "").encode()).hexdigest()
                    if key in seen:
                        continue
                    seen.add(key)
                    yield name, level, placement


def write_cases(only, separations=None):
    cases_dir = os.path.join(OUT, "cases")
    shutil.rmtree(cases_dir, ignore_errors=True)
    os.makedirs(cases_dir)
    n = 0
    for name, level, placement in cases(only, separations):
        with open(os.path.join(cases_dir, f"{n:05d}.json"), "w", encoding="utf-8") as f:
            json.dump({"name": name, "level": level, "placement": placement}, f)
        n += 1
    return cases_dir, n


def physics_layer(cases_dir):
    report = os.path.join(OUT, "report.json")
    env = dict(os.environ, EM_PAIRS=cases_dir, EM_PAIRS_REPORT=report)
    cmd = ["cargo", "test", "--release", "-p", "game", "--bin", "game", "pairwise_cases",
           "--", "--ignored", "--nocapture"]
    subprocess.run(cmd, cwd=ROOT, env=env)
    with open(report, encoding="utf-8") as f:
        return json.load(f)


def gui_case(path, game, workdir):
    with open(path, encoding="utf-8") as f:
        case = json.load(f)
    level_file = os.path.join(workdir, os.path.basename(path))
    with open(level_file, "w", encoding="utf-8") as f:
        json.dump(case["level"], f)
    env = dict(os.environ, EM_CAPTURE=os.path.join(workdir, "shot.png"),
               EM_LEVEL_FILE=level_file, EM_PLACE=json.dumps(case["placement"]),
               EM_WAIT="1", EM_FRAME="30")
    try:
        p = subprocess.run([game], env=env, cwd=ROOT, capture_output=True, text=True,
                           timeout=180)
    except subprocess.TimeoutExpired:
        return case["name"], "slow", "no verdict within 180 s"
    lines = p.stderr.splitlines()
    panics = [l for l in lines if "panicked" in l]
    overflow = [l for l in lines if "panel overflow" in l]
    if p.returncode != 0 or panics:
        return case["name"], "crash", (panics or lines[-3:] or [f"exit {p.returncode}"])[0]
    if overflow:
        return case["name"], "overflow", overflow[0]
    return case["name"], "ok", ""


def gui_layer(cases_dir, jobs):
    exe = "game.exe" if os.name == "nt" else "game"
    game = os.path.join(TARGET, "release", exe)
    subprocess.run(["cargo", "build", "--release", "-p", "game"], cwd=ROOT, check=True)
    files = sorted(os.path.join(cases_dir, f) for f in os.listdir(cases_dir))
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        def run(path):
            work = os.path.join(tmp, os.path.basename(path))
            os.makedirs(work)
            return gui_case(path, game, work)
        with ThreadPoolExecutor(jobs) as pool:
            for i, r in enumerate(pool.map(run, files)):
                results.append(r)
                if r[1] != "ok":
                    print(f"[gui {i + 1}/{len(files)}] {r[0]}: {r[1]} {r[2]}", flush=True)
    return [{"name": n, "status": s, "detail": d} for n, s, d in results]


def summarize(title, results):
    # "rejected": the game refuses the setup (fine). "slow": no verdict within the time
    # limit; listed, not a failure (strongly interacting particles in the exact retarded
    # model take minutes; the sandbox's cost meters say so).
    slow = [r for r in results if r["status"] == "slow"]
    bad = [r for r in results if r["status"] not in ("ok", "rejected", "slow")]
    counts = {}
    for r in results:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    print(f"\n{title}: {len(results)} cases, " +
          ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))
    for r in bad + slow:
        print(f"  {r['status']:9} {r['name']}: {r['detail']}")
    return not bad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--gui", action="store_true", help="also run every case in the game")
    ap.add_argument("--only", help="only cases with this element")
    ap.add_argument("--jobs", type=int, default=3, help="parallel games for --gui")
    ap.add_argument("--separations", type=int, nargs="+",
                    help=f"separations in cells (default {SEPARATIONS})")
    args = ap.parse_args()
    if args.only and args.only not in ELEMENTS:
        sys.exit(f"unknown element {args.only}; known: {', '.join(ELEMENTS)}")
    cases_dir, n = write_cases(args.only, args.separations)
    print(f"{n} cases in {cases_dir}")
    ok = summarize("physics worker", physics_layer(cases_dir))
    if args.gui:
        ok &= summarize("game (capture mode)", gui_layer(cases_dir, args.jobs))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
