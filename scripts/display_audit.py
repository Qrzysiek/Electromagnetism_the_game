"""The display audit's sweep (DEC-58, docs/TOOLS.md): the particle levels' field views
(`radiation.rs`: waves, particle field, total; B_z, |E| and the energy flow, the parts a
beam's quasi-static interaction leaves out and the radiation alone) drawn by the game on the
GPU, read back from its window and compared pixel by pixel with the CPU's f64 field
(`EM_AUDIT`, `crates/game/src/audit.rs`), in 8-bit steps of what shows; and the maps
(`potential.wgsl`: a particle level's potential and magnetic maps, every map of a tube
level), the raw f32 values the shader colours read back from its textures and compared at
every pixel shown, in units of what shows (a contour or the turning line a pixel off, a
speckle, a quarter of a colour step: `potential::shows_at`). A tube level's maps are checked
at a third, two thirds and the whole of its verification window's end (`EM_TIME=verify`, its
run at its fullest; `EM_TIMES`), in one capture.

    python scripts/display_audit.py run [--only PATTERN] [--jobs N] [--time T] [--pixels N]
        (every uncovered pixel of each view; `--pixels N` only about N of them)
        builds the release game if needed, runs one capture per (level, view) through
        `runner.py` (job `display-audit`: a rerun after a change runs again only the items
        whose game or level changed), then prints the report below
    python scripts/display_audit.py report [--all] [--time T]
        the reports in target/display_audit/ (each must come from its capture's last run
        with the current game: else listed as an error): per view the pixels over the allowed range by
        kind (the colour; drawn where the CPU draws nothing; undrawn where it draws) and the
        worst excess; `--all` lists the views without any too; the totals, with the pixels
        within the range only through a null of |E| or of the flow inside them

A particle level's capture takes 2 to 9 s (an electrode level's total view about 20: the
comparison sums its panels at every pixel on the CPU), a tube level's maps or meter at its
three times 3 to 4 min (up to 10); the whole sweep (907 captures) 1 h 35 min at 4 at a time
(docs/TOOLS.md).
Every report has a picture beside it (`<id>.json.png`: the pixels over the range marked).
"""
import argparse
import glob
import json
import os
import subprocess
import sys
from typing import Any

import runner

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "target", "display_audit")
GAME = os.path.join(ROOT, "target", "release", "game.exe" if sys.platform == "win32" else "game")


def load(path: str) -> dict[str, Any]:
    with open(path, encoding="utf-8") as f:
        level: dict[str, Any] = json.load(f)
    return level


# The meter's time constant in the sweep (its steps half of it: a restart and three steps).
METER_TAU = 2.0

# The times a tube level's maps are audited at, fractions of its verification window's end
# (`EM_TIMES`): at its end alone the sweep missed a speckle at other times (Self-inductance's
# potential map, 11 pixels over at t = 17.98 of 20: the GPU's atan; DEC-58's history).
TUBE_TIMES = ("0.333", "0.667", "1")


def tube_maps(level: dict[str, Any]) -> list[str]:
    """A tube level's maps (`main.rs` `map_available`), by their capture names."""
    maps = ["potential", "electric", "magnetic", "energy"]
    if level["tube"].get("metals"):
        maps += ["current", "heat"]
    return maps


def views(level: dict[str, Any]) -> list[tuple[str, dict[str, str]]]:
    """The field views a level offers (`main.rs` `map_available`, `radiation.rs`): each a
    name and the capture's environment. A tube level's maps (the potential, electric,
    magnetic and energy-flow maps; with metals, the current and heat maps) at three times of
    its run, a third, two thirds and the whole of its verification window's end, all in one
    capture (`EM_MAPS`, `EM_TIMES`: its preview run once, each map's report
    `<level>.<map>@<time>-map.json`), and its meter's averages of the potential and electric
    maps in another (`EM_TAU`: the audit steps the meter through four pictures to each time;
    `<level>.<map>@<time>-meter.json`); none for a level without shots."""
    tube = level.get("tube")
    if tube:
        times = ",".join(TUBE_TIMES)
        return [("tube-maps", {"EM_MAPS": ",".join(tube_maps(level)), "EM_TIMES": times,
                               "EM_TIME": "verify"}),
                ("tube-meter", {"EM_MAPS": "potential,electric", "EM_TAU": str(METER_TAU),
                                "EM_TIMES": times, "EM_TIME": "verify"})]
    if not level.get("shots"):
        return []
    c = level.get("physics", {}).get("c")
    finite = isinstance(c, (int, float)) and c > 0
    shots = level["shots"]
    waves = finite and (level.get("physics", {}).get("rf_omega", 0) != 0 or any(
        w.get("omega", 0) != 0 for d in level.get("disturbances", []) for w in d.get("waves", [])))
    particle = any(s["particle"].get("charge", 0) != 0 or s["particle"].get("moment", 0) != 0
                   for s in shots)
    beams = (any(s.get("beam") for s in shots) or bool(level.get("free_particles"))
             or level.get("limits", {}).get("max_free", 0) > 0)
    quantities = ["B", "E"] + (["S"] if finite else [])
    out: list[tuple[str, dict[str, str]]] = [("potential-map", {"EM_MAP": "potential"}),
                                             ("magnetic-map", {"EM_MAP": "magnetic"})]
    maps = ["total"] + (["particle"] if particle else []) + (["waves"] if waves else [])
    for m in maps:
        for q in quantities:
            out.append((f"{m}-{q}", {"EM_MAP": m, "EM_QUANTITY": q}))
    if finite and particle:
        out.append(("particle-B-radiation", {"EM_MAP": "particle", "EM_QUANTITY": "B",
                                             "EM_RAD_ONLY": "1"}))
    if finite and beams:
        out.append(("particle-B-neglected", {"EM_MAP": "particle", "EM_QUANTITY": "B",
                                             "EM_NEGLECTED": "1"}))
        out.append(("total-E-neglected", {"EM_MAP": "total", "EM_QUANTITY": "E",
                                          "EM_NEGLECTED": "1"}))
    return out


def environment(view: dict[str, str], time: float, pixels: int, level: str, report: str,
                capture: str) -> dict[str, str]:
    """A capture's environment: the view's own settings (a tube level's time, `EM_TIME`, over
    the sweep's `time`), the level's file and its reference placement, the report and the
    picture's paths, the pixels checked (0: every one)."""
    return dict({"EM_TIME": str(time)}, **view, EM_CAPTURE=capture, EM_AUDIT=report,
                EM_LEVEL_FILE=level, EM_PLACE="reference", EM_WAIT="1",
                EM_AUDIT_PIXELS=str(pixels))


def reports(env: dict[str, str]) -> list[str]:
    """The reports a capture writes (`EM_AUDIT`, one per map of `EM_MAPS` at each time of
    `EM_TIMES`), by name."""
    path = env["EM_AUDIT"]
    maps = env["EM_MAPS"].split(",") if "EM_MAPS" in env else [""]
    times = env["EM_TIMES"].split(",") if "EM_TIMES" in env else [""]
    names = [path.replace("{map}", m).replace("{time}", t) for t in times for m in maps]
    return [os.path.basename(n)[:-5] for n in names]


def missing(its: list[runner.Item]) -> list[tuple[str, str]]:
    """The reports of `its` not written by the capture's last run with the current game
    (the runner's ledger: its fingerprint, the game's and the level's hashes): each with why
    (not run with this game; its run not passed; no report, or one older than its run). A
    capture whose window closed (a display that powered off removed its monitors) exits
    without a report, as if it had passed (four tube levels, 2026-12-01)."""
    import datetime

    ledger = runner.read_ledger("display-audit")
    cache: dict[str, Any] = {}
    out = []
    for it in its:
        names = reports(it.env or {})
        e = ledger.get(it.id)
        if not e or e["fingerprint"] != runner.fingerprint(it, [GAME], cache):
            out += [(n, "not run with this game") for n in names]
            continue
        if e["status"] != runner.OK:
            out += [(n, f"its capture {e['status']}") for n in names]
            continue
        start = datetime.datetime.fromisoformat(e["when"]).timestamp() - e["seconds"] - 2.0
        for n in names:
            path = os.path.join(OUT, f"{n}.json")
            if not os.path.exists(path) or os.path.getmtime(path) < start:
                out.append((n, "no report from its capture's last run"))
    return out


def keep_display_on() -> None:
    """While this process runs, Windows keeps the display on (`SetThreadExecutionState`): a
    display that powered off removed its monitors, Bevy closed the captures' windows and
    they exited without a report, as if they had passed (four tube levels, 2026-12-01)."""
    if sys.platform != "win32":
        return
    import ctypes

    es_continuous, es_system, es_display = 0x80000000, 0x00000001, 0x00000002
    ctypes.windll.kernel32.SetThreadExecutionState(es_continuous | es_system | es_display)  # type: ignore[attr-defined]


def items(only: str | None, time: float, pixels: int) -> list[runner.Item]:
    os.makedirs(OUT, exist_ok=True)
    out = []
    for path in sorted(glob.glob(os.path.join(ROOT, "levels", "[0-9]*.json"))):
        slug = os.path.splitext(os.path.basename(path))[0]
        for name, env in views(load(path)):
            ident = f"{slug}.{name}"
            if only and only not in ident:
                continue
            # A tube level's maps in one capture, a report each (`{map}`) at each time
            # (`{time}`).
            suffix = "meter" if name == "tube-meter" else "map"
            stem = (f"{slug}.{{map}}@{{time}}-{suffix}" if "EM_TIMES" in env else
                    f"{slug}.{{map}}-{suffix}" if "EM_MAPS" in env else ident)
            report = os.path.join(OUT, f"{stem}.json")
            env = environment(env, time, pixels, path, report, os.path.join(OUT, f"{stem}.png"))
            # A tube level's capture runs its preview to the display's end first (up to
            # ~50 s), then each map at each time (the electromagnetic ones after the field's
            # run to the time shown, the comparison's direct sums up to ~10 s): four at a time
            # up to 220 s for six maps at one time; the runner's limit is six times this.
            estimate = 60.0 + 25.0 * len(reports(env)) if "EM_MAPS" in env else 3.0
            out.append(runner.Item(id=ident, cmd=[GAME], inputs=[path], estimate=estimate,
                                   env=env))
    return out


def is_tube(ident: str) -> bool:
    """Whether a report's level (its name's first part, `levels/<slug>.json`) is a tube
    level's."""
    path = os.path.join(ROOT, "levels", ident.split(".")[0] + ".json")
    try:
        return bool(load(path).get("tube"))
    except (OSError, json.JSONDecodeError):
        return False


def record(key: str, value: str) -> None:
    """A measured value the documents quote (DEC-22, `scripts/measured.py`)."""
    d = os.path.join(ROOT, "target", "measured")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, key), "w", encoding="utf-8") as f:
        f.write(value)


def summarize(show_all: bool, its: list[runner.Item] | None = None) -> int:
    """Prints the reports and records the sweep's totals for the documents: of the field
    views the views, the pixels checked, the views and pixels over the range, the pixels
    within it only through a null inside them, the largest 99th percentile of the colours'
    difference where both draw; of the particle levels' maps, the tube levels' and the tube
    levels' meters apart (`display_audit_map_*`, `display_audit_tube_map_*`,
    `display_audit_meter_map_*`) the maps, the pixels checked, the
    maps and pixels that show, the worst of what shows. Each report of `its` must come from
    its capture's last run with the current game (`missing`: listed as an error, not
    passed, and left out of the totals); a report the sweep no longer plans (another name,
    a tube map's from before its times) is left out. Returns how many views and maps have
    pixels over or no current report."""
    rows = []
    stale = set()
    planned = {n for it in items(None, 2.0, 0) for n in reports(it.env or {})}
    leftover = 0
    for ident, why in missing(its or []):
        rows.append((float("inf"), ident, why))
        stale.add(ident)
    checked = over = nulls = 0
    q99 = 0.0
    # Per world: its maps' rows, the pixels checked and showing, the worst.
    groups: dict[str, dict[str, Any]] = {
        w: {"maps": [], "checked": 0, "over": 0, "worst": 0.0}
        for w in ("particle", "tube", "meter")}
    for path in sorted(glob.glob(os.path.join(OUT, "*.json"))):
        ident = os.path.basename(path)[:-5]
        if ident in stale:
            continue
        if ident not in planned:
            leftover += 1
            continue
        try:
            r = load(path)
        except (OSError, json.JSONDecodeError) as e:
            rows.append((float("inf"), ident, f"unreadable: {e}"))
            continue
        if "error" in r:
            rows.append((float("inf"), ident, r["error"]))
            continue
        if r.get("kind") == "map":
            g = groups["meter" if ident.endswith("-meter") else
                       "tube" if is_tube(ident) else "particle"]
            g["checked"] += r["checked"]
            g["over"] += r["over"]
            g["worst"] = max(g["worst"], r["worst"])
            what = (r.get("worst_pixel") or {}).get("what", "")
            q = r["shows_quantiles"]
            line = (f"{r['over']:6d} of {r['checked']:6d} show, worst {r['worst']:.3f} of what "
                    f"shows ({what}); 99 % {q['99']:.3f}")
            g["maps"].append((r["worst"] if r["over"] else 0.0, r["worst"], ident, line))
            continue
        kinds = {k: r[k]["count"] for k in ("colour", "drawn_in_mask", "masked_in_field")}
        q = r["diff_quantiles"]
        checked += r["checked"]
        over += r["over"]
        nulls += r.get("within_by_a_null", 0)
        q99 = max(q99, q["99"])
        line = (f"{r['over']:5d} of {r['checked']:5d} over (colour {kinds['colour']}, drawn in "
                f"a mask {kinds['drawn_in_mask']}, undrawn {kinds['masked_in_field']}), worst "
                f"{r['worst']:.1f}; the colours' 99 % {q['99']:.2f}, bias "
                f"{max(abs(b) for b in r['bias']):.2f}")
        rows.append((r["worst"], ident, line))
    rows.sort(key=lambda x: (-x[0], x[1]))
    bad = [row for row in rows if row[0] > 0]
    for worst, ident, line in rows if show_all else bad:
        print(f"{ident:60s} {line}")
    if leftover:
        print(f"{leftover} reports in {OUT} the sweep no longer plans: left out")
    print(f"{len(bad)} of {len(rows)} views have pixels over the range ({over} of {checked} "
          f"pixels); {nulls} within it only through a null inside them; the colours' 99th "
          f"percentile at most {q99:.2f} steps")
    map_bad_total = 0
    for world, g in groups.items():
        maps = sorted(g["maps"], key=lambda x: (-x[0], -x[1], x[2]))
        map_bad = [m for m in maps if m[0] > 0]
        map_bad_total += len(map_bad)
        for _, _, ident, line in maps if show_all else map_bad:
            print(f"{ident:60s} {line}")
        what = "tube levels' meters" if world == "meter" else f"{world} levels' maps"
        print(f"{len(map_bad)} of {len(maps)} {what} have pixels that show "
              f"({g['over']} of {g['checked']}); the worst {g['worst']:.3f} of what shows")
        if not maps:
            continue
        if stale:
            continue
        prefix = {"tube": "display_audit_tube_map", "meter": "display_audit_meter_map",
                  "particle": "display_audit_map"}[world]
        for key, value in ((f"{prefix}s", str(len(maps))),
                           (f"{prefix}_bad", str(len(map_bad))),
                           (f"{prefix}_pixels", str(g["checked"])),
                           (f"{prefix}_over", str(g["over"])),
                           (f"{prefix}_worst", f"{g['worst']:.2f}")):
            record(key, value)
    if stale:
        # The documents' numbers only from current reports (a report from an older game
        # counted as an error had put 1019 views "over" into them).
        print(f"{len(stale)} reports not from the current game: the documents' numbers kept")
        return len(bad) + map_bad_total
    for key, value in (("display_audit_views", str(len(rows))), ("display_audit_bad", str(len(bad))),
                       ("display_audit_pixels", str(checked)), ("display_audit_over", str(over)),
                       ("display_audit_nulls", str(nulls)),
                       ("display_audit_q99", f"{q99:.2f}")):
        record(key, value)
    return len(bad) + map_bad_total


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--only")
    r.add_argument("--jobs", type=int, default=4)
    r.add_argument("--time", type=float, default=2.0)
    # 0: every uncovered pixel (a sample of 20 000, ~3 % of a view, met one of the 86 pixels
    # a field's null put over the range: DEC-58's history, 2026-11-30).
    r.add_argument("--pixels", type=int, default=0)
    p = sub.add_parser("report")
    p.add_argument("--all", action="store_true")
    # The sweep's time (the reports are judged by the captures it ran).
    p.add_argument("--time", type=float, default=2.0)
    a = ap.parse_args()
    if a.cmd == "report":
        summarize(a.all, items(None, a.time, 0))
        return 0
    subprocess.run(["cargo", "build", "--release", "-p", "game"], cwd=ROOT, check=True)
    keep_display_on()
    its = items(a.only, a.time, a.pixels)
    # A capture that passed without its reports runs again.
    lost = {n for n, why in missing(its) if why.startswith("no report")}
    redo = [it.id for it in its if lost & set(reports(it.env or {}))]
    if redo:
        print(f"{len(redo)} captures passed without their reports: they run again")
        runner.forget("display-audit", redo, "passed without its reports")
    # Each capture's own estimate (a tube level's runs its preview and then each map at each
    # time; the flat 6.5 s a view gave 25 min for a sweep of 1 h 45 min).
    print(f"{len(its)} views, about {sum(it.estimate or 0.0 for it in its) / a.jobs / 60:.0f} min at "
          f"{a.jobs} at a time")
    # A capture's limit six times its last time (four, a tube level's electromagnetic map
    # waited past it while three meters' captures shared the machine: Wheatstone bridge).
    runner.Runner("display-audit", its, jobs=a.jobs, job_inputs=[GAME], min_timeout=60.0,
                  timeout_factor=6.0).run()
    return 1 if summarize(False, its) else 0


if __name__ == "__main__":
    sys.exit(main())
