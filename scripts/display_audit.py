"""The display audit's sweep (DEC-58, docs/TOOLS.md): the particle levels' field views
(`radiation.rs`: waves, particle field, total; B_z, |E| and the energy flow, the parts a
beam's quasi-static interaction leaves out and the radiation alone) drawn by the game on the
GPU, read back from its window and compared pixel by pixel with the CPU's f64 field
(`EM_AUDIT`, `crates/game/src/audit.rs`), in 8-bit steps of what shows; and their potential
and magnetic maps (`potential.wgsl`), the raw f32 values the shader colours read back from
its textures and compared at every pixel shown, in units of what shows (a contour or the
turning line a pixel off, a speckle, a quarter of a colour step: `potential::shows_at`).

    python scripts/display_audit.py run [--only PATTERN] [--jobs N] [--time T] [--pixels N]
        (every uncovered pixel of each view; `--pixels N` only about N of them)
        builds the release game if needed, runs one capture per (level, view) through
        `runner.py` (job `display-audit`: a rerun after a change runs again only the items
        whose game or level changed), then prints the report below
    python scripts/display_audit.py report [--all]
        the reports in target/display_audit/: per view the pixels over the allowed range by
        kind (the colour; drawn where the CPU draws nothing; undrawn where it draws) and the
        worst excess; `--all` lists the views without any too; the totals, with the pixels
        within the range only through a null of |E| or of the flow inside them

Each capture takes 2 to 9 s (an electrode level's total view about 20: the comparison sums
its panels at every pixel on the CPU); the whole sweep (~650 views) about 18 min at 4 at a
time.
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


def views(level: dict[str, Any]) -> list[tuple[str, dict[str, str]]]:
    """The field views a level offers (`main.rs` `map_available`, `radiation.rs`): each a
    name and the capture's environment. None for a tube level or one without shots."""
    if level.get("tube") or not level.get("shots"):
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


def items(only: str | None, time: float, pixels: int) -> list[runner.Item]:
    os.makedirs(OUT, exist_ok=True)
    out = []
    for path in sorted(glob.glob(os.path.join(ROOT, "levels", "[0-9]*.json"))):
        slug = os.path.splitext(os.path.basename(path))[0]
        for name, env in views(load(path)):
            ident = f"{slug}.{name}"
            if only and only not in ident:
                continue
            report = os.path.join(OUT, f"{ident}.json")
            env = dict(env, EM_CAPTURE=os.path.join(OUT, f"{ident}.png"), EM_AUDIT=report,
                       EM_LEVEL_FILE=path, EM_PLACE="reference", EM_WAIT="1",
                       EM_TIME=str(time), EM_AUDIT_PIXELS=str(pixels))
            out.append(runner.Item(id=ident, cmd=[GAME], inputs=[path], estimate=3.0,
                                   env=env))
    return out


def record(key: str, value: str) -> None:
    """A measured value the documents quote (DEC-22, `scripts/measured.py`)."""
    d = os.path.join(ROOT, "target", "measured")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, key), "w", encoding="utf-8") as f:
        f.write(value)


def summarize(show_all: bool) -> int:
    """Prints the reports and records the sweep's totals for the documents: of the field
    views the views, the pixels checked, the views and pixels over the range, the pixels
    within it only through a null inside them, the largest 99th percentile of the colours'
    difference where both draw; of the maps the maps, the pixels checked, the maps and
    pixels that show, the worst of what shows. Returns how many views and maps have pixels
    over."""
    rows = []
    checked = over = nulls = 0
    q99 = 0.0
    maps = []
    map_checked = map_over = 0
    map_worst = 0.0
    for path in sorted(glob.glob(os.path.join(OUT, "*.json"))):
        ident = os.path.basename(path)[:-5]
        try:
            r = load(path)
        except (OSError, json.JSONDecodeError) as e:
            rows.append((float("inf"), ident, f"unreadable: {e}"))
            continue
        if "error" in r:
            rows.append((float("inf"), ident, r["error"]))
            continue
        if r.get("kind") == "map":
            map_checked += r["checked"]
            map_over += r["over"]
            map_worst = max(map_worst, r["worst"])
            what = (r.get("worst_pixel") or {}).get("what", "")
            q = r["shows_quantiles"]
            line = (f"{r['over']:6d} of {r['checked']:6d} show, worst {r['worst']:.3f} of what "
                    f"shows ({what}); 99 % {q['99']:.3f}")
            maps.append((r["worst"] if r["over"] else 0.0, r["worst"], ident, line))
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
    print(f"{len(bad)} of {len(rows)} views have pixels over the range ({over} of {checked} "
          f"pixels); {nulls} within it only through a null inside them; the colours' 99th "
          f"percentile at most {q99:.2f} steps")
    maps.sort(key=lambda x: (-x[0], -x[1], x[2]))
    map_bad = [m for m in maps if m[0] > 0]
    for _, _, ident, line in maps if show_all else map_bad:
        print(f"{ident:60s} {line}")
    print(f"{len(map_bad)} of {len(maps)} maps have pixels that show ({map_over} of "
          f"{map_checked}); the worst {map_worst:.3f} of what shows")
    for key, value in (("display_audit_maps", str(len(maps))),
                       ("display_audit_map_bad", str(len(map_bad))),
                       ("display_audit_map_pixels", str(map_checked)),
                       ("display_audit_map_over", str(map_over)),
                       ("display_audit_map_worst", f"{map_worst:.2f}")):
        record(key, value)
    for key, value in (("display_audit_views", str(len(rows))), ("display_audit_bad", str(len(bad))),
                       ("display_audit_pixels", str(checked)), ("display_audit_over", str(over)),
                       ("display_audit_nulls", str(nulls)),
                       ("display_audit_q99", f"{q99:.2f}")):
        record(key, value)
    return len(bad) + len(map_bad)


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
    a = ap.parse_args()
    if a.cmd == "report":
        summarize(a.all)
        return 0
    subprocess.run(["cargo", "build", "--release", "-p", "game"], cwd=ROOT, check=True)
    its = items(a.only, a.time, a.pixels)
    print(f"{len(its)} views, about {len(its) * 6.5 / a.jobs / 60:.0f} min at {a.jobs} at a time")
    runner.Runner("display-audit", its, jobs=a.jobs, job_inputs=[GAME], min_timeout=60.0).run()
    summarize(False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
