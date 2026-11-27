"""Runs `proto3.py` variants through `generator tube-scan` and appends one line per run to
`runs3.out`: its name, arguments, refine, the spread ratio, the decay, the pace and the wall
time. A run already in `runs3.out` (same name and refine) is skipped.

    python scan3.py [--refine N] [--placements FILE] NAME:"--cap-b 1 --width 8" ...
"""
import argparse
import json
import os
import re
import shlex
import subprocess
import sys
import time

import proto3

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "runs3.out")
EXE = os.path.join(proto3.ROOT, "target", "release", "generator.exe")


def done():
    seen = set()
    if os.path.exists(OUT):
        with open(OUT, encoding="utf-8") as f:
            for line in f:
                p = line.split("\t")
                if len(p) > 2:
                    seen.add((p[0], p[2].split("#")[0]))
    return seen


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refine", default="1")
    ap.add_argument("--placements", default=os.path.join(HERE, "empty.json"))
    ap.add_argument("runs", nargs="+")
    a = ap.parse_args()
    a.placements = os.path.abspath(a.placements)
    seen = done()
    for spec in a.runs:
        name, _, args = spec.partition(":")
        tag = f"r{a.refine}" + ("" if a.placements.endswith("empty.json")
                                else ":" + os.path.basename(a.placements))
        if (name, tag) in seen:
            continue
        subprocess.run([sys.executable, "-B", os.path.join(HERE, "proto3.py"), name,
                        *shlex.split(args)], check=True, capture_output=True)
        t0 = time.time()
        r = subprocess.run([EXE, "tube-scan", os.path.join(HERE, name + ".json"), a.placements,
                            "--refine", a.refine], capture_output=True, text=True,
                           cwd=proto3.ROOT)
        wall = time.time() - t0
        for line in r.stdout.splitlines():
            m = re.match(r"(\d+): .*potential \[(.*?)\] pace \[(.*?)\]", line)
            if not m:
                if re.match(r"\d+: ", line):
                    print(name, line, flush=True)  # a refused placement
                continue
            nums = re.findall(r"Some\(([-0-9.e]+)\)|None", m.group(2) + "," + m.group(3))
            vals = [float(x) if x else None for x in nums]
            row = [name, args, tag + f"#{m.group(1)}", *[f"{v:.4f}" if v is not None else "-"
                                                        for v in vals], f"{wall:.1f}s"]
            with open(OUT, "a", encoding="utf-8") as f:
                f.write("\t".join(row) + "\n")
            print("\t".join(row), flush=True)
        if r.returncode != 0:
            print(name, "failed:", r.stderr[-2000:], flush=True)


if __name__ == "__main__":
    main()
