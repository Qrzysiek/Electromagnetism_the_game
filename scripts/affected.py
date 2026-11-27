"""The heavy tests a change can affect, and the checks it calls for (DEC-16, DEC-50;
docs/TESTING.md).

    python scripts/affected.py status
        the heavy tests the working tree selects, and why (nothing is run)
    python scripts/affected.py run [--all] [--sample] [--filter TEXT] [--part K/N] [--jobs N]
        runs the selected heavy tests: --all every one; --sample the sample's (one level per
        feature, `crates/level/tests/sample.txt`, as CI runs them), whatever changed;
        --filter those whose name contains TEXT; --part the Kth of N interleaved parts of all
        the tests. N at a time (default 4) on the machine's threads shared among them, the
        longest first; one `[k/N] <test> ok|FAILED (<s> s)` line per run; exit 1 if one failed
    python scripts/affected.py note [--base REV]
        the change note for the commit message: the files changed against REV (default HEAD,
        with the untracked ones), the checks they call for, the heavy tests they select and
        the results last recorded

The heavy tests are `crates/level/tests/per_level.rs`'s, one per level (`level::<level>`): the
level's reference flown once and checked (its verdict, the radiation it neglects, its golden
hash). A test's record holds its inputs when it last ran: the engine's code (every file of
`crates/physics/src` and `crates/level/src` and the test program's source, without comments,
layout or unit tests), the build's global inputs (`Cargo.lock`, the Cargo files, the
toolchain), its level's physics (`Level::physics_json`, hashed) and its golden entry. A test is
selected when one of them differs from the working tree's, when it failed last time, or when it
never ran. The runs are deterministic: a test whose inputs are bit for bit unchanged can only
give its recorded result.

A change to the engine's code therefore selects every test. Until 2026-11-27 each test also
recorded the files its run executed (LLVM coverage of an instrumented build) and was selected
only by changes to those; but the tube engine, which nearly all of the heavy tests' time runs,
is executed by every test, so nearly every engine change selected them all anyway, while the
instrumented runs cost about four times the verdicts (DEC-50).

The records are the main checkout's `target/affected/verdicts.json`, shared by its worktrees
(`EM_AFFECTED_RECORDS` names another file); one heavy run at a time.
"""

import argparse
import datetime
import glob
import hashlib
import json
import os
import re
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ENGINE = ["crates/physics/src", "crates/level/src"]
TEST_FILE = "crates/level/tests/per_level.rs"
SAMPLE_FILE = "crates/level/tests/sample.txt"
GLOBAL_FILES = ["Cargo.lock", "Cargo.toml", "crates/physics/Cargo.toml",
                "crates/level/Cargo.toml", "rust-toolchain.toml"]
GOLDEN = "levels/golden_hashes.json"
PREFIX = "level::"
# A crate's tests are affected by its own code and by the crates it depends on.
DEPENDENTS = {"physics": ["physics", "level", "game", "generator"],
              "level": ["level", "game", "generator"], "game": ["game"],
              "generator": ["generator"]}
# The crates whose tests read the level files (`levels/`): the level crate's and the game's.
READ_LEVELS = ["level", "game"]
# Files that change every crate's build (and so its checks).
BUILD_FILES = ("Cargo.lock", "Cargo.toml", "rust-toolchain.toml", "clippy.toml", "deny.toml",
               ".config/")


def shared_records():
    """The records' file: `EM_AFFECTED_RECORDS`, else the main checkout's (the parent of git's
    common directory), whichever checkout runs."""
    named = os.environ.get("EM_AFFECTED_RECORDS")
    if named:
        return named
    try:
        common = subprocess.run(
            ["git", "rev-parse", "--path-format=absolute", "--git-common-dir"],
            cwd=ROOT, capture_output=True, text=True, check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return os.path.join(ROOT, "target", "affected", "verdicts.json")
    return os.path.join(os.path.dirname(common), "target", "affected", "verdicts.json")


RECORDS = shared_records()


def rel(path):
    """A path relative to the repository, with forward slashes (None outside it)."""
    r = os.path.relpath(os.path.abspath(path), ROOT)
    return None if r.startswith("..") else r.replace("\\", "/")


def sha(path):
    try:
        with open(os.path.join(ROOT, path), "rb") as f:
            return hashlib.sha256(f.read()).hexdigest()
    except FileNotFoundError:
        return None


TOKEN = re.compile(r"""
    (?P<ws>\s+)
  | (?P<line>//[^\n]*)
  | (?P<block>/\*)
  | (?P<raw>b?r(?P<hashes>\#*)")
  | (?P<str>b?"(?:\\.|[^"\\])*")
  | (?P<char>b?'(?:\\(?:x[0-9a-fA-F]{2}|u\{[0-9a-fA-F]+\}|.)|[^\\'])')
  | (?P<life>'[A-Za-z_][A-Za-z0-9_]*)
  | (?P<num>[0-9][0-9A-Za-z_.]*)
  | (?P<ident>[A-Za-z_][A-Za-z0-9_]*)
  | (?P<punct>.)
""", re.VERBOSE | re.DOTALL)


def tokens(text):
    """Rust's tokens without comments: strings, chars and lifetimes whole."""
    i, out = 0, []
    while i < len(text):
        m = TOKEN.match(text, i)
        kind = m.lastgroup if m.lastgroup != "hashes" else "raw"
        if m.group("raw"):
            end = text.index('"' + m.group("hashes"), m.end())
            out.append(text[i:end + 1 + len(m.group("hashes"))])
            i = end + 1 + len(m.group("hashes"))
            continue
        if kind == "block":
            depth, j = 1, m.end()
            while depth:
                if text.startswith("/*", j):
                    depth, j = depth + 1, j + 2
                elif text.startswith("*/", j):
                    depth, j = depth - 1, j + 2
                else:
                    j += 1
            i = j
            continue
        if kind not in ("ws", "line"):
            out.append(m.group(0))
        i = m.end()
    return out


OPEN, CLOSE = {"(", "[", "{"}, {")", "]", "}"}
CFG_TEST = ["[", "cfg", "(", "test", ")", "]"]


def group_end(t, i):
    """The index after the bracket group that opens at `t[i]`."""
    depth = 0
    for j in range(i, len(t)):
        if t[j] in OPEN:
            depth += 1
        elif t[j] in CLOSE:
            depth -= 1
            if depth == 0:
                return j + 1
    return len(t)


def item_end(t, i):
    """The index after the item that starts at `t[i]`: its `;`, or its first brace group at
    bracket depth 0 (a module's, a function's, a type's body); the enclosing block's `}` stops
    it."""
    depth = 0
    for j in range(i, len(t)):
        x = t[j]
        if x in ("(", "["):
            depth += 1
        elif x in (")", "]"):
            depth -= 1
        elif depth == 0 and x == ";":
            return j + 1
        elif depth == 0 and x == "{":
            return group_end(t, j)
        elif depth == 0 and x == "}":
            return j
    return len(t)


def live(text):
    """A Rust file as the heavy tests' program compiles it: its tokens without comments or
    layout, and without the items under `#[cfg(test)]` (the unit tests, at any depth)."""
    t = tokens(text)
    out, i = [], 0
    while i < len(t):
        if t[i] == "#" and i + 1 < len(t) and t[i + 1] == "[":
            j = group_end(t, i + 1)
            if t[i + 1:j] == CFG_TEST:
                while j + 1 < len(t) and t[j] == "#" and t[j + 1] == "[":  # its other attributes
                    j = group_end(t, j + 1)
                i = item_end(t, j)
                continue
        out.append(t[i])
        i += 1
    return " ".join(out)


def test_only_files():
    """The engine's unit-test modules (`#[cfg(test)] mod name;`) and the files under them:
    not part of the heavy tests' program at all."""
    out = set()
    for d in ENGINE:
        for p in glob.glob(os.path.join(ROOT, d, "**", "*.rs"), recursive=True):
            lines = open(p, encoding="utf-8").read().split("\n")
            base = os.path.dirname(p)
            if os.path.basename(p) not in ("lib.rs", "mod.rs", "main.rs"):
                base = os.path.join(base, os.path.splitext(os.path.basename(p))[0])
            for i, line in enumerate(lines):
                if line.strip() != "#[cfg(test)]":
                    continue
                j = i + 1
                while j < len(lines) and lines[j].strip().startswith(("#[", "//")):
                    j += 1
                m = re.match(r"\s*(?:pub(?:\([^)]*\))?\s+)?mod\s+(\w+)\s*;", lines[j] if j < len(lines) else "")
                if m:
                    for c in (os.path.join(base, m.group(1) + ".rs"), os.path.join(base, m.group(1), "mod.rs")):
                        if os.path.exists(c):
                            out.add(rel(c))
                    sub = os.path.join(base, m.group(1))
                    out.update(rel(q) for q in glob.glob(os.path.join(sub, "**", "*.rs"), recursive=True))
    return out


def engine_files():
    """Every engine file (its unit tests' aside) and the test program's source: path -> hash of
    its code as compiled (`live`)."""
    skip = test_only_files()
    paths = [rel(p) for d in ENGINE for p in glob.glob(os.path.join(ROOT, d, "**", "*.rs"), recursive=True)]
    out = {}
    for p in sorted(paths) + [TEST_FILE]:
        if p in skip:
            continue
        with open(os.path.join(ROOT, p), encoding="utf-8") as f:
            out[p] = hashlib.sha256(live(f.read()).encode()).hexdigest()
    return out


def state_id(files):
    return hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()[:16]


def global_inputs():
    h = hashlib.sha256()
    for f in GLOBAL_FILES:
        h.update(f.encode() + b"\0" + (sha(f) or "missing").encode() + b"\0")
    h.update(subprocess.run(["rustc", "-vV"], cwd=ROOT, capture_output=True, text=True).stdout.encode())
    return h.hexdigest()


def load_records():
    try:
        with open(RECORDS, encoding="utf-8") as f:
            return json.load(f)
    except FileNotFoundError:
        return {"engines": {}, "tests": {}}


def save_records(records):
    # The engine states no record refers to any more are dropped.
    used = {r.get("engine") for r in records["tests"].values()}
    records["engines"] = {k: v for k, v in records["engines"].items() if k in used}
    os.makedirs(os.path.dirname(RECORDS), exist_ok=True)
    tmp = RECORDS + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(records, f, indent=0, sort_keys=True)
    for _ in range(40):
        try:
            os.replace(tmp, RECORDS)
            return
        except PermissionError:  # Windows: a reader holds it
            time.sleep(0.05)
    raise SystemExit(f"could not write {RECORDS}")


def build():
    """The test program (cargo's usual target directory, the release profile)."""
    print("[affected] building the test program", flush=True)
    r = subprocess.run(["cargo", "test", "--release", "-p", "level", "--test", "per_level", "--no-run",
                        "--message-format=json"], cwd=ROOT, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    if r.returncode != 0:
        sys.stderr.write(r.stderr[-4000:])
        raise SystemExit("build failed")
    for line in r.stdout.splitlines():
        try:
            m = json.loads(line)
        except json.JSONDecodeError:
            continue
        if m.get("reason") == "compiler-artifact" and m.get("target", {}).get("name") == "per_level" \
                and m.get("executable"):
            return m["executable"]
    raise SystemExit("no test program in cargo's output")


class Program:
    """The test program, built when first needed. `fresh=False` (status, note) takes the last
    build if there is one: it only lists the tests and the levels' physics, and a change to the
    code that computes them selects the tests anyway."""

    def __init__(self, fresh=True):
        self.exe, self.fresh = None, fresh

    def get(self):
        if self.exe is None and not self.fresh:
            built = glob.glob(os.path.join(ROOT, "target", "release", "deps",
                                           "per_level-*" + (".exe" if os.name == "nt" else "")))
            built = [b for b in built if not b.endswith((".d", ".pdb"))]
            if built:
                self.exe = max(built, key=os.path.getmtime)
        if self.exe is None:
            self.exe = build()
        return self.exe

    def tests(self):
        r = subprocess.run([self.get(), "--list", "--ignored"], capture_output=True, text=True)
        names = [l[:-len(": test")] for l in r.stdout.splitlines() if l.endswith(": test")]
        if names and not all(n.startswith(PREFIX) for n in names):
            # A program built before the checks were merged (2026-11-27): build it anew.
            self.exe = build()
            return self.tests()
        return names

    def physics(self):
        r = subprocess.run([self.get()], capture_output=True, text=True, env=dict(os.environ, EM_TEST_INPUTS="1"))
        return dict(l.split() for l in r.stdout.splitlines() if l.strip())


def level_of(test):
    return test.split("::", 1)[1]


def golden_entries():
    with open(os.path.join(ROOT, GOLDEN), encoding="utf-8") as f:
        return json.load(f)


def select(records, program, names=None):
    """(test, reason) for every heavy test the working tree selects, in name order."""
    files, glob_now = engine_files(), global_inputs()
    engine_now = state_id(files)
    golden = golden_entries()
    names = names if names is not None else program.tests()
    physics = {}  # asked of the program only for levels whose file changed

    def physics_of(level):
        if not physics:
            physics.update(program.physics())
        return physics.get(level)

    def changed(engine):
        old = records["engines"].get(engine)
        if old is None:
            return "engine code changed"
        diff = sorted(p for p in set(old) | set(files) if old.get(p) != files.get(p))
        return "engine code changed: " + listed(diff)

    out = []
    for name in names:
        r = records["tests"].get(name)
        level = level_of(name)
        if r is None:
            out.append((name, "never run"))
        elif r["result"] != "ok":
            out.append((name, "failed last time" if r["result"] in ("failed", "timeout") else "never run"))
        elif r["global"] != glob_now:
            out.append((name, "build inputs changed (Cargo files, toolchain)"))
        elif r["engine"] != engine_now:
            out.append((name, changed(r["engine"])))
        elif sha(f"levels/{level}.json") != r["level_file"] and physics_of(level) != r["physics"]:
            out.append((name, "the level's physics changed"))
        elif golden.get(level) != r["golden"]:
            out.append((name, "its golden entry changed"))
    return out


def listed(files):
    more = f" and {len(files) - 3} more" if len(files) > 3 else ""
    return ", ".join(files[:3]) + more


def slug(test):
    """A test's level without its number (`level::109_ohms_law`: `ohms_law`)."""
    return level_of(test).partition("_")[2]


def renamed(gone, names):
    """The listed test a record of `gone` belongs to after the curriculum renumbered its level
    (`level::NN_slug` → `level::MM_slug`, the one listed test of that slug), or None."""
    if not slug(gone):
        return None
    matches = [n for n in names if slug(n) == slug(gone)]
    return matches[0] if len(matches) == 1 else None


def all_tests(records, program):
    """Every heavy test the program lists. A record of a test no longer listed moves to its
    level's new name when the curriculum renumbered the level (`renamed`: its time keeps the
    estimate and the hang limit), else is dropped. (Until 2026-11-04 every one was dropped: a
    level inserted before twelve others left their tests without times, and a metal level's
    test, guessed short, was killed as hung.)"""
    names = program.tests()
    listed_now = set(names)
    for gone in sorted(set(records["tests"]) - listed_now):
        new = renamed(gone, names)
        if new is not None and new not in records["tests"]:
            records["tests"][new] = records["tests"][gone]
        del records["tests"][gone]
    return names


def sample(names):
    """The sample's tests: one level per feature, by slug (`crates/level/tests/sample.txt`, which
    CI reads too), so that renumbering a level keeps it; a slug matching no level stops the run."""
    with open(os.path.join(ROOT, SAMPLE_FILE), encoding="utf-8") as f:
        slugs = [l.split("#")[0].strip() for l in f]
    slugs = [s for s in slugs if s]
    by_slug = {slug(n): n for n in names}
    missing = [s for s in slugs if s not in by_slug]
    if missing:
        raise SystemExit(f"{SAMPLE_FILE}: no level named {', '.join(missing)}")
    return [by_slug[s] for s in slugs]


def guess(level):
    """A test's time with nothing recorded, by its level's kind (seconds; measured 2026-11-27,
    four at a time: the metal levels 30–480 s, the other tube levels 2–65 s, the flight and
    beam levels under 10 s)."""
    try:
        with open(os.path.join(ROOT, "levels", f"{level}.json"), encoding="utf-8") as f:
            lvl = json.load(f)
    except (OSError, json.JSONDecodeError):
        return 600.0
    tube = lvl.get("tube") or {}
    return 600.0 if tube.get("metals") else 120.0 if tube else 30.0 if any(
        s.get("beam") for s in lvl.get("shots", [])) else 5.0


def expected_seconds(name, r):
    """A test's expected time, for ordering the longest first and its hang limit (four times
    it, ten minutes at least): its last run's, else a guess by its level's kind. A hash that
    changed is computed twice (`per_level.rs`), within the limit."""
    if r and r.get("seconds"):
        return r["seconds"]
    return guess(level_of(name))


def run_tests(chosen, exe, records, files, jobs, threads):
    """Runs `chosen` [(test, why)] in `exe` through `scripts/runner.py`, `jobs` at a time, each
    its own process on `threads` rayon threads, and records each as it finishes. The job is
    `affected`: `python scripts/runner.py ctl affected skip <test>` (or pause, resume, stop,
    jobs N) while it runs. A test that runs four times its expected time (ten minutes at least)
    is killed as hung; a skipped or interrupted one keeps its old record (so it stays
    selected); a timeout counts as a failure. The failed tests' names."""
    import runner  # noqa: E402 (a sibling script)
    golden = golden_entries()
    engine, glob_now = state_id(files), global_inputs()
    records["engines"][engine] = files
    failed = []
    whys = dict(chosen)
    items = [runner.Item(id=name, estimate=expected_seconds(name, records["tests"].get(name)),
                         cmd=[exe, "--ignored", "--exact", name, "--test-threads", "1"],
                         env={"RAYON_NUM_THREADS": str(threads)})
             for name, _ in chosen]
    # The longest first (the runner keeps the order given): the metal levels, minutes each,
    # started last would run on alone at the end while the other slots wait.
    items.sort(key=lambda it: -(it.estimate or 0.0))

    def on_done(item, status, seconds, output):
        name = item.id
        if status in (runner.SKIPPED, runner.INTERRUPTED):
            return "its record kept"
        # `--exact` with a name the program does not list runs nothing and exits 0.
        ok = status == runner.OK and "1 passed" in output
        level = level_of(name)
        rec = records["tests"].get(name) or {}
        rec.update({"result": "ok" if ok else ("timeout" if status == runner.TIMEOUT else "failed"),
                    "engine": engine, "global": glob_now, "level_file": sha(f"levels/{level}.json"),
                    "physics": None, "golden": golden.get(level), "why": whys[name],
                    "when": datetime.datetime.now().isoformat(timespec="seconds")})
        if "passed before" not in output:
            # A pass record taken ("passed before") is no measure of the computation's time.
            rec["seconds"] = round(seconds, 1)
        records["tests"][name] = rec
        save_records(records)
        if not ok:
            failed.append(name)
            notes = [l for l in output.splitlines() if "panicked" in l or "assert" in l or "FAILED" in l
                     or "not in the golden file" in l or "differ" in l][:8]
            print("\n".join("    " + l for l in notes), flush=True)
            return "FAILED"
        return ""

    results = runner.Runner("affected", items, jobs=jobs, on_done=on_done, ledger=False,
                            timeout_factor=4.0, min_timeout=600.0).run()
    if any(s == runner.INTERRUPTED for s in results.values()):
        # Stopped (a hang, or `ctl stop`): what finished is recorded; the rest waits for the fix.
        sys.exit("[affected] stopped: see `python scripts/runner.py state affected`; "
                 "fix, then run again (what passed with unchanged inputs is not rerun)")
    return failed


def fill_physics(records, program):
    """The levels' physics hashes, asked of the program once (one run of it)."""
    physics = program.physics()
    for name, r in records["tests"].items():
        if r.get("physics") is None:
            r["physics"] = physics.get(level_of(name))
    save_records(records)


def run(args):
    records = load_records()
    before = engine_files()
    program = Program()
    program.get()
    if engine_files() != before:
        raise SystemExit("engine files changed during the build: run again")
    names = all_tests(records, program)
    if args.all:
        chosen = [(n, "--all") for n in names]
    elif args.sample:
        chosen = [(n, "the sample") for n in sample(names)]
    else:
        chosen = select(records, program, names)
    if args.filter:
        chosen = [(n, why) for n, why in chosen if args.filter in n]
    if args.part:
        # Interleaved over the full sorted list (not the selection, which shrinks as a run
        # goes): an interrupted chunk, run again, takes the same tests.
        k, n = (int(x) for x in args.part.split("/"))
        index = {name: i for i, name in enumerate(sorted(names))}
        chosen = [(t, why) for t, why in chosen if index[t] % n == k - 1]
    print(f"[affected] {len(chosen)} of {len(names)} heavy tests selected", flush=True)
    failed = []
    if chosen:
        cpus = os.cpu_count() or 4
        failed = run_tests(chosen, program.get(), records, before, jobs=args.jobs,
                           threads=max(1, cpus // args.jobs))
        if engine_files() != before:
            print("[affected] engine files changed during the run: its records stand for the "
                  "state it started from", flush=True)
    fill_physics(records, program)
    print(f"[affected] {len(chosen) - len(failed)} ok, {len(failed)} failed"
          + (": " + ", ".join(sorted(failed)) if failed else ""), flush=True)
    return 1 if failed else 0


def changed_files(base):
    diff = subprocess.run(["git", "diff", "--name-only", base], cwd=ROOT, capture_output=True,
                          text=True).stdout.split()
    new = subprocess.run(["git", "ls-files", "--others", "--exclude-standard"], cwd=ROOT,
                         capture_output=True, text=True).stdout.split()
    return sorted(set(diff) | set(new))


def checks_for(files):
    """The checks a commit of `files` calls for (DEC-50): the Rust checks (`cargo fmt`, clippy,
    the fast tier) of the crates whose tests the files can affect (their code, the crates they
    depend on, the level files their tests read, the build's files), and the scripts' (mypy,
    pytest) for a script (`scripts/`; a prototype is not theirs). Documents call for none."""
    crates, python = set(), False
    for f in files:
        if f.startswith("crates/"):
            c = f.split("/")[1]
            crates.update(DEPENDENTS.get(c, [c]))
        elif f.startswith("levels/"):
            crates.update(READ_LEVELS)
        elif f.startswith(BUILD_FILES):
            crates.update(DEPENDENTS["physics"])
        # mypy and pytest cover scripts/ alone (mypy.ini, pytest.ini): a prototype is not theirs.
        if (f.startswith("scripts/") and f.endswith(".py")) or f in ("mypy.ini", "pytest.ini"):
            python = True
    return sorted(crates), python


def summarize(selected):
    levels = [level_of(n) for n, _ in selected]
    return f"  {', '.join(levels[:12])}" + (" ..." if len(levels) > 12 else "")


def status(args):
    records = load_records()
    program = Program(fresh=False)
    names = all_tests(records, program)  # renumbered levels' records followed, not saved
    selected = select(records, program, names)
    print(f"{len(selected)} of {len(names)} heavy tests selected ({len(records['tests'])} recorded)")
    reasons = {}
    for name, why in selected:
        reasons.setdefault(why, []).append(name)
    for why, ns in sorted(reasons.items(), key=lambda kv: -len(kv[1])):
        print(f"- {why}: {len(ns)}")
    if selected:
        print(summarize(selected))
    return 0


def note(args):
    files = changed_files(args.base)
    records = load_records()
    program = Program(fresh=False)
    names = all_tests(records, program)  # renumbered levels' records followed, not saved
    selected = select(records, program, names)
    crates, python = checks_for(files)
    checks = ([f"Rust (fmt, clippy, the fast tier of {', '.join(crates)})"] if crates else []) \
        + (["the scripts' (mypy, pytest)"] if python else [])
    lines = [f"Affected (scripts/affected.py, against {args.base}):",
             f"- files changed: {len(files)}" + (": " + ", ".join(files[:8]) + (" ..." if len(files) > 8 else "")
                                                if files else ""),
             "- checks: " + ("; ".join(checks) if checks else "none (no code, no level)")]
    if selected:
        lines.append(f"- heavy tests selected: {len(selected)} of {len(names)} (before the push)")
        lines.append(summarize(selected))
    else:
        lines.append(f"- heavy tests selected: none of {len(names)} "
                     "(every recorded input unchanged, or run since)")
    ran = [r for r in records["tests"].values() if r.get("when")]
    if ran:
        last = max(r["when"] for r in ran)
        recent = [r for r in ran if r["when"][:10] == last[:10]]
        bad = sum(r["result"] != "ok" for r in recent)
        lines.append(f"- heavy tests run on {last[:10]}: {len(recent) - bad} ok, {bad} failed")
    print("\n".join(lines))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("status")
    r = sub.add_parser("run")
    r.add_argument("--all", action="store_true")
    r.add_argument("--sample", action="store_true")
    r.add_argument("--filter")
    r.add_argument("--part")
    r.add_argument("--jobs", type=int, default=4)
    n = sub.add_parser("note")
    n.add_argument("--base", default="HEAD")
    args = ap.parse_args()
    sys.exit({"status": status, "run": run, "note": note}[args.cmd](args))


if __name__ == "__main__":
    main()
