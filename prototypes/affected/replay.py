"""Replays the engine commits since 2026-10-27 under `affected.py`'s old selection rule (a
changed declaration selects every test) and its new one (2026-11-27: the tests that executed a
file naming it), with each test's current coverage standing for its coverage then. Prints
per commit the tests each rule selects. It needs the coverage-era `affected.py` (`b52ce4e`,
replaced by DEC-50) and its records: from the repository's root,
`git show b52ce4e:scripts/affected.py > target/scratch/affected_b52ce4e.py`, then
`python prototypes/affected/replay.py` (a few minutes: it reads every engine file at every
commit from git). Its result (2026-11-27): 18 of the 20 engine commits selected all 533 tests
under the old rule, 16 under the new (DEC-16's history, DEC-50)."""
import sys, subprocess, json, hashlib, os
sys.path.insert(0, "target/scratch")
import affected_b52ce4e as a

def git(*args):
    return subprocess.run(["git", *args], capture_output=True, text=True, encoding="utf-8", errors="replace").stdout

skip = a.test_only_files()
def state(rev):
    paths = [p for p in git("ls-tree", "-r", "--name-only", rev, "--", *a.ENGINE).split() if p.endswith(".rs")] + [a.TEST_FILE]
    texts = {}
    for p in paths:
        if p in skip: continue
        t = subprocess.run(["git", "show", f"{rev}:{p}"], capture_output=True, text=True, encoding="utf-8", errors="replace")
        if t.returncode == 0: texts[p] = t.stdout
    uni = {p: [a.code_hash(t), hashlib.sha256(a.declarations(t).encode()).hexdigest()] for p, t in texts.items()}
    for p, t in texts.items():
        a._known.setdefault(uni[p][0], a.summary(t))
    return uni, texts

recs = json.load(open(os.path.join(os.path.dirname(a.RECORDS), "records.json"), encoding="utf-8"))["tests"]
files = {n: set(r["files"] or []) for n, r in recs.items()}
N = len(files)
revs = git("log", "--format=%h %ad %s", "--date=short", "--since=2026-10-27", "--", *a.ENGINE, a.TEST_FILE).splitlines()
tot_old = tot_new = 0
for line in reversed(revs):
    h = line.split()[0]
    old, _ = state(h + "~1")
    now, texts = state(h)
    changed = {f for f in set(old) | set(now) if old.get(f) != now.get(f)}
    decl_old = [f for f in changed if (old.get(f) or [0, 0])[1] != (now.get(f) or [0, 0])[1]]
    if decl_old:
        n_old = N
    else:
        n_old = sum(1 for n in files if files[n] & changed)
    a.current_text = lambda p, texts=texts: texts.get(p)
    d = a.changes(old, now)
    if d["reach"] is None:
        n_new = N
    else:
        hit = set(d["reach"]) | set(d["bodies"])
        n_new = sum(1 for n in files if files[n] & hit)
    tot_old += n_old; tot_new += n_new
    print(f"{n_old:4d} -> {n_new:4d}  {line[:90]}" + ("" if d["reach"] is not None else "  [not followed]"))
print(f"total test runs: {tot_old} -> {tot_new}")
