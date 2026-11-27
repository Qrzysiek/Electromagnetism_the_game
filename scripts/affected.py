"""The heavy tests a change can affect, selected by what they executed (DEC-16,
docs/TESTING.md).

    python scripts/affected.py status
        the heavy tests the working tree selects, and why (nothing is run)
    python scripts/affected.py run [--all] [--filter TEXT] [--part K/N] [--no-coverage]
                                   [--coverage-only] [--jobs N]
        runs the selected heavy tests (--all: every one; --filter: those whose name contains
        TEXT; --part: the Kth of N interleaved parts of all the tests): first their verdicts,
        with the plain test program at full speed, then their coverage, with the instrumented
        one (each test in its own process on one thread, as many at once as the machine has
        threads, the longest first). --no-coverage leaves the coverage for `refresh`;
        --coverage-only runs the instrumented program alone, for verdict and coverage at once
        (a first recording). One `[k/N] <test> ok|FAILED (<s> s)` line per run; exit 1 if
        one failed
    python scripts/affected.py refresh [--jobs N]
        the coverage of every test whose coverage is older than its verdict
    python scripts/affected.py note [--base REV]
        the change note for the commit message: the files changed against REV (default HEAD,
        with the untracked ones), what they affect, the heavy tests they select and the
        results recorded for them

The heavy tests are those of `crates/level/tests/per_level.rs` (`<check>::<level>`). A
test's record holds the state of every engine file when it last passed (a snapshot: each
file's code and its declarations, both hashed without comments or layout), the workspace
files its run executed (LLVM source-based coverage, `-C instrument-coverage`) and the
snapshot that coverage was taken at, the build's global inputs, its level's physics
(`Level::physics_json`, hashed) and, for `golden::`, the golden entry. A change to a
function's body selects the tests that executed its file; a change to a declaration
(a constant, static, type, signature, macro, `const fn` body: what can act without running,
which coverage cannot see) the tests that executed a file naming it, directly or through a
declaration naming it (`changes`; every test where it cannot be followed); a change to a
file's unit tests alone, none; a changed global input, physics or golden entry its tests; a
test that failed or was never recorded is selected; and a test whose coverage is older than
its last verdict (a code change may have sent it into files it did not execute before) is
selected by any change to the engine until `refresh` brings its coverage up to date, or
until a run finds that nothing it executed changed and carries its coverage over
(`carry_coverage`). The runs are deterministic: a test whose inputs are
bit for bit unchanged can only give its recorded result. The records live in the main
checkout's `target/affected/records.json`, shared by its worktrees (what a test executes does not
depend on the checkout; each builds its own programs in its own `target/affected/`);
`EM_AFFECTED_RECORDS` names another file. One heavy run at a time: two writing the records at
once would lose one's.
"""

import argparse
import copy
import datetime
import glob
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AFF = os.path.join(ROOT, "target", "affected")
BUILD = os.path.join(AFF, "build")
PROF = os.path.join(AFF, "prof")
# Before 2026-10-27 each checkout kept its own: read once where the shared file is missing.
LOCAL_RECORDS = os.path.join(AFF, "records.json")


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
        return LOCAL_RECORDS
    return os.path.join(os.path.dirname(common), "target", "affected", "records.json")


RECORDS = shared_records()
ENGINE = ["crates/physics/src", "crates/level/src"]
TEST_FILE = "crates/level/tests/per_level.rs"
GLOBAL_FILES = ["Cargo.lock", "Cargo.toml", "crates/physics/Cargo.toml",
                "crates/level/Cargo.toml", "rust-toolchain.toml"]
GOLDEN = "levels/golden_hashes.json"
DEPENDENTS = {"physics": ["physics", "level", "game", "generator"],
              "level": ["level", "game", "generator"], "game": ["game"],
              "generator": ["generator"]}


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


def universe():
    """Every engine file (its unit tests' aside) and the test program's source: path ->
    (hash of the file, hash of its declarations)."""
    out = {}
    skip = test_only_files()
    paths = [rel(p) for d in ENGINE for p in glob.glob(os.path.join(ROOT, d, "**", "*.rs"), recursive=True)]
    for p in paths + [TEST_FILE]:
        if p in skip:
            continue
        text = open(os.path.join(ROOT, p), encoding="utf-8").read()
        code = " ".join(tokens(text))  # comments and layout aside
        out[p] = [hashlib.sha256(code.encode()).hexdigest(),
                  hashlib.sha256(declarations(text).encode()).hexdigest()]
    return out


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


def declarations(text):
    """A file's code without its functions' bodies (`const fn` bodies kept: they run at
    compile time, where coverage cannot see them). What is left (constants, statics,
    types, signatures, macros, attributes) can change a test without being executed, so a
    change to it selects every test; a change to a body only those that executed the file."""
    t = tokens(text)
    out, i = [], 0
    while i < len(t):
        tok = t[i]
        out.append(tok)
        if tok == "fn" and i + 1 < len(t) and re.match(r"[A-Za-z_]", t[i + 1]) \
                and not (i > 0 and t[i - 1] == "const"):
            # The signature up to the body's `{` (or `;` for a declaration), outside brackets.
            j, depth = i + 1, 0
            while j < len(t):
                if t[j] in "([":
                    depth += 1
                elif t[j] in ")]":
                    depth -= 1
                elif depth == 0 and t[j] in "{;":
                    break
                out.append(t[j])
                j += 1
            if j < len(t) and t[j] == "{":
                braces, k = 1, j + 1
                while braces:
                    braces += {"{": 1, "}": -1}.get(t[k], 0)
                    k += 1
                out.append("{}")
                i = k
                continue
            i = j
            continue
        i += 1
    return " ".join(out)


# The declarations item by item (2026-11-27). Until then a change to any declaration selected
# every test: T2 (two constants and a field in `cost.rs`, a file no heavy test executes) ran
# all 533 verdicts (1.5 h) and their coverage (hours more). A declaration acts only where it
# is named: a changed item selects the tests that executed a file naming it, directly or
# through another declaration that names it (a function returning the changed type, a field
# of it, an alias). What cannot be followed (an item the parser does not know, a public glob
# re-export, a version of a file no longer at hand) still selects every test.

OPEN, CLOSE = {"(", "[", "{"}, {")", "]", "}"}
IDENT = re.compile(r"[A-Za-z_][A-Za-z0-9_]*$")
ALL = "*"  # a seed that reaches every test
FN_QUALIFIERS = {"const", "async", "unsafe", "extern", "default"}


def idents(toks):
    return {x for x in toks if IDENT.match(x)}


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


def until(t, i, stops, end):
    """The index of the first token of `stops` at bracket depth 0 from `i` (`end` if none)."""
    depth = 0
    for j in range(i, end):
        if depth == 0 and t[j] in stops:
            return j
        if t[j] in OPEN:
            depth += 1
        elif t[j] in CLOSE:
            depth -= 1
    return end


def angle_end(t, i, end):
    """The index after the `<...>` that opens at `t[i]` (an arrow's `>` aside)."""
    depth = 0
    for j in range(i, end):
        if t[j] == "<":
            depth += 1
        elif t[j] == ">" and t[j - 1] != "-":
            depth -= 1
            if depth == 0:
                return j + 1
    return end


def split_commas(t, a, b):
    """The spans of `t[a:b]` between the commas at depth 0, `<...>` counted (a list of
    fields or variants)."""
    spans, depth, s = [], 0, a
    for k in range(a, b):
        x = t[k]
        if x in OPEN or x == "<":
            depth += 1
        elif x in CLOSE or (x == ">" and t[k - 1] != "-"):
            depth -= 1
        elif x == "," and depth == 0:
            spans.append((s, k))
            s = k + 1
    if s < b:
        spans.append((s, b))
    return spans


def skip_attrs(t, i, end):
    """The index after the outer attributes at `i`, and whether one is `#[cfg(test)]`."""
    test = False
    while i + 1 < end and t[i] == "#" and t[i + 1] == "[":
        j = group_end(t, i + 1)
        test = test or t[i + 1:j] == ["[", "cfg", "(", "test", ")", "]"]
        i = j
    return i, test


def skip_vis(t, i, end):
    if i < end and t[i] == "pub":
        i += 1
        if i < end and t[i] == "(":
            i = group_end(t, i)
    return i


def head(part):
    """A type's or trait's name in an impl's header: its path's last segment before its
    generics (`&'a mut crate::a::Foo<T>`: `Foo`)."""
    name = ""
    for x in part:
        if x == "<":
            break
        if IDENT.match(x) and x not in ("dyn", "mut", "crate", "super", "self"):
            name = x
    return name


def parse(text):
    """A file's declarations item by item, as the heavy tests' program compiles it
    (`#[cfg(test)]` items aside), and the hash of its code without those: ({key: (hash,
    seeds, parts)}, live hash). The key names the item (`impl Cost / fn meters`), the hash
    its declaration (a function's signature; a `const fn`'s body too), the seeds the names a
    change to it acts through, the parts what a change to a name it mentions carries further:
    (names, the identifiers that part mentions)."""
    t = tokens(text)
    out = {}
    dead = []  # the test-only items' spans
    scan(t, 0, len(t), "", "", out, dead)
    keep = [True] * len(t)
    for a, b in dead:
        keep[a:b] = [False] * (b - a)
    live = " ".join(x for x, k in zip(t, keep) if k)
    return out, hashlib.sha256(live.encode()).hexdigest()


def scan(t, i, end, scope, owner, out, dead):
    """The items of `t[i:end]` into `out`: a file, a module's, a trait's or an impl's body
    (`owner`: the impl's type)."""
    while i < end:
        if t[i] == ";":
            i += 1
            continue
        if t[i] == "#" and i + 1 < end and t[i + 1] == "!":  # an inner attribute
            i = group_end(t, i + 2)
            continue
        start = i
        i, test = skip_attrs(t, i, end)
        i = skip_vis(t, i, end)
        public = "pub" in t[start:i]
        j = i
        while j < end and (t[j] in FN_QUALIFIERS or t[j].startswith('"')):
            j += 1
        if j < end and t[j] == "fn" or (j > i and j < end and t[j] in ("impl", "trait")):
            i = j
        if i >= end:
            break
        kind, name = t[i], (t[i + 1] if i + 1 < end else "")

        def item(key, decl, seeds, parts):
            if test:
                return
            h = hashlib.sha256(" ".join(decl).encode()).hexdigest()[:16]
            key = scope + key
            while key in out:
                key += f" #{h}"
            out[key] = (h, sorted(seeds), [(set(e), m) for e, m in parts])

        if kind == "fn":
            sig = until(t, i, {"{", ";"}, end)
            stop = group_end(t, sig) if sig < end and t[sig] == "{" else sig + 1
            decl = t[start:stop] if "const" in t[start:i] else t[start:sig]
            item(f"fn {name}", decl, {name}, [({name}, idents(decl))])
        elif kind in ("const", "static"):
            n = t[i + 2] if name == "mut" else name
            stop = until(t, i, {";"}, end) + 1
            decl = t[start:stop]
            item(f"{kind} {n}", decl, {n}, [({n}, idents(decl))])
        elif kind == "type":
            stop = until(t, i, {";"}, end) + 1
            decl = t[start:stop]
            names = {name} | ({owner} if owner else set())  # `type Output`: `a + b` names neither
            item(f"type {name}", decl, names, [(names, idents(decl))])
        elif kind in ("struct", "union", "enum"):
            j = i + 2
            if j < end and t[j] == "<":
                j = angle_end(t, j, end)
            if j < end and t[j] == "(":  # a tuple struct
                stop = until(t, group_end(t, j), {";"}, end) + 1
                item(f"{kind} {name}", t[start:stop], {name}, [({name}, idents(t[start:stop]))])
            else:
                b = until(t, j, {"{", ";"}, end)
                parts = [({name}, idents(t[start:b]))]
                stop = b + 1
                if b < end and t[b] == "{":
                    stop = group_end(t, b)
                    for a, z in split_commas(t, b + 1, stop - 1):
                        k = skip_vis(t, skip_attrs(t, a, z)[0], z)
                        if k < z:  # a field's or a variant's name, then what it holds
                            parts.append(({t[k]}, idents(t[a:z])))
                item(f"{kind} {name}", t[start:stop], {name}, parts)
        elif kind == "trait":
            b = until(t, i, {"{", ";"}, end)
            stop = group_end(t, b) if b < end and t[b] == "{" else b + 1
            item(f"trait {name}", t[start:b], {name}, [({name}, idents(t[start:b]))])
            if stop > b + 1 and not test:
                scan(t, b + 1, stop - 1, f"{scope}trait {name} / ", "", out, dead)
        elif kind == "impl":
            b = until(t, i, {"{"}, end)
            stop = group_end(t, b)
            h = t[i + 1:b]
            k = angle_end(h, 0, len(h)) if h and h[0] == "<" else 0
            w = h.index("where", k) if "where" in h[k:] else len(h)
            rest, depth, f = h[k:w], 0, None
            for n_, x in enumerate(rest):
                if x == "<":
                    depth += 1
                elif x == ">" and (n_ == 0 or rest[n_ - 1] != "-"):
                    depth -= 1
                elif x == "for" and depth == 0:
                    f = n_
                    break
            trait, ty = (head(rest[:f]), head(rest[f + 1:])) if f is not None else ("", head(rest))
            label = f"impl {trait} for {ty}" if trait else f"impl {ty}"
            item(label, t[start:b], ({ty, trait} - {""}) if ty else {ALL}, [])
            if not test:
                scan(t, b + 1, stop - 1, f"{scope}{label} / ", ty, out, dead)
        elif kind == "mod":
            if i + 2 < end and t[i + 2] == "{":
                stop = group_end(t, i + 2)
                if not test:
                    scan(t, i + 3, stop - 1, f"{scope}mod {name} / ", "", out, dead)
            else:
                stop = i + 3
            item(f"mod {name}", t[start:i + 2], {name}, [])
        elif kind == "use":
            stop = until(t, i, {";"}, end) + 1
            u = t[i + 1:stop - 1]
            aliases = {u[k + 1] for k in range(len(u) - 1) if u[k] == "as"}
            leaves = {x for k, x in enumerate(u) if IDENT.match(x) and (k + 1 == len(u) or u[k + 1] in (",", "}"))}
            # A private import changes only its own file's names; a public one re-exports them.
            seeds = (({ALL} if "*" in u else (leaves | aliases) - {"self"}) if public else set())
            item("use " + " ".join(u), t[start:stop], seeds, [(aliases, idents(u))] if aliases else [])
        elif kind == "macro_rules" and name == "!":
            stop = group_end(t, i + 3)
            stop += 1 if stop < end and t[stop] == ";" else 0
            mname = t[i + 2]
            item(f"macro {mname}", t[start:stop], {mname}, [({mname}, idents(t[start:stop]))])
        elif IDENT.match(kind) and name == "!" and i + 2 < end and t[i + 2] in OPEN:
            # An item-level macro call (`thread_local! { static X: ... }`): the items it names.
            stop = group_end(t, i + 2)
            stop += 1 if stop < end and t[stop] == ";" else 0
            body = t[start:stop]
            named = {body[k + 1] for k in range(len(body) - 1)
                     if body[k] in ("static", "const", "fn", "struct", "enum", "type") and IDENT.match(body[k + 1])}
            item(f"{kind}! " + ",".join(sorted(named)), body, named or {ALL}, [(named, idents(body))])
        else:  # not followed (`extern "C" { }`, `extern crate`, ...): every test
            b = until(t, i, {";", "{"}, end)
            stop = group_end(t, b) if b < end and t[b] == "{" else b + 1
            item("? " + " ".join(t[start:min(stop, start + 6)]), t[start:stop], {ALL}, [])
        if test:
            dead.append((start, stop))
        i = max(stop, i + 1)


def code_hash(text):
    """The hash `universe` gives a file's code (comments and layout aside)."""
    return hashlib.sha256(" ".join(tokens(text)).encode()).hexdigest()


def summary(text):
    """What a version of a file needs to be compared with another: {"live": the hash of its
    code without its tests, "items": {key: [hash, seeds]}} (`parse`)."""
    items, live = parse(text)
    return {"live": live, "items": {k: [h, s] for k, (h, s, _) in items.items()}}


ITEMS_FILE = os.path.join(os.path.dirname(RECORDS), "items.json")
_known: dict = {}  # code hash -> summary, as read from ITEMS_FILE and added since
_loaded = [False]


def item_cache():
    if not _loaded[0]:
        _loaded[0] = True
        try:
            with open(ITEMS_FILE, encoding="utf-8") as f:
                _known.update(json.load(f))
        except (OSError, json.JSONDecodeError):
            pass
    return _known


def save_item_cache():
    """The summaries known into ITEMS_FILE, merged with what another process wrote."""
    cache = item_cache()
    try:
        with open(ITEMS_FILE, encoding="utf-8") as f:
            for k, v in json.load(f).items():
                cache.setdefault(k, v)
    except (OSError, json.JSONDecodeError):
        pass
    os.makedirs(os.path.dirname(ITEMS_FILE), exist_ok=True)
    tmp = ITEMS_FILE + f".{os.getpid()}.tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(cache, f, sort_keys=True)
    for _ in range(40):
        try:
            os.replace(tmp, ITEMS_FILE)
            return
        except PermissionError:  # Windows: a reader holds it
            time.sleep(0.05)


def current_text(path):
    try:
        with open(os.path.join(ROOT, path), encoding="utf-8") as f:
            return f.read()
    except OSError:
        return None


def git_versions(path):
    """The texts of `path` in the last commits that changed it, on any branch, newest first."""
    revs = subprocess.run(["git", "log", "--all", "--format=%H", "-n", "40", "--", path], cwd=ROOT,
                          capture_output=True, text=True).stdout.split()
    for rev in revs:
        r = subprocess.run(["git", "show", f"{rev}:{path}"], cwd=ROOT, capture_output=True,
                           text=True, encoding="utf-8", errors="replace")
        if r.returncode == 0:
            yield r.stdout


def known(path, h):
    """The summary of the version of `path` whose code hashes to `h`: remembered (every
    snapshot's files are), the working tree's, or one of git's; None if none is it."""
    cache = item_cache()
    if h in cache:
        return cache[h]
    text = current_text(path)
    if text is not None and code_hash(text) == h:
        cache[h] = summary(text)
        return cache[h]
    for text in git_versions(path):
        if code_hash(text) == h:
            cache[h] = summary(text)
            return cache[h]
    return None


EMPTY: dict = {"live": None, "items": {}}


def changes(old, now, parsed=None):
    """What changed in the engine between two of its states (`universe`'s), `now` the working
    tree's: {"decl": the files whose declarations changed, "bodies": those whose code alone
    did, "reach": the files a declaration's change can act in (the changed files and every
    file naming a changed item, directly or through a declaration naming it; None for all),
    "names": those items' names}. A change only to a file's tests (`#[cfg(test)]`) is none.
    `parsed`: the working tree's files as `parse_files` gives them (read when needed)."""
    changed = {f for f in set(old) | set(now) if old.get(f) != now.get(f)}
    decl = sorted(f for f in changed if (old.get(f) or [0, 0])[1] != (now.get(f) or [0, 0])[1])

    def versions(f):
        return (known(f, old[f][0]) if f in old else EMPTY), (known(f, now[f][0]) if f in now else EMPTY)

    def live_changed(f):
        a, b = versions(f)
        return a is None or b is None or a["live"] != b["live"]

    bodies = [f for f in sorted(changed - set(decl)) if live_changed(f)]
    seeds, live = set(), []
    for f in decl:
        a, b = versions(f)
        if a is None or b is None:
            return {"decl": decl, "bodies": bodies, "reach": None, "names": []}
        if a["live"] == b["live"]:
            continue
        live.append(f)
        for k in set(a["items"]) | set(b["items"]):
            x, y = a["items"].get(k), b["items"].get(k)
            if (x or [None])[0] != (y or [None])[0]:
                seeds.update((x or [None, []])[1], (y or [None, []])[1])
    if ALL in seeds:
        return {"decl": live, "bodies": bodies, "reach": None, "names": []}
    names = set(seeds)
    reach = set(live)
    if names:
        parsed = parse_files(now) if parsed is None else parsed
        grew = True
        while grew:
            grew = False
            for _, parts in parsed.values():
                for emits, mentions in parts:
                    if not emits <= names and not mentions.isdisjoint(names):
                        names |= emits
                        grew = True
        reach |= {p for p, (ids, _) in parsed.items() if not ids.isdisjoint(names)}
    return {"decl": live, "bodies": bodies, "reach": sorted(reach), "names": sorted(names)}


def parse_files(now):
    """The working tree's engine files (`now`'s paths), parsed: path -> (the identifiers it
    names, its items' parts)."""
    out = {}
    for p in now:
        text = current_text(p)
        if text is None:
            continue
        items, _ = parse(text)
        out[p] = (idents(tokens(text)), [part for _, _, parts in items.values() for part in parts])
    return out


def global_inputs():
    h = hashlib.sha256()
    for f in GLOBAL_FILES:
        h.update(f.encode() + b"\0" + (sha(f) or "missing").encode() + b"\0")
    h.update(subprocess.run(["rustc", "-vV"], cwd=ROOT, capture_output=True, text=True).stdout.encode())
    return h.hexdigest()


def load_records():
    path = RECORDS
    if not os.path.exists(path) and os.path.exists(LOCAL_RECORDS):
        path = LOCAL_RECORDS  # a checkout's own, from before they were shared
    try:
        with open(path, encoding="utf-8") as f:
            records = json.load(f)
    except FileNotFoundError:
        return {"snapshots": {}, "tests": {}}
    for r in records["tests"].values():
        # Records from before verdicts and coverage were taken apart: their coverage was
        # taken with their verdict, by the instrumented program.
        if "cov_snapshot" not in r and r.get("files") is not None:
            r["cov_snapshot"] = r["snapshot"]
            r["seconds_cov"] = r.pop("seconds", None)
        # Records from before coverage noted its level's file (2026-11-27): coverage taken
        # with the verdict's engine was taken with its level too (a run takes both together).
        if "cov_level" not in r and r.get("files") is not None and r.get("cov_snapshot") == r.get("snapshot"):
            r["cov_level"] = r.get("level_file")
    return records


def save_records(records):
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


def llvm_tool(name):
    sysroot = subprocess.run(["rustc", "--print", "sysroot"], capture_output=True, text=True).stdout.strip()
    host = next(l.split()[1] for l in subprocess.run(["rustc", "-vV"], capture_output=True,
                                                      text=True).stdout.splitlines()
                if l.startswith("host:"))
    exe = os.path.join(sysroot, "lib", "rustlib", host, "bin", name + (".exe" if os.name == "nt" else ""))
    if not os.path.exists(exe):
        raise SystemExit(f"{name} not found: rustup component add llvm-tools")
    return exe


def build(instrumented=True):
    """The test program: the instrumented one (its own target directory) or the plain one
    (cargo's usual target directory)."""
    os.makedirs(PROF, exist_ok=True)
    env = dict(os.environ)
    if instrumented:
        # Only the workspace's crates are instrumented (`coverage_rustc.py`, cargo's
        # RUSTC_WORKSPACE_WRAPPER): the dependencies' code, which `Cargo.lock` alone decides,
        # runs without counters. The build scripts and proc macros are instrumented too and
        # run during the build: their profiles go to the discarded ones (by default they land
        # in the working directory).
        wrapper = os.path.join(ROOT, "scripts", "coverage_rustc" + (".cmd" if os.name == "nt" else ".py"))
        env.update(RUSTC_WORKSPACE_WRAPPER=wrapper, CARGO_TARGET_DIR=BUILD,
                   LLVM_PROFILE_FILE=os.path.join(PROF, "build-%p.profraw"))
        env.pop("RUSTFLAGS", None)
    print(f"[affected] building the {'instrumented' if instrumented else 'plain'} test program", flush=True)
    r = subprocess.run(["cargo", "test", "--release", "-p", "level", "--test", "per_level", "--no-run",
                        "--message-format=json"], cwd=ROOT, env=env, capture_output=True, text=True,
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
    """The instrumented test program, built when first needed. `fresh=False` (status, note)
    takes the last build if there is one: it only lists the tests and the levels' physics,
    and a change to the code that computes them selects the tests anyway."""

    def __init__(self, fresh=True):
        self.exe, self.fresh = None, fresh

    def get(self):
        if self.exe is None and not self.fresh:
            built = glob.glob(os.path.join(BUILD, "release", "deps", "per_level-*" + (".exe" if os.name == "nt" else "")))
            built = [b for b in built if not b.endswith((".d", ".pdb"))]
            if built:
                self.exe = max(built, key=os.path.getmtime)
        if self.exe is None:
            self.exe = build()
        return self.exe

    def quiet_env(self, **extra):
        os.makedirs(PROF, exist_ok=True)
        return dict(os.environ, LLVM_PROFILE_FILE=os.path.join(PROF, "discard-%p.profraw"), **extra)

    def tests(self):
        r = subprocess.run([self.get(), "--list", "--ignored"], capture_output=True, text=True,
                           env=self.quiet_env())
        return [l[:-len(": test")] for l in r.stdout.splitlines() if l.endswith(": test")]

    def physics(self):
        r = subprocess.run([self.get()], capture_output=True, text=True, env=self.quiet_env(EM_TEST_INPUTS="1"))
        return dict(l.split() for l in r.stdout.splitlines() if l.strip())


def level_of(test):
    return test.split("::", 1)[1]


def golden_entries():
    with open(os.path.join(ROOT, GOLDEN), encoding="utf-8") as f:
        return json.load(f)


def select(records, program, names=None):
    """(test, reason) for every heavy test the working tree selects, in name order."""
    now, glob_now = universe(), global_inputs()
    golden = golden_entries()
    names = names if names is not None else program.tests()
    physics = {}  # asked of the program only for levels whose file changed

    def physics_of(level):
        if not physics:
            physics.update(program.physics())
        return physics.get(level)

    out = []
    diffs: dict = {}  # per snapshot: `changes` from it to the working tree
    parsed: list = []  # the working tree's files, parsed once when a declaration changed
    cached = len(item_cache())

    def diff(snap_id):
        if snap_id not in diffs:
            old = records["snapshots"][snap_id]["universe"]
            if not parsed:
                parsed.append(parse_files(now) if any(
                    (old.get(f) or [0, 0])[1] != (now.get(f) or [0, 0])[1] for f in set(old) | set(now)) else {})
            diffs[snap_id] = changes(old, now, parsed[0] or None)
        return diffs[snap_id]

    for name in names:
        r = records["tests"].get(name)
        level = level_of(name)
        if r is None:
            out.append((name, "not recorded"))
            continue
        if r["result"] != "ok":
            out.append((name, "failed last time"))
            continue
        snap = records["snapshots"][r["snapshot"]]
        if snap["global"] != glob_now:
            out.append((name, "build inputs changed (Cargo files, toolchain)"))
            continue
        if sha(f"levels/{level}.json") != r["level_file"] and physics_of(level) != r["physics"]:
            out.append((name, "the level's physics changed"))
            continue
        if name.startswith("golden::") and golden.get(level) != r["golden"]:
            out.append((name, "its golden entry changed"))
            continue
        d = diff(r["snapshot"])
        if d["reach"] is None:
            out.append((name, "declarations changed (not followed): " + listed(d["decl"])))
            continue
        if r.get("files") is None or r.get("cov_snapshot") != r["snapshot"]:
            # Coverage older than the verdict: any change to the engine may concern it.
            if d["decl"] or d["bodies"]:
                out.append((name, "coverage to refresh, and the engine changed: " + listed(d["decl"] + d["bodies"])))
            continue
        hit = [f for f in d["reach"] if f in r["files"]]
        if hit:
            out.append((name, f"declarations changed ({listed(d['names'])}), named in files it executed: "
                        + listed(hit)))
            continue
        hit = [f for f in d["bodies"] if f in r["files"]]
        if hit:
            out.append((name, "executed code changed: " + listed(hit)))
    if len(item_cache()) != cached:
        save_item_cache()
    return out


def listed(files):
    more = f" and {len(files) - 3} more" if len(files) > 3 else ""
    return ", ".join(files[:3]) + more


def renamed(gone, names):
    """The listed test a record of `gone` belongs to after the curriculum renumbered its level
    (`check::NN_slug` → `check::MM_slug`, the one listed test of that check and slug), or None."""
    check, _, level = gone.partition("::")
    _, sep, slug = level.partition("_")
    if not sep:
        return None
    matches = [n for n in names
               if n.partition("::")[0] == check and n.partition("::")[2].partition("_")[2] == slug]
    return matches[0] if len(matches) == 1 else None


def all_tests(records, program):
    """Every heavy test the program lists. A record of a test no longer listed moves to its
    level's new name when the curriculum renumbered the level (`renamed`: its times keep the
    estimates and hang limits; its inputs' hashes still decide what it selects), else is
    dropped. (Until 2026-11-04 every one was dropped: a level inserted before twelve others
    left their tests without times, and a metal level's `repeated::`, guessed at 120 s, was
    killed as hung at 600 s.)"""
    names = program.tests()
    listed = set(names)
    for gone in sorted(set(records["tests"]) - listed):
        new = renamed(gone, names)
        if new is not None and new not in records["tests"]:
            records["tests"][new] = records["tests"][gone]
        del records["tests"][gone]
    return names


# Checks whose coverage is another check's of the same level: `repeated::` computes
# `golden::`'s hash twice in one process, the same engine code on the same level (the runs
# are deterministic: the same path), so it executes exactly the files `golden::` does. Its
# verdict needs a run (the plain program's); its coverage needs none. The metal tubes'
# `repeated::` took 34 minutes and more on one instrumented thread.
DERIVED = {"repeated": "golden"}


def source_of(name):
    """The test whose coverage `name` takes, or None."""
    check, level = name.split("::", 1)
    return f"{DERIVED[check]}::{level}" if check in DERIVED else None


def derive_coverage(records, snap_id, names):
    """Each derived test among `names` takes its source's coverage where both were given at
    `snap_id`; the names left (their source's coverage is not current) are returned."""
    rest = []
    for n in names:
        r, src = records["tests"].get(n), records["tests"].get(source_of(n))
        if r and src and r.get("snapshot") == snap_id and src.get("cov_snapshot") == snap_id \
                and src.get("files") is not None:
            r.update({"files": list(src["files"]), "cov_snapshot": snap_id, "derived_from": source_of(n),
                      "cov_level": src.get("cov_level")})
        else:
            rest.append(n)
    save_records(records)
    return rest


def take_coverage(chosen, exe, records, snap_id, jobs):
    """The coverage of `chosen` [(test, why)]: the derived tests' from their sources, the
    others' by instrumented runs, the longest first. The failed tests' names."""
    direct = [(n, why) for n, why in chosen if source_of(n) is None]
    derived = [n for n, _ in chosen if source_of(n) is not None]
    direct.sort(key=lambda t: -expected_seconds(t[0], records["tests"].get(t[0]), records["tests"]))
    print(f"[affected] coverage of {len(direct)} tests, the longest first"
          + (f" ({len(derived)} more take their source's)" if derived else ""), flush=True)
    # One rayon thread per test, as many tests as threads: the coverage counters are memory
    # shared by a process's threads, and threads contending for them ran a tube level slower
    # at 4 threads (23 s) than at 1 (14 s; plain build: 5.8 s at 1 thread, 1.6 s at 16).
    failed = run_tests(direct, exe, records, snap_id, coverage=True, jobs=jobs, threads=1)
    rest = derive_coverage(records, snap_id, derived)
    if rest:
        print(f"[affected] {len(rest)} whose source's coverage is not current: run instrumented", flush=True)
        failed += run_tests([(n, "coverage") for n in rest], exe, records, snap_id, coverage=True,
                            jobs=jobs, threads=1)
    return failed


def stale(records):
    """The tests whose coverage is older than their verdict (or missing)."""
    return sorted(n for n, r in records["tests"].items()
                  if r.get("files") is None or r.get("cov_snapshot") != r["snapshot"])


def carry_coverage(records, snap_id, names):
    """Moves to `snap_id` (the working tree's state) the coverage of each test of `names`
    whose verdict was given there and whose older coverage still holds: the runs are
    deterministic, so a test executes the same files as long as none of them changed (its
    code, or a declaration named in it: `changes`), nor its level's file, nor the build's
    inputs. No instrumented run. (Until 2026-11-27 every test run went on to an instrumented
    run, hours for the metal levels, whatever had changed.) The names carried."""
    now = records["snapshots"][snap_id]["universe"]
    diffs: dict = {}
    carried = []
    for n in names:
        r = records["tests"].get(n)
        if not r or r.get("result") != "ok" or r.get("snapshot") != snap_id or r.get("files") is None:
            continue
        c = r.get("cov_snapshot")
        if c == snap_id or c not in records["snapshots"]:
            continue
        if records["snapshots"][c]["global"] != records["snapshots"][snap_id]["global"]:
            continue
        if r.get("cov_level") is None or r.get("cov_level") != r.get("level_file"):
            continue
        if c not in diffs:
            diffs[c] = changes(records["snapshots"][c]["universe"], now)
        d = diffs[c]
        if d["reach"] is None or not set(d["reach"] + d["bodies"]).isdisjoint(r["files"]):
            continue
        r.update({"cov_snapshot": snap_id, "cov_carried_from": c})
        carried.append(n)
    return carried


# The instrumented program on one thread (as many tests at once as the machine has threads)
# against the plain one on four, measured over the records of 2026-11-03 (66 tests whose
# plain run took over 2 s): 4 to 32, alike within a level (its `golden::` and `reference::`
# within 15 %), not by its kind: the metal tubes 17 to 32, the vacuum tubes mostly 5 to 8 but
# the ion diode 31. A first guess of 10 left Lock-in Hall's tests (27) at two-thirds of
# their hang limit. The highest measured stands for a level with none yet.
SLOWDOWN_MAX = 32.0


def slowdown(level, tests):
    """The instrumented program's slowdown on `level`: the highest ratio among its tests'
    records (`tests`) with both times, the plain run over 2 s (a shorter one, or one that
    took a pass record, is no measure), else `SLOWDOWN_MAX`."""
    ratios = [r["seconds_cov"] / r["seconds"] for n, r in (tests or {}).items()
              if n.split("::", 1)[1] == level and r.get("seconds_cov") and (r.get("seconds") or 0) > 2]
    return max(ratios, default=SLOWDOWN_MAX)


def plain_seconds(name, r, tests=None):
    """A test's time in the plain program as a computation: its last plain run's (0 without
    one). A plain `golden::` run may take the hash `UPDATE_GOLDEN` recorded (`TestPasses`)
    and last 0.2 s where the instrumented one, which computes (`EM_TEST_FULL`), lasts half an
    hour (the refresh of 2026-11-03 killed `golden::125_self_inductance` as hung at its 600 s
    limit): its time is taken as at least half its level's `repeated::` (`tests`: the
    records), which computes the same hash twice. And a `repeated::` run without a record of its
    own takes at least twice its level's `golden::` (2026-11-04: a level's renumbering left
    Wheatstone bridge's `repeated::` without one, guessed at 120 s, and its 700 s run was
    killed as hung at 600)."""
    check, level = name.split("::", 1)
    plain = (r or {}).get("seconds") or 0.0
    sibling = lambda other: ((tests or {}).get(f"{other}::{level}") or {}).get("seconds") or 0.0  # noqa: E731
    if check == "golden":
        plain = max(plain, sibling("repeated") / 2)
    elif check == "repeated" and not plain:
        plain = 2.0 * sibling("golden")
    return plain


def expected_seconds(name, r, tests=None):
    """A test's expected time in the instrumented program on one thread, for ordering the
    longest first and its hang limit (four times it): its last such run, else its plain run
    (`plain_seconds`) times its level's slowdown (`slowdown`), else a guess by its level's
    kind and its check."""
    if r and r.get("seconds_cov"):
        return r["seconds_cov"]
    check, level = name.split("::", 1)
    plain = plain_seconds(name, r, tests)
    if plain:
        return slowdown(level, tests) * plain
    try:
        with open(os.path.join(ROOT, "levels", f"{level}.json"), encoding="utf-8") as f:
            lvl = json.load(f)
    except OSError:
        return 0.0
    tube = lvl.get("tube") or {}
    kind = 600 if tube.get("metals") else 60 if tube else 30 if any(s.get("beam") for s in lvl.get("shots", [])) else 5
    return kind * {"repeated": 2, "radiation": 0.2}.get(check, 1)


def snapshot_id(state):
    return hashlib.sha256(json.dumps(state, sort_keys=True).encode()).hexdigest()[:16]


def snapshot_now(records, before):
    snap_id = snapshot_id(before)
    records["snapshots"].setdefault(snap_id, {"universe": before, "global": global_inputs()})
    remember(before)
    return snap_id


def remember(state):
    """Every file of `state` (the working tree's) into the item cache: a later change is
    compared with the version a record was taken at, committed or not."""
    cache = item_cache()
    n = len(cache)
    for p, (h, _) in state.items():
        if h not in cache:
            text = current_text(p)
            if text is not None and code_hash(text) == h:
                cache[h] = summary(text)
    if len(cache) != n:
        save_item_cache()


def run_tests(chosen, exe, records, snap_id, coverage, jobs, threads):
    """Runs `chosen` [(test, why)] in `exe` through `scripts/runner.py`, `jobs` at a time, each
    its own process on `threads` rayon threads, and records each as it finishes: its verdict
    (and, with `coverage`, the files it executed). The job is `affected-verdicts` or
    `affected-coverage`: `python scripts/runner.py ctl <job> skip <test>` (or pause, resume,
    stop, jobs N) while it runs. A test that runs four times its expected time (ten minutes at
    least) is killed as hung; a skipped or interrupted one keeps its old record (so it stays
    selected); a timeout counts as a failure. The failed tests' names."""
    import runner  # noqa: E402 (a sibling script)
    golden = golden_entries()
    failed = []
    whys = dict(chosen)
    job = "affected-coverage" if coverage else "affected-verdicts"
    items = []
    for name, _ in chosen:
        r = records["tests"].get(name)
        # Without any record, the plain estimate is the guess by kind itself: it also sets the
        # hang limit (four times it). A tenth of it (until 2026-11-27) gave a new metal level's
        # `repeated::` 120 s and so the 600 s floor, and Thermal noise's, twice its `golden::`'s
        # 552 s, was killed as hung.
        estimate = expected_seconds(name, r, records["tests"]) if coverage \
            else (plain_seconds(name, r, records["tests"]) or expected_seconds(name, r, records["tests"]))
        d = os.path.join(PROF, name.replace(":", "_"))
        items.append(runner.Item(
            id=name, estimate=estimate,
            cmd=[sys.executable, os.path.abspath(__file__), "_item", exe, name, d, "1" if coverage else "0"],
            env={"RAYON_NUM_THREADS": str(threads)}))

    def on_done(item, status, seconds, output):
        name = item.id
        if status in (runner.SKIPPED, runner.INTERRUPTED):
            return "its record kept"
        d = os.path.join(PROF, name.replace(":", "_"))
        try:
            with open(os.path.join(d, "result.json"), encoding="utf-8") as f:
                result = json.load(f)
        except (OSError, json.JSONDecodeError):
            result = {"ok": False, "files": None}
        shutil.rmtree(d, ignore_errors=True)
        ok = status == runner.OK and result["ok"]
        files = result["files"]
        level = level_of(name)
        rec = records["tests"].get(name) or {}
        was_ok = rec.get("result") == "ok" and rec.get("snapshot") == snap_id
        rec.update({"snapshot": snap_id, "result": "ok" if ok else ("timeout" if status == runner.TIMEOUT else "failed"),
                    "level_file": sha(f"levels/{level}.json"), "physics": None,
                    "golden": golden.get(level) if name.startswith("golden::") else None,
                    "why": whys[name], "when": datetime.datetime.now().isoformat(timespec="seconds")})
        rec.setdefault("files", None)
        if coverage and ok:
            rec.update({"files": files, "cov_snapshot": snap_id, "seconds_cov": round(seconds, 1),
                        "cov_level": sha(f"levels/{level}.json")})
        elif not coverage and "passed before" not in output:
            # A pass record taken ("passed before") is no measure of the computation's time.
            rec["seconds"] = round(seconds, 1)
        records["tests"][name] = rec
        save_records(records)
        if not ok:
            failed.append(name)
            notes = [l for l in output.splitlines() if "panicked" in l or "assert" in l or "FAILED" in l][:8]
            if was_ok and coverage and status != runner.TIMEOUT:
                notes.insert(0, f"{name} passed in the plain program and failed instrumented: "
                                "a result that depends on the build")
            print("\n".join("    " + l for l in notes), flush=True)
            return "FAILED"
        return f"{len(files)} files" if coverage and files is not None else ""

    results = runner.Runner(job, items, jobs=jobs, on_done=on_done, ledger=False, timeout_factor=4.0,
                            min_timeout=600.0).run()
    if any(s == runner.INTERRUPTED for s in results.values()):
        # Stopped (a hang, or `ctl stop`): what finished is recorded; the rest waits for the fix.
        sys.exit(f"[affected] {job} stopped: see `python scripts/runner.py state {job}`; "
                 "fix, then run again (what passed with unchanged inputs is not rerun)")
    return failed


def item_main(exe, name, d, coverage):
    """One test as the runner's item (`_item`): the test in its own process, and with coverage
    its profile merged and exported here, in parallel with the others; the outcome in
    `<d>/result.json`. Exits as the test did."""
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    # One profile per process (`%p`; the merge pool `%m` writes nothing on Windows).
    env = dict(os.environ, LLVM_PROFILE_FILE=os.path.join(d, "%p.profraw"))
    if coverage:
        env["EM_TEST_FULL"] = "1"  # computed, not taken from a pass record: coverage sees it
    r = subprocess.run([exe, "--ignored", "--exact", name, "--test-threads", "1"], cwd=ROOT, env=env,
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    sys.stdout.write(r.stdout + r.stderr)
    ok = r.returncode == 0 and "1 passed" in r.stdout
    files = None
    if coverage and ok:
        raws = glob.glob(os.path.join(d, "*.profraw"))
        if not raws:
            print(f"{name}: the instrumented run wrote no profile")
            ok = False
        else:
            merged = os.path.join(d, "t.profdata")
            subprocess.run([llvm_tool("llvm-profdata"), "merge", "-sparse", *raws, "-o", merged],
                           check=True, capture_output=True)
            export = subprocess.run([llvm_tool("llvm-cov"), "export", "-summary-only",
                                     f"-instr-profile={merged}", exe],
                                    capture_output=True, text=True, check=True).stdout
            files = sorted(p for f in json.loads(export)["data"][0]["files"]
                           if (p := rel(f["filename"])) is not None and f["summary"]["regions"]["covered"] > 0)
    for raw in glob.glob(os.path.join(d, "*.prof*")):
        os.remove(raw)
    with open(os.path.join(d, "result.json"), "w", encoding="utf-8") as f:
        json.dump({"ok": ok, "files": files}, f)
    return 0 if ok else 1


def fill_physics(records, program):
    """The levels' physics hashes, asked of the program once (one run of it)."""
    physics = program.physics()
    for name, r in records["tests"].items():
        if r.get("physics") is None:
            r["physics"] = physics.get(level_of(name))
    save_records(records)


def run(args):
    records = load_records()
    before = universe()
    inst = Program()
    inst.get()
    if universe() != before:
        raise SystemExit("engine files changed during the build: run again")
    names = all_tests(records, inst)
    chosen = [(n, "--all") for n in names] if args.all else select(records, inst, names)
    if args.filter:
        chosen = [(n, why) for n, why in chosen if args.filter in n]
    if args.part:
        # Interleaved over the full sorted list (not the selection, which shrinks as a run
        # goes): an interrupted chunk, run again, takes the same tests.
        k, n = (int(x) for x in args.part.split("/"))
        index = {name: i for i, name in enumerate(sorted(names))}
        chosen = [(t, why) for t, why in chosen if index[t] % n == k - 1]
    print(f"[affected] {len(chosen)} of {len(names)} heavy tests selected", flush=True)
    snap_id = snapshot_now(records, before)
    failed = []
    # The verdicts with the plain program: all of them, or with --coverage-only those of the
    # tests whose coverage is another's (they need no instrumented run).
    plain_ones = [t for t in chosen if not args.coverage_only or source_of(t[0]) is not None]
    if plain_ones:
        plain = build(instrumented=False)
        if universe() != before:
            raise SystemExit("engine files changed during the build: run again")
        # The plain program as it runs these tests itself: four at a time on four threads each.
        cpus = os.cpu_count() or 4
        failed = run_tests(plain_ones, plain, records, snap_id, coverage=False, jobs=4,
                           threads=max(1, cpus // 4))
    if universe() == before:
        carried = carry_coverage(records, snap_id, [n for n, _ in chosen])
        if carried:
            save_records(records)
            print(f"[affected] coverage of {len(carried)} carried over (nothing they executed changed)", flush=True)
    if not args.no_coverage:
        todo = [(n, why) for n, why in chosen if n not in failed]
        # Coverage is still needed where it is older than the verdict just given.
        todo = [(n, why) for n, why in todo
                if records["tests"].get(n, {}).get("cov_snapshot") != snap_id]
        failed += take_coverage(todo, inst.get(), records, snap_id, args.jobs)
    fill_physics(records, inst)
    left = stale(records)
    print(f"[affected] {len(chosen) - len(set(failed))} ok, {len(set(failed))} failed"
          + (": " + ", ".join(sorted(set(failed))) if failed else "")
          + (f"; coverage to refresh: {len(left)} (python scripts/affected.py refresh)" if left else ""),
          flush=True)
    return 1 if failed else 0


def refresh(args):
    records = load_records()
    before = universe()
    inst = Program()
    inst.get()
    if universe() != before:
        raise SystemExit("engine files changed during the build: run again")
    all_tests(records, inst)
    snap_id = snapshot_now(records, before)
    carried = carry_coverage(records, snap_id, stale(records))
    if carried:
        save_records(records)
        print(f"[affected] coverage of {len(carried)} carried over (nothing they executed changed)", flush=True)
    # Coverage taken now stands for the verdict's state only if nothing changed since.
    todo = [n for n in stale(records) if records["tests"][n]["snapshot"] == snap_id]
    skipped = len(stale(records)) - len(todo)
    if skipped:
        print(f"[affected] {skipped} tests changed since their verdict: `run` them", flush=True)
    failed = take_coverage([(n, "refresh") for n in todo], inst.get(), records, snap_id, args.jobs)
    fill_physics(records, inst)
    return 1 if failed else 0


def changed_files(base):
    diff = subprocess.run(["git", "diff", "--name-only", base], cwd=ROOT, capture_output=True,
                          text=True).stdout.split()
    new = subprocess.run(["git", "ls-files", "--others", "--exclude-standard"], cwd=ROOT,
                         capture_output=True, text=True).stdout.split()
    return sorted(set(diff) | set(new))


def summarize(selected):
    """Selected tests grouped by check: `golden:: 109_ohms_law, 122_inverter`."""
    by = {}
    for name, _ in selected:
        check, level = name.split("::", 1)
        by.setdefault(check, []).append(level)
    return [f"  {c}:: {len(ls)}: " + ", ".join(ls[:12]) + (" ..." if len(ls) > 12 else "")
            for c, ls in sorted(by.items())]


def status(args):
    records = load_records()
    program = Program(fresh=False)
    names = program.tests()
    selected = select(records, program, names)
    print(f"{len(selected)} of {len(names)} heavy tests selected ({len(records['tests'])} recorded)")
    reasons = {}
    for name, why in selected:
        reasons.setdefault(why, []).append(name)
    for why, names in sorted(reasons.items(), key=lambda kv: -len(kv[1])):
        print(f"- {why}: {len(names)}")
    print("\n".join(summarize(selected)))
    left = stale(records)
    if left:
        snap = snapshot_id(universe())
        carry = carry_coverage(copy.deepcopy(records), snap, left) if snap in records["snapshots"] else []
        print(f"coverage to refresh: {len(left)}"
              + (f", {len(carry)} of them carried over without a run" if carry else "")
              + " (python scripts/affected.py refresh)")
    return 0


def note(args):
    files = changed_files(args.base)
    records = load_records()
    program = Program(fresh=False)
    names = program.tests()
    selected = select(records, program, names)
    crates = sorted({c for f in files if f.startswith("crates/")
                     for c in DEPENDENTS.get(f.split("/")[1], [f.split("/")[1]])})
    lines = [f"Affected (scripts/affected.py, against {args.base}):",
             f"- files changed: {len(files)}" + (": " + ", ".join(files[:8]) + (" ..." if len(files) > 8 else "")
                                                if files else ""),
             "- fast tier: " + (", ".join(crates) if crates else "no crate's code") + " (cargo test --workspace)"]
    if selected:
        lines.append(f"- heavy tests selected: {len(selected)} of {len(names)}")
        lines += summarize(selected)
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
    if len(sys.argv) == 6 and sys.argv[1] == "_item":
        sys.exit(item_main(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5] == "1"))
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("status")
    s.add_argument("--base", default="HEAD")
    r = sub.add_parser("run")
    r.add_argument("--all", action="store_true")
    r.add_argument("--filter")
    r.add_argument("--part")
    r.add_argument("--no-coverage", action="store_true")
    r.add_argument("--coverage-only", action="store_true")
    f = sub.add_parser("refresh")
    f.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    r.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    n = sub.add_parser("note")
    n.add_argument("--base", default="HEAD")
    args = ap.parse_args()
    for f in glob.glob(os.path.join(PROF, "discard-*.profraw")) + glob.glob(os.path.join(PROF, "build-*.profraw")):
        try:
            os.remove(f)
        except OSError:
            pass
    sys.exit({"status": status, "run": run, "refresh": refresh, "note": note}[args.cmd](args))


if __name__ == "__main__":
    main()
