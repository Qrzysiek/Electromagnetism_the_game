"""affected.py's selection rules on synthetic records (DEC-16): which tests each kind of
change selects, with coverage up to date and with coverage older than the verdict."""
import hashlib

import pytest

import affected

SNAP = "s1"


@pytest.fixture(autouse=True)
def no_item_cache(monkeypatch):
    """The item cache in memory and empty, git's history out of reach: a file version the
    test does not give is unknown (its declarations' changes reach every test)."""
    monkeypatch.setattr(affected, "_known", {})
    monkeypatch.setattr(affected, "_loaded", [True])
    monkeypatch.setattr(affected, "save_item_cache", lambda: None)
    monkeypatch.setattr(affected, "git_versions", lambda p: [])
FILES = {"a.rs": ["a-code", "a-decl"], "b.rs": ["b-code", "b-decl"], "c.rs": ["c-code", "c-decl"]}


class Program:
    """The test program as the selection asks it: the tests and the levels' physics."""

    def tests(self):
        return ["golden::one", "golden::two"]

    def physics(self):
        return {"one": "p1", "two": "p2"}


def record(files, cov_snapshot=SNAP, level_file="f", physics="p1", golden="g"):
    return {"snapshot": SNAP, "cov_snapshot": cov_snapshot, "files": files, "result": "ok",
            "level_file": level_file, "physics": physics, "golden": golden}


@pytest.fixture
def tree(monkeypatch):
    """The working tree's state, as the test sets it."""
    state = {"universe": {k: list(v) for k, v in FILES.items()}, "global": "G",
             "golden": {"one": "g", "two": "g"}, "level_files": {"one": "f", "two": "f"}}
    monkeypatch.setattr(affected, "universe", lambda: state["universe"])
    monkeypatch.setattr(affected, "global_inputs", lambda: state["global"])
    monkeypatch.setattr(affected, "golden_entries", lambda: state["golden"])
    monkeypatch.setattr(affected, "sha", lambda p: state["level_files"].get(p.split("/")[-1][:-5]))
    return state


def records(one, two):
    return {"snapshots": {SNAP: {"universe": FILES, "global": "G"}},
            "tests": {"golden::one": one, "golden::two": two}}


def selected(recs):
    return sorted(n for n, _ in affected.select(recs, Program()))


def test_nothing_changed_selects_nothing(tree):
    assert selected(records(record(["a.rs"]), record(["b.rs"], physics="p2"))) == []


def test_a_body_selects_the_tests_that_executed_its_file(tree):
    tree["universe"]["a.rs"] = ["a-code-2", "a-decl"]
    assert selected(records(record(["a.rs"]), record(["b.rs"], physics="p2"))) == ["golden::one"]


def test_a_declaration_selects_every_test(tree):
    tree["universe"]["c.rs"] = ["c-code-2", "c-decl-2"]
    assert selected(records(record(["a.rs"]), record(["b.rs"], physics="p2"))) == ["golden::one", "golden::two"]


def test_a_new_file_selects_every_test(tree):
    tree["universe"]["d.rs"] = ["d-code", "d-decl"]
    assert selected(records(record(["a.rs"]), record(["b.rs"], physics="p2"))) == ["golden::one", "golden::two"]


def test_stale_coverage_is_selected_by_any_body(tree):
    # Test two's coverage predates its verdict: a body it did not execute then may matter now.
    tree["universe"]["a.rs"] = ["a-code-2", "a-decl"]
    recs = records(record(["a.rs"]), record(["b.rs"], cov_snapshot="s0", physics="p2"))
    assert selected(recs) == ["golden::one", "golden::two"]


def test_stale_coverage_without_a_change_is_not_selected(tree):
    recs = records(record(["a.rs"]), record(None, cov_snapshot=None, physics="p2"))
    assert selected(recs) == []


def test_a_reworded_level_is_not_selected(tree):
    tree["level_files"]["one"] = "f-reworded"  # the file changed, its physics did not
    assert selected(records(record(["a.rs"]), record(["b.rs"], physics="p2"))) == []


def test_a_levels_physics_selects_its_tests(tree, monkeypatch):
    tree["level_files"]["one"] = "f-2"
    monkeypatch.setattr(Program, "physics", lambda self: {"one": "p1-changed", "two": "p2"})
    assert selected(records(record(["a.rs"]), record(["b.rs"], physics="p2"))) == ["golden::one"]


def test_a_golden_entry_selects_its_golden_test(tree):
    tree["golden"]["two"] = "g-2"
    assert selected(records(record(["a.rs"]), record(["b.rs"], physics="p2"))) == ["golden::two"]


def test_a_global_input_selects_every_test(tree):
    tree["global"] = "G-2"
    assert selected(records(record(["a.rs"]), record(["b.rs"], physics="p2"))) == ["golden::one", "golden::two"]


def test_failed_and_unrecorded_tests_are_selected(tree):
    failed = dict(record(["a.rs"]), result="failed")
    recs = records(failed, record(["b.rs"], physics="p2"))
    del recs["tests"]["golden::two"]
    assert selected(recs) == ["golden::one", "golden::two"]


def test_repeated_takes_goldens_coverage(monkeypatch):
    # repeated:: runs golden::'s computation twice: the same files (measured identical on two
    # levels); it takes them once both were given at the same snapshot.
    monkeypatch.setattr(affected, "save_records", lambda records: None)
    recs = {"snapshots": {}, "tests": {
        "golden::one": {"snapshot": "s2", "cov_snapshot": "s2", "files": ["a.rs", "b.rs"]},
        "repeated::one": {"snapshot": "s2", "cov_snapshot": "s1", "files": ["a.rs"]},
        "golden::two": {"snapshot": "s2", "cov_snapshot": "s1", "files": ["a.rs"]},
        "repeated::two": {"snapshot": "s2", "cov_snapshot": "s1", "files": None},
    }}
    rest = affected.derive_coverage(recs, "s2", ["repeated::one", "repeated::two"])
    assert recs["tests"]["repeated::one"]["files"] == ["a.rs", "b.rs"]
    assert recs["tests"]["repeated::one"]["cov_snapshot"] == "s2"
    # golden::two's coverage is older than the snapshot: repeated::two must run instrumented.
    assert rest == ["repeated::two"]
    assert affected.source_of("golden::one") is None
    assert affected.source_of("repeated::one") == "golden::one"


# The declarations item by item (2026-11-27): real Rust in each version of the files.

@pytest.fixture
def rust(monkeypatch):
    """Sets the records' version of the files (`old`) and the working tree's (`new`), as
    texts; returns the records' state (`universe`'s). The item cache stays in memory."""
    monkeypatch.setattr(affected, "_known", {})
    monkeypatch.setattr(affected, "_loaded", [True])
    monkeypatch.setattr(affected, "save_item_cache", lambda: None)
    monkeypatch.setattr(affected, "global_inputs", lambda: "G")
    monkeypatch.setattr(affected, "golden_entries", lambda: {"one": "g", "two": "g"})
    monkeypatch.setattr(affected, "sha", lambda p: "f")

    def uni(texts):
        return {p: [affected.code_hash(t), hashlib.sha256(affected.declarations(t).encode()).hexdigest()]
                for p, t in texts.items()}

    def set_versions(old, new):
        monkeypatch.setattr(affected, "current_text", lambda p: new.get(p))
        monkeypatch.setattr(affected, "git_versions", lambda p: [old[p]] if p in old else [])
        monkeypatch.setattr(affected, "universe", lambda: uni(new))
        return uni(old)
    return set_versions


def rust_records(state, one, two):
    return {"snapshots": {SNAP: {"universe": state, "global": "G"}},
            "tests": {"golden::one": one, "golden::two": two}}


COST = "pub const GOOD: f64 = 1.0;\npub struct Cost { pub n: usize }\npub fn measure() -> Cost { Cost { n: 1 } }\n"
USER = "pub fn budget() -> f64 { GOOD * 2.0 }\n"
CALLER = "pub fn report() -> usize { measure().n }\n"
OTHER = "pub fn other() -> f64 { 3.0 }\n"


def test_a_constant_selects_the_tests_that_executed_a_file_naming_it(rust):
    old = {"a.rs": COST, "b.rs": USER, "c.rs": OTHER}
    state = rust(old, dict(old, **{"a.rs": COST.replace("1.0", "2.0")}))
    # Test one executed b.rs (which names GOOD), test two only c.rs.
    assert selected(rust_records(state, record(["b.rs"]), record(["c.rs"], physics="p2"))) == ["golden::one"]


def test_a_type_reaches_through_a_function_returning_it(rust):
    # Cost gains a field: report() names neither Cost nor the field, but measure(), whose
    # signature names Cost.
    old = {"a.rs": COST, "c.rs": CALLER, "d.rs": OTHER}
    state = rust(old, dict(old, **{"a.rs": COST.replace("pub n: usize", "pub n: usize, pub tube: bool")}))
    assert selected(rust_records(state, record(["c.rs"]), record(["d.rs"], physics="p2"))) == ["golden::one"]


def test_a_new_constant_named_nowhere_else_selects_nothing(rust):
    # T2's case: constants and a field added in a file no test executed.
    old = {"a.rs": COST, "b.rs": OTHER}
    state = rust(old, dict(old, **{"a.rs": COST + "pub const LIMIT: f64 = 60.0;\n"}))
    assert selected(rust_records(state, record(["b.rs"]), record(["b.rs"], physics="p2"))) == []


def test_a_change_to_a_files_own_tests_selects_nothing(rust):
    tests = "#[cfg(test)]\nmod tests {\n    #[test]\n    fn t() { assert_eq!(super::GOOD, 1.0); }\n}\n"
    old = {"a.rs": COST}
    state = rust(old, {"a.rs": COST + tests})
    assert selected(rust_records(state, record(["a.rs"]), record(["a.rs"], physics="p2"))) == []


def test_a_public_glob_re_export_selects_every_test(rust):
    old = {"a.rs": COST, "b.rs": OTHER}
    state = rust(old, dict(old, **{"a.rs": COST + "pub use crate::b::*;\n"}))
    assert selected(rust_records(state, record(["b.rs"]), record(["b.rs"], physics="p2"))) == ["golden::one", "golden::two"]


def test_coverage_carries_over_where_nothing_it_executed_changed(rust):
    # Both tests' verdicts are at the working tree's state, their coverage at the records'
    # older one; a.rs's constant changed and test one executed a file naming it.
    old = {"a.rs": COST, "b.rs": USER, "c.rs": OTHER}
    state = rust(old, dict(old, **{"a.rs": COST.replace("1.0", "2.0")}))
    now = affected.universe()
    recs = {"snapshots": {"s0": {"universe": state, "global": "G"}, "s1": {"universe": now, "global": "G"}},
            "tests": {n: dict(record(files, cov_snapshot="s0"), snapshot="s1", cov_level="f")
                      for n, files in (("golden::one", ["b.rs"]), ("golden::two", ["c.rs"]))}}
    assert affected.carry_coverage(recs, "s1", ["golden::one", "golden::two"]) == ["golden::two"]
    assert recs["tests"]["golden::two"]["cov_snapshot"] == "s1"
    assert recs["tests"]["golden::one"]["cov_snapshot"] == "s0"


def test_coverage_does_not_carry_over_a_changed_level(rust):
    old = {"a.rs": COST}
    state = rust(old, old)
    recs = {"snapshots": {"s0": {"universe": state, "global": "G"}, "s1": {"universe": state, "global": "G"}},
            "tests": {"golden::one": dict(record(["a.rs"], cov_snapshot="s0"), snapshot="s1", cov_level="f-before")}}
    assert affected.carry_coverage(recs, "s1", ["golden::one"]) == []
