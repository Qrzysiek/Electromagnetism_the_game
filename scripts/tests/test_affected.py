"""affected.py's view of Rust source and its helpers (DEC-16, DEC-50): which changes are code
the heavy tests' program compiles (they select every heavy test) and which are not (comments,
layout, unit tests: none). A change counted as no code would let the tests it affects go
unrun."""
import os

import affected

BASE = """
pub const LIMIT: f64 = 2e5;
/// Doc.
pub fn step(x: f64) -> f64 {
    let y = x * 2.0; // a comment
    if y > LIMIT { y } else { x }
}
impl Shape for f64 { fn area(&self) -> f64 { *self * *self } }
#[cfg(test)]
mod tests {
    #[test]
    fn t() { assert_eq!(super::step(1.0), 2.0); }
}
"""


def live(text):
    return affected.live(text)


def test_a_body_or_a_declaration_is_code():
    for old, new in [("x * 2.0", "x * 3.0"), ("2e5", "3e5"), ("pub fn step(x: f64)", "pub fn step(x: f32)"),
                     ("*self * *self", "*self + *self")]:
        assert live(BASE.replace(old, new)) != live(BASE), old


def test_comments_and_layout_change_nothing():
    changed = BASE.replace("// a comment", "// another comment").replace("/// Doc.", "/// Docs.")
    changed = changed.replace("let y = x * 2.0;", "let  y  =  x*2.0 ;")
    assert live(changed) == live(BASE)


def test_unit_tests_are_not_code():
    assert "tests" not in live(BASE).split()
    assert live(BASE.replace("2.0); }", "4.0); }")) == live(BASE)
    # With other attributes, as a file module, and inside an impl block.
    text = "fn a() {}\n#[cfg(test)]\n#[allow(dead_code)]\nmod checks;\nconst K: u8 = 1;"
    assert live(text) == live("fn a() {}\nconst K: u8 = 1;")
    text = "impl X { fn a() {} #[cfg(test)] fn helper() -> u8 { 1 } fn b() {} }"
    assert live(text) == live("impl X { fn a() {} fn b() {} }")
    # Another `cfg` is code.
    assert "feature" in live('#[cfg(feature = "x")]\nmod extra { }')


def test_braces_in_strings_and_chars_do_not_end_a_test_module():
    text = 'const A: u8 = 1;\n#[cfg(test)]\nmod t { fn f() { let s = "}}{"; let c = \'}\'; } }\nconst B: u8 = 2;'
    assert live(text) == live("const A: u8 = 1;\nconst B: u8 = 2;")


def test_lifetimes_are_not_chars():
    text = "fn f<'a>(x: &'a str) -> &'a str { x }\nconst K: u8 = 1;"
    assert affected.tokens(text).count("'a") == 3


def test_nested_block_comments_are_skipped():
    text = "/* outer /* inner */ still a comment */ const K: u8 = 1;"
    assert affected.tokens(text) == ["const", "K", ":", "u8", "=", "1", ";"]


def test_the_engines_files_parse():
    # Every engine file tokenizes; its unit tests' modules are not engine files.
    files = affected.engine_files()
    assert affected.TEST_FILE in files and len(files) > 20
    test_only = affected.test_only_files()
    assert "crates/level/src/tests.rs" in test_only
    assert "crates/level/src/tube/tests.rs" in test_only
    assert not test_only & set(files)


def test_records_are_shared_by_every_checkout(monkeypatch):
    """The records live in the main checkout, whichever checkout (a worktree too) runs: the
    one whose `.git` is a directory, not a worktree's `.git` file; `EM_AFFECTED_RECORDS`
    names another file."""
    monkeypatch.setenv("EM_AFFECTED_RECORDS", "elsewhere.json")
    assert affected.shared_records() == "elsewhere.json"
    monkeypatch.delenv("EM_AFFECTED_RECORDS")
    path = os.path.normpath(affected.shared_records())
    assert path.endswith(os.path.join("target", "affected", "verdicts.json"))
    main = os.path.dirname(os.path.dirname(os.path.dirname(path)))
    assert os.path.isdir(os.path.join(main, ".git")), main


def test_renumbered_levels_keep_their_records():
    """When the curriculum renumbers a level its test's record follows it by its slug (its
    time keeps the estimate and the hang limit); a record with no listed test of its slug is
    dropped, and one never overwrites a record the new name already has."""

    class Program:
        def tests(self):
            return ["level::117_bridge", "level::116_disc", "level::02_x", "level::12_x"]

    records = {"tests": {
        "level::116_bridge": {"seconds": 347.0},
        "level::09_gone": {"seconds": 1.0},
        "level::01_x": {"seconds": 2.0},
        "level::116_disc": {"seconds": 0.2},
    }}
    assert affected.all_tests(records, Program()) == Program().tests()
    assert records["tests"]["level::117_bridge"] == {"seconds": 347.0}
    assert records["tests"]["level::116_disc"] == {"seconds": 0.2}
    # Two listed tests of slug "x": ambiguous, dropped.
    assert "level::02_x" not in records["tests"] and "level::12_x" not in records["tests"]
    assert "level::09_gone" not in records["tests"] and "level::116_bridge" not in records["tests"]


def test_an_estimate_is_the_last_run_else_a_guess_by_kind():
    """A test's estimate (its order and its hang limit, four times it) is its last run's time;
    a test never run is guessed by its level's kind: a metal tube's high enough that its first
    run, twice as long when its hash is new, stays within the limit (Thermal noise's took 480 s
    four at a time; a guess of a tenth of the kind once killed a new metal level as hung)."""
    assert affected.expected_seconds("level::130_thermal_noise", {"seconds": 479.7}) == 479.7
    assert affected.expected_seconds("level::130_thermal_noise", None) == 600.0
    assert affected.expected_seconds("level::109_ohms_law", None) == 600.0
    assert affected.expected_seconds("level::108_magnetron", None) == 120.0
    assert affected.expected_seconds("level::01_first_bend", None) == 5.0
    assert 4 * affected.expected_seconds("level::130_thermal_noise", None) > 2 * 479.7


def test_the_sample_is_named_by_slug(tmp_path, monkeypatch):
    """The sample (one level per feature, which CI runs too) names levels without their
    numbers, so renumbering keeps it; a name matching no level stops the run."""
    (tmp_path / "crates" / "level" / "tests").mkdir(parents=True)
    sample = tmp_path / "crates" / "level" / "tests" / "sample.txt"
    sample.write_text("# the features\nohms_law\ninverter  # a transistor circuit\n", encoding="utf-8")
    monkeypatch.setattr(affected, "ROOT", str(tmp_path))
    names = ["level::109_ohms_law", "level::123_inverter", "level::01_first_bend"]
    assert affected.sample(names) == ["level::109_ohms_law", "level::123_inverter"]
    sample.write_text("laminations\n", encoding="utf-8")
    try:
        affected.sample(names)
        raise AssertionError("a stale sample must stop the run")
    except SystemExit as e:
        assert "laminations" in str(e)


def test_the_repositorys_sample_names_shipped_levels():
    names = [f"{affected.PREFIX}{os.path.splitext(f)[0]}" for f in os.listdir(os.path.join(affected.ROOT, "levels"))
             if f.endswith(".json") and f[0].isdigit()]
    assert len(affected.sample(names)) >= 10


def test_checks_follow_what_changed():
    """The checks a commit calls for (DEC-50): none for documents; the scripts' for Python;
    Rust's for the crates whose tests the files can affect (dependents included, the level
    files read by the level crate's and the game's tests, the build files every crate's)."""
    assert affected.checks_for(["docs/TESTING.md", "PHYSICS.md", "docs/levels/x/doc.tex"]) == ([], False)
    assert affected.checks_for(["scripts/affected.py"]) == ([], True)
    assert affected.checks_for(["prototypes/plasma/proto.py"]) == ([], False)
    assert affected.checks_for(["crates/game/src/ui/mod.rs"]) == (["game"], False)
    assert affected.checks_for(["crates/level/src/cost.rs"]) == (["game", "generator", "level"], False)
    assert affected.checks_for(["crates/physics/src/bem.rs"])[0] == ["game", "generator", "level", "physics"]
    assert affected.checks_for(["levels/109_ohms_law.json"]) == (["game", "level"], False)
    assert affected.checks_for(["Cargo.lock"])[0] == ["game", "generator", "level", "physics"]
