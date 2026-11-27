"""affected.py's view of Rust source (DEC-16): which changes are a function's body (they
select the tests that executed the file) and which are declarations (they select every
test). A misclassified change would let a test that the change affects go unrun."""
import hashlib
import os

import affected


def decl(text):
    return affected.declarations(text)


def code(text):
    return " ".join(affected.tokens(text))


BASE = """
pub const LIMIT: f64 = 2e5;
/// Doc.
pub fn step(x: f64) -> f64 {
    let y = x * 2.0; // a comment
    if y > LIMIT { y } else { x }
}
const fn half(x: u32) -> u32 { x / 2 }
trait Shape { fn area(&self) -> f64; }
impl Shape for f64 { fn area(&self) -> f64 { *self * *self } }
"""


def test_a_body_change_keeps_the_declarations():
    changed = BASE.replace("x * 2.0", "x * 3.0")
    assert code(changed) != code(BASE)
    assert decl(changed) == decl(BASE)


def test_a_method_body_change_keeps_the_declarations():
    changed = BASE.replace("*self * *self", "*self + *self")
    assert decl(changed) == decl(BASE)


def test_a_constant_is_a_declaration():
    assert decl(BASE.replace("2e5", "3e5")) != decl(BASE)


def test_a_const_fn_body_is_a_declaration():
    # It runs at compile time, where coverage cannot see it.
    assert decl(BASE.replace("x / 2 }", "x / 3 }")) != decl(BASE)


def test_a_signature_is_a_declaration():
    assert decl(BASE.replace("pub fn step(x: f64)", "pub fn step(x: f32)")) != decl(BASE)


def test_comments_and_layout_change_nothing():
    changed = BASE.replace("// a comment", "// another comment").replace("/// Doc.", "/// Docs.")
    changed = changed.replace("let y = x * 2.0;", "let  y  =  x*2.0 ;")
    assert code(changed) == code(BASE)
    assert decl(changed) == decl(BASE)


def test_braces_in_strings_and_chars_do_not_end_a_body():
    text = 'fn f() { let s = "}}{"; let r = r#"} "{"#; let c = \'}\'; }\nconst AFTER: u8 = 1;'
    d = decl(text)
    assert "AFTER" in d and "\"}}{\"" not in d
    assert decl(text.replace("const AFTER: u8 = 1;", "const AFTER: u8 = 2;")) != d


def test_lifetimes_are_not_chars():
    text = "fn f<'a>(x: &'a str) -> &'a str { x }\nconst K: u8 = 1;"
    assert affected.tokens(text).count("'a") == 3
    assert "K" in decl(text)


def test_a_function_pointer_type_is_not_a_function():
    text = "type Op = fn(f64) -> f64;\nconst K: u8 = 1;"
    assert decl(text) == code(text)


def test_nested_block_comments_are_skipped():
    text = "/* outer /* inner */ still a comment */ const K: u8 = 1;"
    assert affected.tokens(text) == ["const", "K", ":", "u8", "=", "1", ";"]


def test_the_engines_files_parse():
    # Every engine file tokenizes and has declarations no larger than its code.
    for path, (code_hash, decl_hash) in affected.universe().items():
        text = open(f"{affected.ROOT}/{path}", encoding="utf-8").read()
        assert hashlib.sha256(code(text).encode()).hexdigest() == code_hash, path
        assert len(decl(text)) <= len(code(text)), path


def test_unit_test_modules_are_not_engine_files():
    test_only = affected.test_only_files()
    assert "crates/level/src/tests.rs" in test_only
    assert "crates/level/src/tube/tests.rs" in test_only
    assert not test_only & set(affected.universe())


def test_records_are_shared_by_every_checkout(monkeypatch):
    """The records live in the main checkout, whichever checkout (a worktree too) runs: the
    one whose `.git` is a directory, not a worktree's `.git` file; `EM_AFFECTED_RECORDS`
    names another file."""
    monkeypatch.setenv("EM_AFFECTED_RECORDS", "elsewhere.json")
    assert affected.shared_records() == "elsewhere.json"
    monkeypatch.delenv("EM_AFFECTED_RECORDS")
    path = os.path.normpath(affected.shared_records())
    assert path.endswith(os.path.join("target", "affected", "records.json"))
    main = os.path.dirname(os.path.dirname(os.path.dirname(path)))
    assert os.path.isdir(os.path.join(main, ".git")), main


def test_a_golden_estimate_counts_the_hash_it_computes():
    """An instrumented run computes (`EM_TEST_FULL`), but a plain `golden::` run may take
    a recorded hash in 0.2 s: its estimate (the hang limit's base) is at least half its
    level's `repeated::`, which computes that hash twice; a recorded instrumented time
    wins."""
    m = affected.SLOWDOWN_MAX
    tests = {"golden::125_x": {"seconds": 0.2}, "repeated::125_x": {"seconds": 255.0},
             "reference::125_x": {"seconds": 125.0}}
    assert affected.expected_seconds("golden::125_x", tests["golden::125_x"], tests) == m * 127.5
    assert affected.expected_seconds("reference::125_x", tests["reference::125_x"], tests) == m * 125.0
    tests["golden::125_x"]["seconds_cov"] = 2000.0
    assert affected.expected_seconds("golden::125_x", tests["golden::125_x"], tests) == 2000.0
    # Without the records (or a `repeated::`), its own plain time.
    assert affected.expected_seconds("golden::9_y", {"seconds": 3.0}) == m * 3.0


def test_the_slowdown_is_the_levels_own():
    """A test without an instrumented run of its own is estimated at its level's measured
    slowdown (the highest of its tests'), not the kind's: the vacuum tubes ran 5 to 8 times
    slower instrumented but the ion diode 31. A plain run of 2 s or less (or one that took
    a pass record) is no measure; a level with no measure takes the highest seen."""
    tests = {"reference::104_x": {"seconds": 50.0, "seconds_cov": 1550.0},
             "radiation::104_x": {"seconds": 20.0, "seconds_cov": 120.0},
             "golden::107_y": {"seconds": 0.2, "seconds_cov": 400.0}}
    assert affected.slowdown("104_x", tests) == 31.0
    assert affected.expected_seconds("golden::104_x", {"seconds": 50.0}, tests) == 31.0 * 50.0
    assert affected.slowdown("107_y", tests) == affected.SLOWDOWN_MAX


def test_renumbered_levels_keep_their_records():
    """When the curriculum renumbers a level its tests' records follow it by its slug (its
    times keep the estimates and hang limits); a record with no listed test of its check and
    slug is dropped, and one never overwrites a record the new name already has."""

    class Program:
        def tests(self):
            return ["golden::117_bridge", "repeated::117_bridge", "golden::116_disc",
                    "golden::02_x", "golden::12_x"]

    records = {"tests": {
        "golden::116_bridge": {"seconds": 347.0},
        "repeated::116_bridge": {"seconds": 700.0},
        "golden::09_gone": {"seconds": 1.0},
        "golden::01_x": {"seconds": 2.0},
        "golden::116_disc": {"seconds": 0.2},
    }}
    names = affected.all_tests(records, Program())
    assert names == Program().tests()
    assert records["tests"]["golden::117_bridge"] == {"seconds": 347.0}
    assert records["tests"]["repeated::117_bridge"] == {"seconds": 700.0}
    assert records["tests"]["golden::116_disc"] == {"seconds": 0.2}
    # Two listed tests of check and slug "x": ambiguous, dropped.
    assert "golden::02_x" not in records["tests"] and "golden::12_x" not in records["tests"]
    assert "golden::09_gone" not in records["tests"] and "golden::116_bridge" not in records["tests"]


def test_a_repeated_estimate_without_a_record_is_twice_its_golden():
    """A `repeated::` test without a plain run of its own is estimated at twice its level's
    `golden::` (it computes that hash twice); with one, at its own."""
    tests = {"golden::117_x": {"seconds": 347.0}}
    assert affected.plain_seconds("repeated::117_x", None, tests) == 694.0
    assert affected.plain_seconds("repeated::117_x", {"seconds": 650.0}, tests) == 650.0
    assert affected.plain_seconds("repeated::118_y", None, tests) == 0.0


# The declarations item by item (`parse`, 2026-11-27).

SAMPLE = """
use std::cell::RefCell;
use physics::zinv::{Electrode as Prism, Section};
pub const LIMIT: f64 = 2e5;
type Check = Box<dyn Fn() -> bool>;
thread_local! { static KEEP: RefCell<Option<Check>> = const { RefCell::new(None) }; }
#[derive(Clone, Debug)]
pub struct Cost<T: Into<f64>> { pub n: usize, #[serde(default)] pub(crate) part: Vec<(T, f64)> }
pub struct Wrap(pub Cost<f64>);
pub enum Kind { A, B(Cost<f64>), C { x: f64 } = 3 }
impl<T: Into<f64>> Cost<T> {
    pub const fn zero() -> usize { 0 }
    pub fn meters(&self) -> Vec<f64> { vec![self.n as f64] }
}
impl std::ops::Add for Wrap { type Output = Kind; fn add(self, _o: Wrap) -> Kind { Kind::A } }
pub trait Meter { fn load(&self) -> f64; }
#[cfg(test)]
mod tests { #[test] fn t() {} }
"""


def test_parse_names_every_item():
    items, _ = affected.parse(SAMPLE)
    for k in ("const LIMIT", "type Check", "thread_local! KEEP", "struct Cost", "struct Wrap", "enum Kind",
              "impl Cost", "impl Cost / fn zero", "impl Cost / fn meters", "impl Add for Wrap",
              "impl Add for Wrap / type Output", "impl Add for Wrap / fn add", "trait Meter",
              "trait Meter / fn load"):
        assert k in items, k
    assert not any("tests" in k or "fn t" in k for k in items)  # #[cfg(test)] is not compiled
    seeds = {k: s for k, (_, s, _) in items.items()}
    assert seeds["impl Add for Wrap / type Output"] == ["Output", "Wrap"]  # `a + b` names neither
    assert seeds["use std : : cell : : RefCell"] == []  # a private import acts in its own file only


def test_parse_follows_fields_and_variants():
    items, _ = affected.parse(SAMPLE)
    parts = {frozenset(e): m for _, _, ps in items.values() for e, m in ps}
    assert "Vec" in parts[frozenset({"part"})] and "usize" in parts[frozenset({"n"})]
    assert "Cost" in parts[frozenset({"B"})]  # Kind::B holds a Cost: a change to Cost reaches B
    assert "Electrode" in parts[frozenset({"Prism"})]  # an alias carries its original's changes


def test_hashes_follow_declarations_not_bodies_or_tests():
    items, live = affected.parse(SAMPLE)
    body, _ = affected.parse(SAMPLE.replace("vec![self.n as f64]", "vec![2.0 * self.n as f64]"))
    assert items["impl Cost / fn meters"][0] == body["impl Cost / fn meters"][0]
    const_body, _ = affected.parse(SAMPLE.replace("{ 0 }", "{ 1 }"))  # a const fn's body is a declaration
    assert items["impl Cost / fn zero"][0] != const_body["impl Cost / fn zero"][0]
    _, live_tests = affected.parse(SAMPLE.replace("fn t() {}", "fn t() { assert!(true); }"))
    assert live == live_tests
