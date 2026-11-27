"""affected.py's selection rules on synthetic records (DEC-16, DEC-50): which heavy tests each
kind of change selects. The engine's code selects every test (the shared tube engine runs in
every one, DEC-50); a level's physics its test; its golden entry its test; nothing else any."""
import pytest

import affected

FILES = {"crates/level/src/a.rs": "a1", "crates/physics/src/b.rs": "b1"}


class Program:
    """The test program as the selection asks it: the tests and the levels' physics."""

    def tests(self):
        return ["level::01_one", "level::02_two"]

    def physics(self):
        return {"01_one": "p1", "02_two": "p2"}


@pytest.fixture
def tree(monkeypatch):
    """The working tree's state, as the test sets it."""
    state = {"files": dict(FILES), "global": "G", "golden": {"01_one": "g1", "02_two": "g2"},
             "level_files": {"01_one": "f1", "02_two": "f2"}}
    monkeypatch.setattr(affected, "engine_files", lambda: state["files"])
    monkeypatch.setattr(affected, "global_inputs", lambda: state["global"])
    monkeypatch.setattr(affected, "golden_entries", lambda: state["golden"])
    monkeypatch.setattr(affected, "sha", lambda p: state["level_files"].get(p.split("/")[-1][:-5]))
    return state


def record(level, **over):
    n = level[:2]
    r = {"result": "ok", "engine": affected.state_id(FILES), "global": "G", "level_file": f"f{int(n)}",
         "physics": f"p{int(n)}", "golden": f"g{int(n)}"}
    r.update(over)
    return r


def records(**over):
    return {"engines": {affected.state_id(FILES): FILES},
            "tests": {"level::01_one": record("01", **over.get("one", {})),
                      "level::02_two": record("02", **over.get("two", {}))}}


def selected(recs):
    return sorted(n for n, _ in affected.select(recs, Program()))


def test_nothing_changed_selects_nothing(tree):
    assert selected(records()) == []


def test_the_engines_code_selects_every_test_and_names_the_file(tree):
    tree["files"]["crates/level/src/a.rs"] = "a2"
    out = affected.select(records(), Program())
    assert sorted(n for n, _ in out) == ["level::01_one", "level::02_two"]
    assert all("crates/level/src/a.rs" in why for _, why in out)


def test_a_new_engine_file_selects_every_test(tree):
    tree["files"]["crates/level/src/c.rs"] = "c1"
    assert selected(records()) == ["level::01_one", "level::02_two"]


def test_comments_layout_and_unit_tests_select_nothing(tmp_path, monkeypatch):
    # The real `engine_files`, on a tree whose engine file gains a comment, spaces and a test.
    src = tmp_path / "crates" / "level" / "src"
    src.mkdir(parents=True)
    (tmp_path / "crates" / "level" / "tests").mkdir()
    (tmp_path / affected.TEST_FILE).write_text("fn main() {}\n", encoding="utf-8")
    (src / "lib.rs").write_text("pub fn f() -> u8 { 1 }\n", encoding="utf-8")
    monkeypatch.setattr(affected, "ROOT", str(tmp_path))
    monkeypatch.setattr(affected, "ENGINE", ["crates/level/src"])
    before = affected.engine_files()
    assert set(before) == {"crates/level/src/lib.rs", affected.TEST_FILE}
    (src / "lib.rs").write_text("// A comment.\npub fn f()  ->  u8 { 1 }\n#[cfg(test)]\nmod tests { fn t() {} }\n",
                                encoding="utf-8")
    assert affected.engine_files() == before
    (src / "lib.rs").write_text("pub fn f() -> u8 { 2 }\n", encoding="utf-8")
    assert affected.engine_files() != before


def test_a_reworded_level_is_not_selected(tree):
    tree["level_files"]["01_one"] = "f1-reworded"  # the file changed, its physics did not
    assert selected(records()) == []


def test_a_levels_physics_selects_its_test(tree, monkeypatch):
    tree["level_files"]["01_one"] = "f1-new"
    monkeypatch.setattr(Program, "physics", lambda self: {"01_one": "p1-new", "02_two": "p2"})
    assert selected(records()) == ["level::01_one"]


def test_a_golden_entry_selects_its_test(tree):
    tree["golden"]["02_two"] = "g2-new"
    assert selected(records()) == ["level::02_two"]


def test_a_global_input_selects_every_test(tree):
    tree["global"] = "G2"
    assert selected(records()) == ["level::01_one", "level::02_two"]


def test_failed_and_unrecorded_tests_are_selected(tree):
    recs = records(one={"result": "failed"})
    del recs["tests"]["level::02_two"]
    assert affected.select(recs, Program()) == [("level::01_one", "failed last time"),
                                                ("level::02_two", "never run")]
