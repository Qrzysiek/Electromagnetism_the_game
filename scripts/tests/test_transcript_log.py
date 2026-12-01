"""The chain's log (DEC-59): a transcript rendered as Markdown, and the hooks that append it."""
from __future__ import annotations

import io
import json
import os
import time
from pathlib import Path
from typing import Any

import transcript_log as tl
from hooks import relay


def line(**d: Any) -> str:
    return json.dumps(d)


def assistant(mid: str, block: dict[str, Any], read: int = 100, write: int = 10, out: int = 5) -> str:
    usage = {"input_tokens": 1, "cache_read_input_tokens": read,
             "cache_creation_input_tokens": write, "output_tokens": out}
    return line(type="assistant", timestamp="2026-12-01T16:01:00Z",
                message={"id": mid, "model": "m", "role": "assistant", "content": [block], "usage": usage})


TRANSCRIPT = [
    line(type="user", timestamp="2026-12-01T16:00:00Z", message={"role": "user", "content":
         "<system-reminder>injected rules</system-reminder>\nChain toy, part 1: do it"}),
    line(type="user", isMeta=True, message={"role": "user", "content": "meta text"}),
    line(type="attachment", attachment={"type": "date"}),
    assistant("msg1", {"type": "thinking", "thinking": "secret"}),
    assistant("msg1", {"type": "text", "text": "Writing the file."}),
    assistant("msg1", {"type": "tool_use", "id": "t1", "name": "Bash",
                       "input": {"command": "echo ```hi```", "description": "Say hi"}}),
    line(type="user", message={"role": "user", "content": [
        {"type": "tool_result", "tool_use_id": "t1", "is_error": True,
         "content": "\n".join(f"row {i}" for i in range(30))}]}),
    assistant("msg2", {"type": "text", "text": "status: continue"}, read=300, write=20, out=7),
    "not json",
]


def test_cut_keeps_the_first_lines_and_counts_the_rest() -> None:
    text = "\n".join(str(i) for i in range(25))
    got = tl.cut(text, 20)
    assert got.split("\n")[:20] == [str(i) for i in range(20)]
    assert got.endswith("… (5 more lines)")
    assert tl.cut("x" * 300, 1, width=10) == "x" * 10 + " …"


def test_a_fence_is_longer_than_the_backticks_inside() -> None:
    assert tl.fenced("a ```` b").startswith("`````\n")
    assert tl.fenced("plain", "sh").startswith("```sh\n")


def test_a_prompt_loses_its_reminders_and_a_command_shows_as_typed() -> None:
    assert tl.prompt_text("<system-reminder>x\ny</system-reminder>\nhello") == "hello"
    cmd = "<command-name>/clear</command-name>\n<command-message>clear</command-message>\n<command-args></command-args>"
    assert tl.prompt_text(cmd) == "/clear"
    assert tl.prompt_text("<local-command-caveat>The command below</local-command-caveat>") is None
    assert tl.prompt_text([{"type": "tool_result", "tool_use_id": "t", "content": "x"}]) is None
    assert tl.prompt_text([{"type": "text", "text": "a part's prompt"}]) == "a part's prompt"


def test_inputs_are_summarized() -> None:
    assert "(−2/+1 lines)" in tl.summarize_input("Edit", {"file_path": "f", "old_string": "a\nb", "new_string": "c"})
    assert tl.summarize_input("Read", {"file_path": "f", "limit": 5}) == "`f` (limit=5)"
    report = tl.summarize_input("SubagentHandback", {"message": "w " * 400 + "\nstatus: continue"})
    assert report.startswith("(the report)\n```text\n") and "status: continue" in report and " …" not in report
    long = tl.summarize_input("Other", {"x": "y" * 400})
    assert len(long) < 320 and long.endswith(" …`")


def test_a_transcript_renders_prompts_text_calls_and_results() -> None:
    md = tl.render(TRANSCRIPT, "Part 1")
    assert md.startswith("## Part 1 · 2026-12-01 16:00 – 16:01 UTC\n")
    assert "Chain toy, part 1: do it" in md and "injected rules" not in md
    assert "meta text" not in md and "secret" not in md
    assert "Writing the file." in md and "→ **Bash** Say hi" in md
    assert "````sh\necho ```hi```\n````" in md
    assert "← Bash (error):" in md and "row 19" in md and "row 20" not in md
    assert "… (10 more lines)" in md
    assert md.index("Writing the file.") < md.index("→ **Bash**") < md.index("← Bash") < md.index("status: continue")
    # msg1's three lines carry one usage: counted once; the context is the last call's
    assert "2 API calls (m): context at the end 321; cache read 400, written 30, uncached 2; output 12" in md


def write_transcript(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(TRANSCRIPT) + "\n", encoding="utf-8")
    return path


def checkout(tmp: Path) -> Path:
    root = tmp / "repo"
    (root / "docs").mkdir(parents=True)
    (root / "scripts").mkdir()
    (root / "scripts" / "transcript_log.py").write_text("", encoding="utf-8")
    (root / "docs" / "HANDOFF.md").write_text(
        "# Handoff\n\nintro\n\n## Start here (today)\n\nstep 1\n\n## Older\n\nold\n", encoding="utf-8")
    return root


def test_the_start_section_runs_to_the_next_heading() -> None:
    assert relay.start_section("# H\n## Start here: x\na\n### sub\nb\n## Next\nc") == "## Start here: x\na\n### sub\nb\n"
    assert relay.start_section("# H\n## Other\n") == ""


def test_the_checkout_is_found_up_from_the_cwd(tmp_path: Path) -> None:
    root = checkout(tmp_path)
    (root / "crates" / "x").mkdir(parents=True)
    assert relay.checkout(str(root / "crates" / "x")) == root
    assert relay.checkout(None) == relay.HERE


def test_a_finished_subagent_is_appended_with_its_description(tmp_path: Path) -> None:
    root = checkout(tmp_path)
    session = tmp_path / "s.jsonl"
    sub = session.with_suffix("") / "subagents"
    old = write_transcript(sub / "agent-old.jsonl")
    new = write_transcript(sub / "agent-new.jsonl")
    (sub / "agent-new.meta.json").write_text(json.dumps({"agentType": "general-purpose", "description": "Toy part 1"}))
    past = time.time() - 100
    os.utime(old, (past, past))
    # no agent_transcript_path: the newest under the session's subagents/ folder
    relay.handle("subagent-stop", {"cwd": str(root), "transcript_path": str(session)}, io.StringIO())
    log = tl.log_path(root).read_text(encoding="utf-8")
    assert log.startswith("## Subagent general-purpose: Toy part 1 (new) · ")
    # the path the hook gives wins
    relay.handle("subagent-stop", {"cwd": str(root), "agent_id": "a1", "agent_type": "Explore",
                                   "agent_transcript_path": str(old), "transcript_path": str(session)}, io.StringIO())
    assert "## Subagent Explore (a1) · " in tl.log_path(root).read_text(encoding="utf-8")


def test_a_session_is_logged_and_the_handoff_printed_only_on_clear(tmp_path: Path) -> None:
    root = checkout(tmp_path)
    session = write_transcript(tmp_path / "abcdef1234.jsonl")
    base = {"cwd": str(root), "session_id": "abcdef1234", "transcript_path": str(session)}
    relay.handle("session-end", {**base, "reason": "logout"}, io.StringIO())
    assert not tl.log_path(root).exists()
    relay.handle("session-end", {**base, "reason": "clear"}, io.StringIO())
    assert tl.log_path(root).read_text(encoding="utf-8").startswith("## Session abcdef12 (cleared) · ")
    out = io.StringIO()
    relay.handle("session-start", {**base, "source": "startup"}, out)
    assert out.getvalue() == ""
    relay.handle("session-start", {**base, "source": "clear"}, out)
    printed = out.getvalue()
    assert "## Start here (today)\n\nstep 1\n" in printed and "## Older" not in printed


def test_a_hook_never_fails_the_session(tmp_path: Path, monkeypatch: Any) -> None:
    monkeypatch.setattr(relay, "HERE", tmp_path)
    monkeypatch.setattr("sys.stdin", io.TextIOWrapper(io.BytesIO(b"{not json")))
    assert relay.main(["subagent-stop"]) == 0
    assert "JSONDecodeError" in (tmp_path / "target" / "relay" / "hook-errors.log").read_text(encoding="utf-8")
