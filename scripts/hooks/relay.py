"""The chain's hooks (DEC-59), registered in `.claude/settings.json`; stdin: the hook's JSON.

    python scripts/hooks/relay.py subagent-stop   # a finished subagent's transcript into the log
    python scripts/hooks/relay.py session-end     # a cleared session's transcript into the log
    python scripts/hooks/relay.py session-start   # after /clear: print the handoff's Start section

The log is `target/relay/<date>.md` of the checkout the session works in (`scripts/
transcript_log.py`). A hook never fails the session: an error goes to
`target/relay/hook-errors.log` and the exit code is 0 (a SubagentStop hook exiting 2 would
keep the subagent running with its stderr as an instruction).
"""
from __future__ import annotations

import datetime as dt
import json
import sys
import traceback
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import transcript_log  # noqa: E402

HERE = Path(__file__).resolve().parents[2]
START = "## Start here"


def checkout(cwd: object) -> Path:
    """The checkout the session works in: up from its cwd to a folder with the handoff and
    this tool, else the one this script belongs to."""
    if isinstance(cwd, str) and cwd:
        for d in [Path(cwd), *Path(cwd).parents]:
            if (d / "docs" / "HANDOFF.md").is_file() and (d / "scripts" / "transcript_log.py").is_file():
                return d
    return HERE


def subagent_transcript(data: dict[str, Any]) -> Path | None:
    """The finished subagent's transcript: the hook's `agent_transcript_path`, else the newest
    under the session's `subagents/` folder."""
    given = data.get("agent_transcript_path")
    if isinstance(given, str) and given and Path(given).expanduser().is_file():
        return Path(given).expanduser()
    session = data.get("transcript_path")
    if not isinstance(session, str) or not session:
        return None
    folder = Path(session).expanduser().with_suffix("") / "subagents"
    found = sorted(folder.glob("*.jsonl"), key=lambda p: p.stat().st_mtime)
    return found[-1] if found else None


def subagent_title(path: Path, data: dict[str, Any]) -> str:
    """"Subagent <type>: <description> (<id>)" from the transcript's meta file if present."""
    kind = str(data.get("agent_type") or "")
    what = ""
    meta = path.with_suffix(".meta.json")
    if meta.is_file():
        try:
            m = json.loads(meta.read_text(encoding="utf-8"))
            kind = kind or str(m.get("agentType") or "")
            what = str(m.get("description") or "")
        except (OSError, ValueError):
            pass
    ident = str(data.get("agent_id") or path.stem.removeprefix("agent-"))
    return f"Subagent {kind or '?'}{': ' + what if what else ''} ({ident})"


def start_section(handoff: str) -> str:
    """The handoff's Start section: from its "## Start here" heading to the next "## "."""
    lines = handoff.split("\n")
    begin = next((i for i, l in enumerate(lines) if l.startswith(START)), None)
    if begin is None:
        return ""
    end = next((i for i in range(begin + 1, len(lines)) if lines[i].startswith("## ")), len(lines))
    return "\n".join(lines[begin:end]).rstrip() + "\n"


def handle(event: str, data: dict[str, Any], out: Any) -> None:
    root = checkout(data.get("cwd"))
    log = transcript_log.log_path(root)
    if event == "subagent-stop":
        path = subagent_transcript(data)
        if path is not None:
            transcript_log.append(path, subagent_title(path, data), log)
    elif event == "session-end":
        path_s = data.get("transcript_path")
        if data.get("reason") == "clear" and isinstance(path_s, str) and Path(path_s).expanduser().is_file():
            sid = str(data.get("session_id") or "")[:8]
            transcript_log.append(Path(path_s).expanduser(), f"Session {sid} (cleared)", log)
    elif event == "session-start":
        handoff = root / "docs" / "HANDOFF.md"
        if data.get("source") == "clear" and handoff.is_file():
            section = start_section(handoff.read_text(encoding="utf-8"))
            if section:
                out.write(f"{handoff} — its Start section, printed by the SessionStart hook "
                          f"after /clear (DEC-59):\n\n{section}")
    else:
        raise ValueError(f"unknown event {event!r}")


def main(argv: list[str]) -> int:
    event = argv[0] if argv else ""
    try:
        sys.stdout.reconfigure(encoding="utf-8")  # type: ignore[union-attr]
        raw = sys.stdin.buffer.read().decode("utf-8", errors="replace")
        data = json.loads(raw) if raw.strip() else {}
        handle(event, data if isinstance(data, dict) else {}, sys.stdout)
    except Exception:  # the session goes on whatever happens here
        try:
            errors = HERE / "target" / "relay" / "hook-errors.log"
            errors.parent.mkdir(parents=True, exist_ok=True)
            with errors.open("a", encoding="utf-8", newline="\n") as f:
                f.write(f"{dt.datetime.now().isoformat(timespec='seconds')} {event}\n{traceback.format_exc()}\n")
        except OSError:
            pass
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
