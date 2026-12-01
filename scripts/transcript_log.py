"""Renders a Claude Code transcript (JSONL) as Markdown: the chain's log (DEC-59).

The log costs no tokens: hooks (`scripts/hooks/relay.py`, `.claude/settings.json`) append
each finished subagent's transcript and each cleared session's to `target/relay/<date>.md`,
for the owner to read what a part did. Kept: the prompts (without their injected
`<system-reminder>` blocks), the assistant's text, each tool call with its input summarized
and its result cut to RESULT_LINES lines, and a footer with the tokens (the context at the
end, the cache reads and writes, the output). Left out: thinking, attachments, the client's
bookkeeping lines.

    python scripts/transcript_log.py render <transcript.jsonl> [--title T]
    python scripts/transcript_log.py append <transcript.jsonl> [--title T] [--log PATH]
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

RESULT_LINES = 20
INPUT_LINES = 12
PROMPT_LINES = 60
WIDTH = 240
PROSE_WIDTH = 2000  # a prompt's or a report's lines are paragraphs: kept whole
REMINDER = re.compile(r"<system-reminder>.*?</system-reminder>\s*", re.S)
COMMAND = re.compile(r"<command-name>(.*?)</command-name>.*?<command-args>(.*?)</command-args>", re.S)


def cut(text: str, lines: int, width: int = WIDTH) -> str:
    """The first `lines` lines, each at most `width` characters, and how many were left out."""
    rows = text.rstrip("\n").split("\n")
    kept = [r if len(r) <= width else r[:width] + " …" for r in rows[:lines]]
    if len(rows) > lines:
        kept.append(f"… ({len(rows) - lines} more lines)")
    return "\n".join(kept)


def fenced(text: str, lang: str = "") -> str:
    """A code block whose fence is longer than any run of backticks in `text`."""
    longest = max((len(m) for m in re.findall(r"`+", text)), default=0)
    fence = "`" * max(3, longest + 1)
    return f"{fence}{lang}\n{text}\n{fence}"


def text_of(content: Any) -> str:
    """A message's or a tool result's content as text (images named, not shown)."""
    if isinstance(content, str):
        return content
    if not isinstance(content, list):
        return ""
    parts = []
    for block in content:
        if not isinstance(block, dict):
            continue
        kind = block.get("type")
        if kind == "text":
            parts.append(str(block.get("text", "")))
        elif kind == "image":
            parts.append("[image]")
        elif kind == "tool_reference":
            parts.append(f"[tool {block.get('tool_name', '?')}]")
    return "\n".join(parts)


def summarize_input(name: str, inp: dict[str, Any]) -> str:
    """A tool call's input in a few lines: what it acts on, not the whole payload."""
    def opt(*keys: str) -> str:
        bits = [f"{k}={inp[k]}" for k in keys if inp.get(k) not in (None, "", False)]
        return f" ({', '.join(bits)})" if bits else ""

    if name in ("Bash", "PowerShell"):
        head = f"{inp.get('description', '')}{' [background]' if inp.get('run_in_background') else ''}"
        lang = "sh" if name == "Bash" else "powershell"
        return f"{head}\n{fenced(cut(str(inp.get('command', '')), INPUT_LINES), lang)}"
    if name == "Read":
        return f"`{inp.get('file_path', '')}`{opt('offset', 'limit', 'pages')}"
    if name == "Write":
        n = str(inp.get("content", "")).count("\n") + 1
        return f"`{inp.get('file_path', '')}` ({n} lines)"
    if name == "Edit":
        old = str(inp.get("old_string", "")).count("\n") + 1
        new = str(inp.get("new_string", "")).count("\n") + 1
        return f"`{inp.get('file_path', '')}` (−{old}/+{new} lines){opt('replace_all')}"
    if name == "Grep":
        return f"`{inp.get('pattern', '')}`{opt('path', 'glob', 'type', 'output_mode')}"
    if name == "Glob":
        return f"`{inp.get('pattern', '')}`{opt('path')}"
    if name == "Agent":
        head = f"{inp.get('description', '')}{opt('subagent_type', 'model', 'isolation')}"
        return f"{head}\n{fenced(cut(str(inp.get('prompt', '')), PROMPT_LINES, PROSE_WIDTH), 'text')}"
    if name == "SubagentHandback":  # a subagent's report to its caller
        return f"(the report)\n{fenced(cut(str(inp.get('message', '')), PROMPT_LINES, PROSE_WIDTH), 'text')}"
    raw = json.dumps(inp, ensure_ascii=False)
    return f"`{raw[:300]}{' …' if len(raw) > 300 else ''}`"


def prompt_text(content: Any) -> str | None:
    """A user turn's own words: injected reminders removed, a slash command shown as typed,
    None for a turn that carries only tool results or injected text."""
    text = text_of(content) if not isinstance(content, str) else content
    if isinstance(content, list) and not any(
        isinstance(b, dict) and b.get("type") == "text" for b in content
    ):
        return None
    text = REMINDER.sub("", text).strip()
    if not text or text.startswith("<local-command-caveat>") or text.startswith("<local-command-stdout>"):
        return None
    m = COMMAND.search(text)
    if m:
        return f"{m.group(1).strip()} {m.group(2).strip()}".strip()
    return text


@dataclass
class Tokens:
    """Per API message (lines of one message share its usage): the context at the last one
    and the sums."""
    seen: set[str] = field(default_factory=set)
    messages: int = 0
    output: int = 0
    cache_read: int = 0
    cache_write: int = 0
    uncached: int = 0
    last_context: int = 0
    model: str = ""

    def add(self, message: dict[str, Any]) -> None:
        mid = str(message.get("id", ""))
        usage = message.get("usage")
        if not mid or mid in self.seen or not isinstance(usage, dict):
            return
        self.seen.add(mid)
        self.messages += 1
        read = int(usage.get("cache_read_input_tokens") or 0)
        write = int(usage.get("cache_creation_input_tokens") or 0)
        plain = int(usage.get("input_tokens") or 0)
        self.output += int(usage.get("output_tokens") or 0)
        self.cache_read += read
        self.cache_write += write
        self.uncached += plain
        self.last_context = read + write + plain
        self.model = str(message.get("model") or self.model)

    def line(self) -> str:
        return (f"{self.messages} API calls ({self.model or '?'}): context at the end "
                f"{self.last_context:,}; cache read {self.cache_read:,}, written "
                f"{self.cache_write:,}, uncached {self.uncached:,}; output {self.output:,}")


def render(lines: list[str], title: str) -> str:
    """Markdown for one transcript (its JSONL lines)."""
    out: list[str] = []
    names: dict[str, str] = {}
    tokens = Tokens()
    stamps: list[str] = []
    for raw in lines:
        try:
            d = json.loads(raw)
        except json.JSONDecodeError:
            continue
        if not isinstance(d, dict):
            continue
        if isinstance(d.get("timestamp"), str):
            stamps.append(d["timestamp"])
        kind = d.get("type")
        msg_raw = d.get("message")
        msg: dict[str, Any] = msg_raw if isinstance(msg_raw, dict) else {}
        if kind == "user" and not d.get("isMeta"):
            content = msg.get("content")
            words = prompt_text(content)
            if words is not None:
                out.append(f"**User:**\n\n{fenced(cut(words, PROMPT_LINES, PROSE_WIDTH), 'text')}")
            if isinstance(content, list):
                for b in content:
                    if isinstance(b, dict) and b.get("type") == "tool_result":
                        name = names.get(str(b.get("tool_use_id")), "tool")
                        err = " (error)" if b.get("is_error") else ""
                        body = cut(text_of(b.get("content")), RESULT_LINES)
                        out.append(f"← {name}{err}:\n{fenced(body or '(empty)', 'text')}")
        elif kind == "assistant":
            tokens.add(msg)
            for b in msg.get("content") or []:
                if not isinstance(b, dict):
                    continue
                if b.get("type") == "text" and str(b.get("text", "")).strip():
                    out.append(str(b["text"]).strip())
                elif b.get("type") == "tool_use":
                    name = str(b.get("name", "?"))
                    names[str(b.get("id"))] = name
                    inp_raw = b.get("input")
                    inp: dict[str, Any] = inp_raw if isinstance(inp_raw, dict) else {}
                    out.append(f"→ **{name}** {summarize_input(name, inp)}")
    span = ""
    if stamps:
        span = f" · {stamps[0][:16].replace('T', ' ')} – {stamps[-1][11:16]} UTC"
    head = f"## {title}{span}"
    return "\n\n".join([head, *out, f"*{tokens.line()}*"]) + "\n"


def render_file(path: Path, title: str) -> str:
    return render(path.read_text(encoding="utf-8", errors="replace").splitlines(), title)


def log_path(root: Path, now: dt.datetime | None = None) -> Path:
    """The day's log under a checkout's target/relay/ (registered in cleanup.py's KNOWN)."""
    day = (now or dt.datetime.now()).strftime("%Y-%m-%d")
    return root / "target" / "relay" / f"{day}.md"


def append(path: Path, title: str, log: Path) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a", encoding="utf-8", newline="\n") as f:
        f.write(render_file(path, title) + "\n")


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("render", "append"):
        p = sub.add_parser(name)
        p.add_argument("transcript", type=Path)
        p.add_argument("--title", default=None)
        if name == "append":
            p.add_argument("--log", type=Path, default=None)
    a = ap.parse_args(argv)
    title = a.title or a.transcript.stem
    if a.cmd == "render":
        sys.stdout.reconfigure(encoding="utf-8")  # type: ignore[union-attr]
        sys.stdout.write(render_file(a.transcript, title))
        return 0
    root = Path(__file__).resolve().parents[1]
    append(a.transcript, title, a.log or log_path(root))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
