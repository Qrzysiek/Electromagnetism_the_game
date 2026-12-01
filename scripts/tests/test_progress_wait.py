"""`progress.py wait`: a session's wait on a long run, returning at its end or at a deadline
(DEC-59)."""
import json
import os

import progress


def record(tmp_path, monkeypatch, **info):
    monkeypatch.setattr(progress, "DIR", str(tmp_path))
    log = tmp_path / "j.log"
    log.write_text("[1/3] a ok\n[2/3] b ok\n", encoding="utf-8")
    info = {"job": "j", "log": str(log), "total": 3, "match": r"^\[\d+/\d+\] ", **info}
    (tmp_path / "j.json").write_text(json.dumps(info), encoding="utf-8")


def test_a_finished_job_returns_at_once(tmp_path, monkeypatch, capsys):
    record(tmp_path, monkeypatch, state="done", pid=None)
    assert progress.wait("j", 60.0) == 0
    assert "j: done" in capsys.readouterr().out


def test_a_failed_or_lost_job_fails(tmp_path, monkeypatch):
    record(tmp_path, monkeypatch, state="failed", pid=None)
    assert progress.wait("j", 60.0) == 1
    # Running, but its process gone.
    record(tmp_path, monkeypatch, state="running", pid=2**22 + 12345)
    assert progress.wait("j", 60.0) == 1


def test_a_running_job_returns_at_the_deadline(tmp_path, monkeypatch, capsys):
    record(tmp_path, monkeypatch, state="running", pid=os.getpid())
    assert progress.wait("j", 0.05, every=0.01) == 3
    assert "still running (2/3)" in capsys.readouterr().out


def test_no_such_job(tmp_path, monkeypatch):
    monkeypatch.setattr(progress, "DIR", str(tmp_path))
    assert progress.wait("none", 0.05, every=0.01) == 1
