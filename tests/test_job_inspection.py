"""Offline fixtures. No system queue, real calculation or submission required."""
import json
import os
from pathlib import Path
import subprocess

import pytest

from brain import job, outcar

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "actions/jobs"


@pytest.fixture
def calc(tmp_path, monkeypatch):
    folder = tmp_path / "with spaces"
    folder.mkdir()
    for name in ("squeue", "scontrol"):
        command = tmp_path / name
        command.write_text('#!/bin/sh\nprintf "%s\\n" "$QUEUE"\nexit "$RC"\n')
        command.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")
    monkeypatch.setenv("RC", "0")
    monkeypatch.setenv("QUEUE", "")
    return folder.resolve()


def inspect(folder, *args, code=0):
    result = subprocess.run([ROOT / "bin/qr", "--read-only", "--json", "job_status", ".", *args],
                            cwd=folder, capture_output=True, text=True)
    assert result.returncode == code, result
    response = json.loads(result.stdout)
    assert response["returncode"] == code
    return response


def test_active_and_interactive_paths(calc, monkeypatch):
    (calc / "OUTCAR").mkdir()  # invalid input would fail if opened
    monkeypatch.setenv("QUEUE", f"12_4|PENDING|{calc}\n13|RUNNING|{calc}")
    report = inspect(calc)["data"]
    assert report["schema_version"] == 1 and report["queue"] == "active"
    assert [row["job_id"] for row in report["jobs"]] == ["12_4", "13"]
    assert report["output"] is None
    monkeypatch.setenv("QUEUE", f" JobState=RUNNING\n   WorkDir={calc}\n   StdOut=/tmp/output")
    assert job.get_slurm_job("13").work_dir == str(calc)
    monkeypatch.setenv("SHELL", "/bin/pwd")
    assert subprocess.check_output(["bash", SCRIPTS / "ej.sh", "13"], text=True).strip() == str(calc)


@pytest.mark.parametrize("line,rc", [("garbage", "0"), ("x|RUNNING|/tmp", "0"), ("", "1")])
def test_queue_failure_stops_before_tracking(calc, monkeypatch, line, rc):
    monkeypatch.setenv("QUEUE", line)
    monkeypatch.setenv("RC", rc)
    assert inspect(calc, code=2)["stderr"]
    result = subprocess.run([ROOT / "bin/qr", "check_converge", ".", "--automation"],
                            cwd=calc, capture_output=True, text=True)
    assert result.returncode == 2 and "Slurm" in result.stderr
    assert not list(calc.iterdir())


def test_unknown_and_independent_markers(calc):
    report = inspect(calc, "--skip-slurm")["data"]
    assert report["queue"] == "skipped" and not report["output"]["exists"]
    assert report["output"]["converged"] is report["output"]["finished_marker"] is None
    path = calc / "OUTCAR"
    path.write_text("unfinished\n")
    assert inspect(calc)["data"]["output"]["converged"] is None
    path.write_text("vasp.6.4\n" + outcar.LOOK_SEPARATE + "\n"*20 +
                    "Startparameter\n NSW = 10; NELM = 60\n IBRION = 2\n" +
                    outcar.LOOK_SEPARATE + "\n--- Iteration 3( 5) ---\n" +
                    outcar.LOOK_CONVERGE + "\nVoluntary context switches: 1\n")
    (calc / "vasp.log").write_text("KILLED BY SIGNAL: 9\n")
    report = inspect(calc)["data"]
    assert report["queue"] == "not_listed"
    assert all(report["output"][k] is True for k in ("converged", "finished_marker", "killed_marker"))
    path.write_text(path.read_text().replace("NSW = 10;", ""))
    incomplete = inspect(calc)["data"]["output"]
    assert incomplete["nsw"] is incomplete["mode"] is incomplete["converged"] is None
    assert sorted(p.name for p in calc.iterdir()) == ["OUTCAR", "vasp.log"]


def test_cache_refresh_and_ambiguity(calc, monkeypatch):
    cache = calc / "records"
    job.write_job_record({"1": "/first", "123": "/old", "124_1": "/array"}, cache)
    monkeypatch.setenv("QUEUE", f"123|RUNNING|name|{calc}")
    assert job.get_path(1, cache) == "/first"
    assert job.get_path("123", cache) == str(calc)
    assert job.get_path("124", cache) == "/array"
    with pytest.raises(ValueError, match="Ambiguous"):
        job.get_path(12, cache)
    before = cache.read_bytes()
    monkeypatch.setenv("QUEUE", "broken")
    with pytest.raises(RuntimeError):
        job.update_record(report=cache)
    assert cache.read_bytes() == before


def test_cycle_counts(calc):
    (calc / "INCAR").write_text("NELM = 50; NSW=6 ! ignored\n")
    (calc / "OSZICAR").write_text("DAV: 5 -1\n  3 F= -1\nDAV: 1 -2\n")
    assert job.cycles_in(calc) == (50, 6)
    assert job.cycles_osz(calc) == (5, 3)


def test_archive_preflight_and_cleanup_preview(calc):
    for name in ("OUTCAR", "PROJECT_MEMORY.md", "core.py", "PROCAR", "AECCAR0"):
        (calc / name).touch()
    for args in ([], ["bad"], ["1", "2"]):
        assert subprocess.run(["bash", SCRIPTS / "save_calculations.sh", *args], cwd=calc).returncode
        assert (calc / "OUTCAR").exists()
    (calc / "POSCAR").write_text("original")
    (calc / "OUTCAR-1").symlink_to("missing")
    assert subprocess.run(["bash", SCRIPTS / "save_calculations.sh", "1"], cwd=calc).returncode
    assert (calc / "POSCAR").read_text() == "original"
    preview = subprocess.check_output(["bash", SCRIPTS / "rmall.sh", "deep", "--dry-run"],
                                      cwd=calc, text=True)
    assert set(preview.splitlines()) == {"./PROCAR", "./AECCAR0"}
    assert (calc / "PROCAR").exists()


def test_cache_survives_failed_replace(calc, monkeypatch):
    cache = calc / "records"
    job.write_job_record({"1": "/old"}, cache)

    def fail_replace(source, target):
        raise OSError("publication failed")

    monkeypatch.setattr(Path, "replace", fail_replace)
    with pytest.raises(OSError, match="publication failed"):
        job.write_job_record({"1": "/new"}, cache)
    assert job.load_job_record(cache) == {"1": "/old"}
    assert list(calc.iterdir()) == [cache]
