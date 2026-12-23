"""Synthetic local output evidence, no scheduler or VASP required."""
import json
from pathlib import Path
import subprocess

import pytest

from brain.summary import summarize

ROOT = Path(__file__).resolve().parents[1]
HEADER = "NSW = 3; NELM = 5; IBRION = 2; NIONS = 2\n"
LAST = """Iteration    3(   5)
aborting loop because EDIFF is reached
POSITION             TOTAL-FORCE (eV/Angst)
---------------------------
0 0 0   0.03 0.04 0
1 1 1   0.01 0 0
---------------------------
free  energy   TOTEN  = -5.123 eV
energy without entropy= -5.1 energy(sigma->0) = -5.11D+00
reached required accuracy
General timing and accounting informations for this job:
"""


def test_batch(tmp_path):
    run = tmp_path/"Pt slab"
    run.mkdir()
    (run/"OUTCAR").write_text(HEADER + LAST)
    (run/"EIGENVAL").write_text("header\n"*5 + "24 10 40\n")
    (run/"DOSCAR").write_text("header\n"*5 + "7 -3 101 2.5 1\n")
    (run/"CONTCAR").write_text("sample\n")
    (run/"POTCAR").write_text("never include")
    (tmp_path/"empty").mkdir()
    args = [ROOT/"bin/qr", "--read-only", "summary", ".", "--children", "--json"]
    result = subprocess.run(args, cwd=tmp_path, text=True, capture_output=True, check=True)
    assert not result.stderr and "never include" not in result.stdout
    data = json.loads(result.stdout)
    assert data["schema"] == "qrobot.summary.v1" and data["scheduler"] == "unchecked"
    row, empty = data["runs"]
    assert row["status"] == "converged" and row["diagnostics"] == []
    assert row["sigma0_eV"] == -5.11 and row["toten_eV"] == -5.123
    assert row["max_force_eV_A"] == pytest.approx(.05)
    assert row["eigenval"]["bands"] == 40 and row["doscar"]["fermi_eV"] == 2.5
    assert empty["status"] == "missing" and empty["finished"] is None
    assert "structure" not in row
    response = json.loads(subprocess.check_output([ROOT/"bin/qr", "--read-only", "--json",
        "summary", run, "--structures"], cwd=tmp_path))
    assert response["data"]["runs"][0]["structure"]["name"] == "CONTCAR"
    assert sorted(p.name for p in run.iterdir()) == ["CONTCAR","DOSCAR","EIGENVAL","OUTCAR","POTCAR"]


def test_partial(tmp_path):
    (tmp_path/"OUTCAR").write_text(HEADER + LAST + "Iteration 4( 1)\nTOTAL-FORCE\n----\n0 0 0 9 9 9\n")
    (tmp_path/"DOSCAR").write_text("partial")
    (tmp_path/"vasp.log").write_text("ZBRENT: fatal error\nBRMIX: very serious problems\n")
    row = summarize(tmp_path)
    assert row["status"] == "incomplete" and row["finished"] is False
    assert not row["ediff_marker"] and not row["ionic_marker"]
    assert row["sigma0_eV"] is row["toten_eV"] is row["max_force_eV_A"] is None
    assert {d["code"] for d in row["diagnostics"]} == {"ZBRENT", "BRMIX"}
    assert len(row["warnings"]) == 2


def test_limits(tmp_path):
    path = tmp_path/"OUTCAR"
    path.write_text(HEADER + "Iteration 3( 5)\nVoluntary context switches\n")
    row = summarize(tmp_path)
    assert row["status"] == "limit_reached"
    assert {d["code"] for d in row["diagnostics"]} == {"NSW", "NELM"}
    path.write_text("NSW = 0\nIteration 1( 2)\naborting loop because EDIFF is reached\nVoluntary context\n")
    assert summarize(tmp_path)["status"] == "converged"
    path.write_text("IBRION = 0 NSW = 3\n" + LAST)
    assert summarize(tmp_path)["status"] == "unconfirmed"
    assert summarize(tmp_path/"absent")["status"] == "error"
