import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]


def cli(cwd, *args, status=0):
    result = subprocess.run([sys.executable, str(ROOT / "bin/q-robot"), *args],
                            cwd=cwd, capture_output=True, text=True, timeout=30)
    assert result.returncode == status, result.stderr + result.stdout
    return json.loads(result.stdout)


def test_inventory(tmp_path):
    entries = cli(tmp_path, "list", "--json")
    helpers = {"atom_selector", "__init__", "bootstrap", "registry", "catalog"}
    scripts = {p for p in (ROOT / "actions_py").glob("*.py") if p.stem not in helpers}
    scripts.update((ROOT / "actions_bash").glob("*.sh"))
    assert {ROOT / entry["script"] for entry in entries} == scripts
    assert len(entries) == len(scripts)
    assert all(entry["usage"] and entry["description"] for entry in entries)
    assert not list(tmp_path.iterdir())


def test_discovery(tmp_path):
    found = cli(tmp_path, "list", "--json", "magNETization")
    assert {"get_mag", "get_mag.sh"} <= {r["name"] for r in found}
    assert cli(tmp_path, "show", "--json", "get_mag.py")["outputs"] == ["Magnetization.csv"]


def test_preview(tmp_path):
    plan = cli(tmp_path, "run", "--json", "--dry-run", "rmall.sh", "deep")
    assert plan["requires_confirm"] and plan["argv"][-1] == "deep"
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("action", ["../update.sh", "rmall.sh", "autocheck.sh", "bk.sh",
                                     "update_incar", "save_calculations.sh", "bader.sh",
                                     "ej.sh", "get_incar"])
def test_refuse_unsafe_or_interactive_commands(tmp_path, action):
    assert cli(tmp_path, "run", "--json", action, status=2)["error"]


def test_python_in_separate_directory(tmp_path):
    work = tmp_path / "run 1"
    work.mkdir()
    args = ("run", "--json", "--cwd", str(work))
    result = cli(tmp_path, *args, "get_metal_bulk", "Cu", "fcc", "--a", "3.6")
    assert result["returncode"] == 0
    assert (work / "POSCAR").is_file()
    assert not (tmp_path / "POSCAR").exists()
    cli(tmp_path, *args, "reformat", "POSCAR", "d")
    assert "Direct" in (work / "POSCAR_direct").read_text()
    # Primitive fcc vectors have length a/sqrt(2) and enclose 60 degrees.
    row = cli(tmp_path, *args, "get_abc")["stdout"].splitlines()[-1]
    area = float(row.split()[3])
    assert area == pytest.approx(3.6**2 * 3**0.5 / 4, abs=0.0001)


def test_shell_and_exit_code(tmp_path):
    name = "input file; echo unexpected"
    (tmp_path / name).write_text(" 1 f  = 1 THz 2 2PiTHz 3 cm-1 100 meV\n")
    assert cli(tmp_path, "run", "--json", "zpe.sh", name)["stdout"] == "0.050\n"
    (tmp_path / "OUTCAR").write_text("")
    result = cli(tmp_path, "run", "--json", "zpe.sh", status=1)
    assert result["stderr"]


def test_no_restart_without_outputs(tmp_path):
    (tmp_path / "POSCAR").write_text("original")
    result = cli(tmp_path, "run", "--json", "--confirm", "save_calculations.sh", status=1)
    assert "no OUTCAR" in result["stderr"]
    assert (tmp_path / "POSCAR").read_text() == "original"
