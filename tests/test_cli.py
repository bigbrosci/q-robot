import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]


def cli(cwd, *args, status=0):
    result = subprocess.run([sys.executable, str(ROOT / "bin/q-robot"), *args],
                            cwd=cwd, capture_output=True, text=True, timeout=90)
    assert result.returncode == status, result.stderr + result.stdout
    return json.loads(result.stdout)


def test_inventory(tmp_path):
    from actions.registry import FUNCTIONS, list_actions
    entries = cli(tmp_path, "list", "--all", "--json")
    assert [entry["name"] for entry in entries] == list_actions()
    targets = {ROOT / entry["script"] for entry in entries}
    assert len(targets) == len(entries) == sum(map(len, FUNCTIONS.values()))
    assert all(p.is_file() and not p.is_symlink() for p in targets)
    scripts = {p for p in (ROOT / "actions").glob("*/*")
               if p.suffix in (".py", ".sh") and p.name != "atom_selector.py"}
    assert scripts == targets
    for group, names in FUNCTIONS.items():
        assert {p.name if p.suffix == ".sh" else p.stem for p in targets
                if p.parent == ROOT / "actions" / group} == set(names)
    assert all(entry["usage"] and entry["description"] for entry in entries)
    for entry in entries:
        prefix = "qr --confirm " if entry["requires_confirm"] else "qr "
        assert entry["usage"].startswith(prefix + entry["name"])
    assert not list(tmp_path.iterdir())


def test_grouped_action_paths():
    from actions.registry import ACTION_REGISTRY, EXTENSIONS
    for name, record in ACTION_REGISTRY.items():
        script = record["script"]
        assert script.is_relative_to(ROOT / "actions")
        if name in EXTENSIONS:
            assert (ROOT / "extensions" / script.name).resolve(strict=True) == script
    for folder in ("actions_py", "actions_bash"):
        assert not (ROOT / folder).exists()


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


def test_visibility_and_replacements(tmp_path):
    core = cli(tmp_path, "list", "--json")
    assert len(core) == 75
    assert {e["group"] for e in core} == {
        "structure", "inputs", "analysis", "jobs", "thermochemistry", "visualization"}
    extra = cli(tmp_path, "list", "--json", "--group", "extensions")
    assert {e["name"] for e in extra} == {"get_G_NxHy", "get_gas_N2", "get_top_sites", "model_sim"}
    old = cli(tmp_path, "list", "--json", "--group", "compatibility")
    assert {e["name"] for e in old} == {"in", "wrap_atoms", "plot_neb", "plot_lienar"}
    assert all(e["replacement"].split()[0] in {x["name"] for x in core} for e in old)


@pytest.mark.parametrize(("args", "code"), [
    (["expand", "missing", "2", "2", "2"], 1),
    (["expand", "POSCAR", "0", "1", "2"], 2),
    (["get_z"], 1), (["pp"], 1), (["center_atoms"], 2), (["wrap_atoms"], 2),
    (["vtotav", "missing", "z"], 1), (["vtotav", "missing", "typo"], 2),
])
def test_missing_inputs_are_failures(tmp_path, args, code):
    result = cli(tmp_path, "run", "--json", *args, status=code)
    assert result["returncode"] == code and result["stderr"]
    assert not list(tmp_path.iterdir())


def test_headless_incar_and_old_name(tmp_path):
    cli(tmp_path, "run", "--json", "get_incar", "--defaults")
    path = tmp_path / "INCAR"
    defaults = path.read_bytes()
    path.rename(tmp_path / "defaults")
    cli(tmp_path, "run", "--json", "in")
    assert defaults and path.read_bytes() == defaults


def test_center_and_wrap_compatibility(tmp_path):
    from ase.io import read
    import numpy as np

    source = tmp_path / "POSCAR"
    original = ("Ru N\n1\n6 0 0\n0 6 0\n0 0 6\nRu N\n1 1\nSelective dynamics\n"
                "Direct\n0.1 0.1 0.1 F F F\n0.3 0.3 0.3 T T T\n")
    source.write_text(original)
    cli(tmp_path, "run", "--json", "center_atoms", "POSCAR")
    assert source.read_text() == original
    cli(tmp_path, "run", "--json", "wrap_atoms", "POSCAR")
    for path in [source, tmp_path / "POSCAR_centered"]:
        atoms = read(path, format="vasp")
        assert atoms.get_chemical_symbols() == ["Ru", "N"]
        assert np.allclose(atoms.cell, np.eye(3) * 6)
        assert np.allclose(atoms.get_scaled_positions(), [[0.4]*3, [0.6]*3])
        assert atoms.constraints[0].get_indices().tolist() == [0]
        assert not atoms.has("momenta")


def test_backup_preserves_original_and_existing_archive(tmp_path):
    import tarfile
    source = tmp_path / "run 1"
    source.mkdir()
    (source / "data").write_text("first")
    args = ("run", "--json", "--confirm", "bk.sh", source.name)
    cli(tmp_path, *args)
    (source / "data").write_text("second")
    cli(tmp_path, *args, status=1)
    with tarfile.open(tmp_path / "run 1.tar.gz") as tar:
        assert tar.extractfile("run 1/data").read() == b"first"
    assert (source / "data").read_text() == "second"


def test_bader_cleanup_only_removes_generated_sum(tmp_path, monkeypatch):
    import os
    inputs = ["AECCAR0", "AECCAR2", "CHGCAR", "CHG", "unrelated_sum", "AE-other"]
    for name in inputs:
        (tmp_path / name).write_text(name)
    for name, body in [("chgsum.pl", "echo ref > CHGCAR_sum"),
                       ("mock-bader", 'test "$*" = "CHGCAR -ref CHGCAR_sum"')]:
        script = tmp_path / name
        script.write_text("#!/bin/sh\n" + body + "\n")
        script.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")
    monkeypatch.setenv("BADER_BIN", str(tmp_path / "mock-bader"))
    script = ROOT / "actions/analysis/bader.sh"
    # Direct execution lets the fixture stand in for the bundled VTST command.
    subprocess.run(["bash", script, "--cleanup"], cwd=tmp_path, check=True)
    assert not (tmp_path / "CHGCAR_sum").exists()
    assert all((tmp_path / name).read_text() == name for name in inputs)
    subprocess.run(["bash", script], cwd=tmp_path, check=True)
    assert (tmp_path / "CHGCAR_sum").read_text() == "ref\n"
    assert subprocess.run(["bash", script, "--cleanup"], cwd=tmp_path).returncode == 1


def test_plot_compatibility(tmp_path, monkeypatch):
    monkeypatch.setenv("MPLBACKEND", "Agg")
    monkeypatch.setenv("MPLCONFIGDIR", str(tmp_path / "mpl"))
    (tmp_path / "custom.csv").write_text("A,B\n1,2\n2,4\n3,5\n4,8\n")
    cli(tmp_path, "run", "--json", "plot_lienar", "-i", "custom.csv",
        "--x-column", "A", "--y-column", "B", "-o", "fit.png")
    for i in range(4):
        image = tmp_path / f"{i:02}"
        image.mkdir()
        (image / "OUTCAR").write_text(f"energy(sigma->0) = -{i}.0\n")
    cli(tmp_path, "run", "--json", "plot_neb", "reaction", "--dirs", "00,01,02,03")
    for name in ("fit.png", "reaction.png"):
        assert (tmp_path / name).read_bytes().startswith(b"\x89PNG")


def test_potcar_failure_preserves_input_and_neb_order(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    library = tmp_path / "bin/qrob_private/books/potcars"
    for element in ("Cu", "N"):
        folder = library / element
        folder.mkdir(parents=True)
        (folder / "POTCAR").write_text(f"TITEL = TEST {element} synthetic\n")
    output = tmp_path / "POTCAR"
    output.write_text("original")
    cli(tmp_path, "run", "--json", "pp", "Cu", "Unknown", status=1)
    assert output.read_text() == "original"
    assert not list(tmp_path.glob(".POTCAR-*"))
    (tmp_path / "00").mkdir()
    (tmp_path / "00/POSCAR").write_text("test\n1\n1 0 0\n0 1 0\n0 0 1\nN Cu N\n1 1 1\n")
    cli(tmp_path, "run", "--json", "pp")
    assert output.read_text() == "".join(f"TITEL = TEST {e} synthetic\n" for e in ["N", "Cu", "N"])


def test_active_job_uses_mock_queue_without_writes(tmp_path, monkeypatch):
    import os
    queue = tmp_path / "squeue"
    queue.write_text('#!/bin/sh\nprintf "42|RUNNING|%s\\n" "$PWD"\n')
    queue.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")
    result = cli(tmp_path, "run", "--json", "check_converge", ".", "--automation")
    assert "42 is RUNNING" in result["stdout"]
    assert list(tmp_path.iterdir()) == [queue]


def test_agent_contracts(tmp_path):
    records = cli(tmp_path, "list", "--all", "--json")
    for info in records:
        for key in ("required_inputs", "outputs", "dependencies", "effects"):
            assert isinstance(info[key], list), (info["name"], key)
            assert all(isinstance(item, str) and item for item in info[key])
        assert info["effects"] and info["outputs"]
        if info["effects"] == ["read"]:
            assert info["outputs"] == ["stdout"] and not info["requires_confirm"]
    read_only = cli(tmp_path, "list", "--all", "--read-only", "--json")
    assert read_only == [info for info in records if info["effects"] == ["read"]]
    assert "submit" in cli(tmp_path, "show", "--json", "autocheck.sh")["effects"]
    assert cli(tmp_path, "run", "--json", "--read-only", "kp", status=2)["error"]
    assert cli(tmp_path, "run", "--json", "--confirm", "--read-only",
               "rmall.sh", status=2)["error"]
    assert not list(tmp_path.iterdir())
    (tmp_path / "dos.dat").write_text("0 1\n1 2\n2 3\n3 4\n")
    result = cli(tmp_path, "run", "--json", "--read-only", "dcenter", "dos.dat")
    assert "1.25" in result["stdout"]


def test_help_is_metadata_even_for_scripts_without_argparse(tmp_path):
    for name in ("rmall.sh", "kp", "ncore", "get_incar"):
        assert cli(tmp_path, "run", "--json", name, "--help") == cli(tmp_path, "show", "--json", name)
    assert not list(tmp_path.iterdir())


def test_noninteractive_json(tmp_path):
    assert cli(tmp_path, "run", "--json", status=2)["error"]
    assert cli(tmp_path, "list", "--json", "--group", "bad", status=2)["error"]
    assert cli(tmp_path, "run", "--json", "switch_layers", status=2)["error"]
    plan = cli(tmp_path, "run", "--dry-run", "--json", "wf_plot")
    assert "--no-show" in plan["argv"] and "interactive" in plan["effects"]


@pytest.mark.parametrize(("args", "status"), [
    (["get_bandgap"], 1), (["get_bandgap", ".", "0"], 1),
    (["hsekpoints"], 1), (["switch_layers", "1"], 1),
    (["kp", "bad", "3", "1"], 2), (["kp", "0", "3", "1"], 2), (["kp", "2"], 2),
])
def test_rejected_inputs(tmp_path, args, status):
    result = cli(tmp_path, "run", "--json", *args, status=status)
    assert result["stderr"] and "Traceback" not in result["stderr"]
    assert not list(tmp_path.iterdir())


def test_kpoints_and_translation_validation(tmp_path):
    cli(tmp_path, "run", "--json", "kp", "2", "3", "1")
    assert (tmp_path / "KPOINTS").read_text().splitlines()[3] == "2 3 1"
    (tmp_path / "POSCAR").write_text("Cu\n1\n4 0 0\n0 4 0\n0 0 4\nCu\n1\nDirect\n0 0 0\n")
    response = cli(tmp_path, "run", "--json", "translate", "-s", "0", "-z", "1", status=1)
    assert "Cartesian" in response["stderr"]
    assert not (tmp_path / "POSCAR_translated").exists()


def test_raw_magnetization_rows(tmp_path):
    (tmp_path / "POSCAR").write_text("Cu\n1\n4 0 0\n0 4 0\n0 0 4\nCu\n2\n")
    outcar = tmp_path / "OUTCAR"
    header = " magnetization (x)\n\n # of ion   s   p   d   tot\n ---------\n"
    outcar.write_text(header + " 1  0 0 0 0\n 2  0 0 0 0\n" + header +
                      " 1  0 0 1 1\n 2  0 0 2 2\n")
    args = ("run", "--json", "--read-only", "get_mag.sh")
    result = cli(tmp_path, *args, "2", "1")
    assert result["stdout"].splitlines() == [" 2  0 0 2 2", " 1  0 0 1 1"]
    cli(tmp_path, *args, "0", status=2)
    outcar.write_text(outcar.read_text() + header + " 1  0 0 3 3\n")
    assert "incomplete" in cli(tmp_path, *args, "all", status=1)["stderr"]


def test_short_launcher(tmp_path):
    args = ["list", "--json"]
    short = subprocess.run([ROOT / "bin/qr", *args], cwd=tmp_path,
                           capture_output=True, text=True, check=True)
    assert json.loads(short.stdout) == cli(tmp_path, *args)


def test_short_action_dispatch(tmp_path):
    args = ("--json", "--dry-run", "--cwd", str(tmp_path), "check_converge",
            "test folder", "--skip-slurm", "--automation")
    assert cli(tmp_path, *args) == cli(tmp_path, "run", *args)
    assert cli(tmp_path, "--json", "rmall.sh", "deep", status=2)["error"].startswith("Pass --confirm")
    assert cli(tmp_path, "--read-only", "--json", "check_converge", ".", status=2)["error"]
    assert cli(tmp_path, "--json", "zpe.sh", "--help") == cli(tmp_path, "show", "--json", "zpe.sh")
    assert cli(tmp_path, "--json", "--dry-run", "reformat.py", "FILE")["action"] == "reformat"
    assert not list(tmp_path.iterdir())


def test_bare_qr_check_converge(tmp_path, monkeypatch):
    import os
    queue = tmp_path / "squeue"
    queue.write_text('#!/bin/sh\nprintf "42|RUNNING|%s\\n" "$PWD"\n')
    queue.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")
    result = subprocess.run([sys.executable, ROOT / "bin/qr", "check_converge", ".", "--automation"],
                            cwd=tmp_path, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0 and not result.stderr
    assert "42 is RUNNING" in result.stdout
    assert list(tmp_path.iterdir()) == [queue]
