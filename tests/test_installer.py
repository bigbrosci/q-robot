"""Installer checks never change system packages or the user's startup files."""
from pathlib import Path
import subprocess

import pytest


ROOT = Path(__file__).resolve().parents[1]
INSTALL = ROOT / "install/install.sh"


def invoke(script, *args):
    return subprocess.run(["bash", script, *args], cwd=script.parent,
                          capture_output=True, text=True)


def fixture(tmp_path, system, arch, release="24.04"):
    directory = tmp_path / "Q Robot" / "install"
    directory.mkdir(parents=True)
    script = directory / "install.sh"
    # Substitute only platform probes in this temporary installer copy.
    source = INSTALL.read_text().replace("$(uname -s)", system).replace("$(uname -m)", arch)
    os_release = tmp_path / "release"
    os_release.write_text(f"ID=ubuntu\nVERSION_ID={release}\n")
    script.write_text(source.replace("/etc/os-release", str(os_release)))
    return script


@pytest.mark.parametrize("system,arch,manager,env", [
    ("Darwin", "arm64", "brew", "venv"),
    ("Darwin", "x86_64", "brew", "conda"),
    ("Linux", "x86_64", "apt-get", "venv"),
])
def test_installer_plan(tmp_path, monkeypatch, system, arch, manager, env):
    monkeypatch.setenv("SHELL", "/bin/zsh")
    monkeypatch.setenv("ZDOTDIR", str(tmp_path))
    script = fixture(tmp_path, system, arch)
    result = invoke(script, "--dry-run")
    assert result.returncode == 0, result.stderr
    assert "via " + manager in result.stdout
    assert f"({env})" in result.stdout
    assert str(tmp_path / ".zshrc") in result.stdout
    assert "Q Robot/.qrobot/bin" in result.stdout
    assert not (tmp_path / ".zshrc").exists()
    assert not (script.parent.parent / ".qrobot").exists()
    result = invoke(script, "--skip-deps", "--no-shell", "--dry-run")
    assert result.returncode == 0
    assert "System packages" not in result.stdout and ".zshrc" not in result.stdout


def test_installer_guards(tmp_path):
    assert invoke(INSTALL, "--help").returncode == 0
    assert invoke(INSTALL, "--unknown").returncode == 2
    assert invoke(fixture(tmp_path, "Linux", "x86_64", "22.04"), "--dry-run").returncode != 0
    result = subprocess.run(["bash", "-c", 'source "$1" --dry-run; echo "status=$?"', "test", INSTALL],
                            capture_output=True, text=True)
    assert "status=2" in result.stdout
