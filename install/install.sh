#!/usr/bin/env bash
# Q-Robot source installer. Compatible with Apple's Bash 3.2.
if [ -z "${BASH_VERSION:-}" ]; then
    echo "Run bash install/install.sh" >&2
    return 2 2>/dev/null || exit 2
fi
if [[ "${BASH_SOURCE[0]}" != "$0" ]]; then
    echo "Run bash install/install.sh instead of sourcing this file." >&2
    return 2
fi
set -euo pipefail
unset CDPATH PYTHONHOME PYTHONPATH
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
prefix="$root/.qrobot"
dry=0
deps=1
configure=1
fail() { printf 'Q-Robot: %s\n' "$*" >&2; exit 1; }
while (( $# )); do
    case "$1" in
        --dry-run) dry=1 ;;
        --skip-deps) deps=0 ;;
        --no-shell) configure=0 ;;
        -h|--help)
            cat <<'HELP'
Usage: bash install/install.sh [--dry-run] [--skip-deps] [--no-shell]
Install the Q-Robot desktop, web launcher and scientific commands from this
checkout on macOS or Ubuntu 24.04+. Run as your regular user.
  --dry-run     Show the plan without installing or writing files
  --skip-deps   Skip brew/apt packages, still prepare Python and build the viewer
  --no-shell    Leave shell startup files unchanged
HELP
            exit 0 ;;
        *) printf 'Unknown option: %s\n' "$1" >&2; exit 2 ;;
    esac
    shift
done

case "$(uname -s)" in
    Darwin)
        platform=macos
        packages=(gtk4 libadwaita numpy pkg-config py3cairo pygobject3 python swig)
        if [[ "$(uname -m)" == x86_64 ]]; then
            science_mode=conda
        else
            science_mode=venv
            if [[ -z "${QROBOT_INSTALL_PYTHON:-}" ]]; then packages+=(python@3.12); fi
        fi
        manager=brew ;;
    Linux)
        [[ -r /etc/os-release ]] || fail "Cannot identify Linux distribution."
        . /etc/os-release
        [[ "${ID:-}" == ubuntu ]] || fail "Supported systems are macOS and Ubuntu 24.04 or later."
        [[ "${VERSION_ID%%.*}" =~ ^[0-9]+$ && "${VERSION_ID%%.*}" -ge 24 ]] ||
            fail "Ubuntu 24.04 or later is needed for the GTK desktop."
        platform=ubuntu
        manager=apt-get
        science_mode=venv
        packages=(build-essential ca-certificates pkg-config swig python3 python3-dev python3-venv
                  python3-numpy python3-cairo python3-gi python3-gi-cairo python3-opengl
                  python3-cryptography gir1.2-gtk-4.0 gir1.2-adw-1) ;;
    *) fail "Supported systems are macOS and Ubuntu 24.04 or later." ;;
esac

case "${SHELL:-}" in
    */zsh) rc="${ZDOTDIR:-$HOME}/.zshrc" ;;
    */bash)
        rc="$HOME/.bashrc"
        if [[ "$platform" == macos ]]; then
            rc="$HOME/.bash_profile"
            if [[ ! -e "$rc" && -e "$HOME/.bash_login" ]]; then rc="$HOME/.bash_login"
            elif [[ ! -e "$rc" && -e "$HOME/.profile" ]]; then rc="$HOME/.profile"; fi
        fi ;;
    *) configure=0; rc="" ;;
esac
printf 'Q-Robot installation on %s\nCheckout: %s\n' "$platform" "$root"
if (( deps )); then printf 'System packages via %s: %s\n' "$manager" "${packages[*]}"; fi
printf 'Science environment (%s): %s/science\nDesktop build: viewer/install/build-%s-py3.sh\n' "$science_mode" "$prefix" "$platform"
printf 'Commands: %s/bin/{qr,q-robot}\n' "$prefix"
if (( configure )); then printf 'Add command directory to PATH in %s\n' "$rc"; fi
if (( dry )); then exit 0; fi
[[ $EUID != 0 ]] || fail "Run as a regular user. Only apt needs sudo."
[[ -w "$root" && -f "$root/bin/q-robot" && -f "$root/web/index.html" ]] || fail "Use a writable, complete Q-Robot checkout."
[[ ! -e "$prefix" || -f "$prefix/installer-v1" ]] || fail "Existing .qrobot directory is unmanaged. Move it aside first."
[[ ! -L "$prefix" ]] || fail "The installation directory must not be a symlink."
if [[ "$platform" == macos ]]; then
    xcode-select -p >/dev/null 2>&1 || fail "Run xcode-select --install first."
    export PATH="/opt/homebrew/bin:/usr/local/bin:$PATH"
    command -v brew >/dev/null || fail "Install Homebrew from https://brew.sh first."
    if [[ "$science_mode" == conda ]]; then
        command -v conda >/dev/null || fail "Intel Macs need Miniforge or Conda on PATH for RDKit and pymatgen."
    fi
    if (( deps )); then brew install "${packages[@]}"; fi
    brew_bin="$(brew --prefix)/bin"
    export PATH="$brew_bin:$PATH"
    desktop="$prefix/desktop/bin/python3"
    config="$brew_bin/python3-config"
else
    if (( deps )); then
        sudo apt-get update
        sudo apt-get install -y --no-install-recommends "${packages[@]}"
    fi
    desktop=/usr/bin/python3
    config=/usr/bin/python3-config
fi
mkdir -p "$prefix/bin"
touch "$prefix/installer-v1"
if [[ "$platform" == macos ]]; then
    "$brew_bin/python3" -m venv --system-site-packages "$prefix/desktop"
    "$desktop" -m pip install PyOpenGL 'cryptography>=41'
fi
"$desktop" - <<'PY'
import gi, cairo, numpy, cryptography
gi.require_version("Gtk", "4.0")
gi.require_version("Adw", "1")
from gi.repository import Gtk, Adw
if (Gtk.get_major_version(), Gtk.get_minor_version()) < (4, 14) or (Adw.get_major_version(), Adw.get_minor_version()) < (1, 5):
    raise SystemExit("Q-Robot needs GTK 4.14+ and libadwaita 1.5+.")
PY

science="$prefix/science/bin/python"
if [[ "$science_mode" == conda ]]; then
    if [[ ! -x "$science" ]]; then
        conda create -y -p "$prefix/science" --override-channels -c conda-forge python=3.12 pip rdkit pymatgen
    fi
else
    base="${QROBOT_INSTALL_PYTHON:-}"
    if [[ -z "$base" ]]; then
        if [[ "$platform" == macos ]]; then
            base="$(brew --prefix python@3.12)/bin/python3.12"
        else
            base=/usr/bin/python3
        fi
    fi
    "$base" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 11) else "Science requires Python 3.11 or newer.")'
    "$base" -m venv "$prefix/science"
    "$science" -m pip install 'pymatgen>=2025.1' rdkit
fi
"$science" -m pip install ase numpy scipy matplotlib pandas lxml py4vasp-core \
    -r "$root/incar_gui/requirements.txt"
"$science" -m pip check
"$science" "$root/viewer/install/check-science.py"
"$science" -c 'import py4vasp, flask, lxml'
# Build in a disposable tree. SWIG writes tracked Python sources and the
# legacy build cleans old extensions, neither of which should affect a checkout.
"$desktop" - "$root/viewer" "$platform" "$config" <<'PYTHON'
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

viewer = Path(sys.argv[1])
backend = f"build-{sys.argv[2]}-py3.sh"
with TemporaryDirectory(prefix="qrobot-build-", dir=viewer.parent / ".qrobot") as folder:
    work = Path(folder)
    for directory in ("src", "odpdom"):
        shutil.copytree(viewer / directory, work / directory,
                        ignore=shutil.ignore_patterns("*.o", "__pycache__", "*.so"))
    (work / "install").mkdir()
    for script in (backend, "build-unix-py3.sh"):
        shutil.copy2(viewer / "install" / script, work / "install")
    env = dict(os.environ, PYTHON=sys.executable, PYTHON_CONFIG=sys.argv[3],
               PYTHONPATH=str(viewer / "lib"))
    subprocess.run(["bash", work / "install" / backend], env=env, check=True)
    extension, = (work / "lib").glob("_cp4vasp*.so")
    if (work / "lib/cp4vasp.py").read_bytes() != (viewer / "lib/cp4vasp.py").read_bytes():
        raise SystemExit("The native Python wrapper differs from viewer/lib/cp4vasp.py. Check the checkout.")
    extension.replace(viewer / "lib" / extension.name)
PYTHON

# Expose launchers without changing the user's Python.
launcher="$prefix/bin/q-robot"
{
    printf '%s\n' '#!/usr/bin/env bash'
    printf 'export QROBOT_VIEWER_PYTHON=%q\n' "$desktop"
    printf 'export QROBOT_SCIENCE_PYTHON=%q\n' "$science"
    printf 'exec %q %q "$@"\n' "$science" "$root/bin/q-robot"
} > "$launcher.new"
chmod +x "$launcher.new"
mv -f "$launcher.new" "$launcher"
ln -sfn q-robot "$prefix/bin/qr"
ln -sfn "$root/actions/inputs/pp.py" "$prefix/bin/pp.py"
"$prefix/bin/qr" --version
"$launcher" list --json >/dev/null
"$prefix/bin/qr" web --path

printf -v path_line 'export PATH=%q:"$PATH"' "$prefix/bin"
if (( configure )); then
    if [[ ! -f "$rc" ]] || ! grep -Fqx "$path_line" "$rc"; then
        printf '\n# Q-Robot\n%s\n' "$path_line" >> "$rc"
    fi
    printf 'Open a new terminal or run this in your current terminal:\n'
else
    printf 'Shell settings unchanged. Run this in your terminal:\n'
fi
printf '%s\n\nRun qr for the desktop, qr web for the browser, or qr list for commands.\n' "$path_line"
