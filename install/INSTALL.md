# Install Q-Robot

## Clusters with Python 3

Run from this checkout and keep it in place for the command links.
The POTCAR command uses only Python's standard library and Q-Robot code.

```bash
bash install/install_cluster.sh
export PATH="$HOME/.local/bin:$PATH"
qr pp --library /path/to/potcars
qr --read-only pp --list Cu
```

Existing commands are preserved. If a name is taken, use this checkout's
`bin/qr` or `bin/pp.py` by absolute path. Skip the library setting if
the [lookup order](../docs/migration.md#potcar-settings) already finds it.

For a fresh installation you can instead run
`bash install/install_cluster.sh --archive /path/to/potcars.tar.gz`.
Without that option the installer checks `QROBOT_POTCAR_ARCHIVE` then
`cluster/files/potcars.tar.gz` in the checkout. Supply your own licensed
archive privately. None is distributed. The installer imports only
`NAME/POTCAR` datasets into a new `~/.q-robot/potcars` directory and
keeps configured or existing libraries intact.

## macOS and Ubuntu

- **macOS** requires Homebrew and the Xcode Command Line Tools. Install the
  tools with `xcode-select --install` if missing. On Intel Macs, make
  Miniforge or Conda available on PATH for the science packages.
- **Ubuntu 24.04 or later** requires sudo access for the system packages.
  The desktop uses GTK 4.14 and libadwaita 1.5 or newer.
- Use a writable checkout and a network connection. Run as your normal
  user. The installer only invokes sudo for apt operations.

For an existing checkout, run this from the repository root.

```bash
bash install/install.sh
```

For a fresh installation with Git available, run

```bash
git clone https://github.com/bigbrosci/q-robot.git
cd q-robot
bash install/install.sh
```

Open a new terminal or paste the printed PATH command. No Conda activation
is required. Both `qr` and `q-robot` work from calculation directories.

```bash
qr --version
qr list
qr web
qr
```

The installer uses Homebrew or apt for desktop dependencies, builds the
native extension in a temporary directory, and installs it under
`viewer/lib/`. The scientific Python environment, launchers and macOS
desktop environment live in `.qrobot/`. Keep the checkout in place. The
installer appends one PATH entry for Bash or Zsh after successful checks.
Run the same command again to rebuild after an update. It leaves your
existing Python environments and simulation files alone.

| Option | Effect |
| --- | --- |
| `--dry-run` | Print the platform, packages and destination without making changes. |
| `--skip-deps` | Use existing system packages. Python setup and the build still run. |
| `--no-shell` | Leave startup files untouched. Use the printed PATH line or `.qrobot/bin/qr`. |

For a custom scientific Python on Ubuntu or Apple Silicon, set
`QROBOT_INSTALL_PYTHON` to the absolute path of a Python 3.11+ executable
with venv support. Python 3.12 is recommended. VASP, licensed PAW datasets,
cluster software and optional ML model weights are separate.

## Manual Conda setup for command-line tools

Use this alternative if you manage your own environment.

```bash
mkdir -p "$HOME/bin"
git clone https://github.com/bigbrosci/q-robot.git "$HOME/bin/q-robot"
cd "$HOME/bin/q-robot"
conda env create -n q-robot -f install/qrob_env.yml
conda activate q-robot
export PATH="$PWD/bin:$PATH"
qr list
qr get_incar --list
```

Both `qr` and `q-robot` launch the same program.

For an existing checkout, start at the environment step from its root. Activate
the environment in each new terminal. To make the command available permanently,
add `export PATH="$HOME/bin/q-robot/bin:$PATH"` to ~/.bashrc or ~/.zshrc,
adjusting the path for your checkout. Remove old q-robot/actions and obsolete
brain paths from your profile to avoid mixing versions.

For direct script access, source [bashrc](bashrc) or [zshrc](zshrc) instead
after reviewing the checkout path. Both snippets put the six functional
folders under `actions/` on PATH for Python and Bash scripts. The launcher sets its own helper paths.

The environment covers common scientific workflows. Some actions also need
RDKit, Open Babel, external executables or cluster tools. The GUI has its own
[requirements](../incar_gui/requirements.txt). POTCAR libraries are external.
Check [the library lookup](../brain/potcar.py) before running pp. Keep licensed
data outside the repository.

Run `python -m pytest -q` from the repository root to check the installation.

## Optional INCAR interface

From the repository root, install the pinned web dependencies in the active
scientific environment and check the interface without starting a server.

```bash
python -m pip install -r incar_gui/requirements.txt
python incar_gui/app.py --self-test
```

Run `qr get_incar` without arguments to start the local GUI.
A packaged INCAR_Generator executable also accepts --self-test.
