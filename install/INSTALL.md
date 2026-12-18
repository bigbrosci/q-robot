# Install Q-Robot

Use Bash or Zsh. For a new checkout, run

```bash
mkdir -p "$HOME/bin"
git clone https://github.com/bigbrosci/q-robot.git "$HOME/bin/q-robot"
cd "$HOME/bin/q-robot"
conda env create -n q-robot -f install/qrob_env.yml
conda activate q-robot
export PATH="$PWD/bin:$PATH"
qr list
qr run get_incar --list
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

Run `qr run get_incar` without arguments to start the local GUI.
A packaged INCAR_Generator executable also accepts --self-test.
