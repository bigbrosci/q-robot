# Q-Robot visualization

Open **Tutorial** from the main menu for copyable `qr` examples and links to
the viewer, installation and agent guides. Press **F1** for keyboard and mouse
shortcuts. **Q-Robot updates** links to recent changes and explains how to
update a Git checkout manually.

From a calculation directory, run the following with Q-Robot's bin directory on PATH.

```sh
qr
qr POSCAR crystal.cif
qr water.xyz --model ball-stick -o water.png --no-clobber
qr .
qr CONTCAR -o relaxed.png --no-clobber --model ball-stick --rotate=20x,15y
qr render --help
```

Run `qr` alone to open the desktop viewer, or pass files and folders
to open them together. **Welcome** is the first sidebar item and contains
the robot, daily quote and opening instructions. Select another section to return to
your documents. Opening a file from Welcome selects **Structure**.
Use `./list` for a path named like a command.
Adding `-o` or `--output` exports a single structure without opening a window.
Existing `qr view` and `qr render` commands still work.

PNG export reads structure files without GTK, prints
the saved path and returns a nonzero exit code on failure. Existing PNGs
are replaced by default. Pass `--no-clobber` for automated runs. For a
quick preview use `--renderer fast --size 800x600`.

## Structures and molecules

Both commands read POSCAR and CONTCAR directly. Additional readers run in
a separate scientific Python process. Activate the [Q-Robot environment](../install/INSTALL.md)
or set `export QROBOT_SCIENCE_PYTHON=/absolute/path/to/python` to select
an interpreter with ASE and pymatgen. It can differ from the GTK interpreter.

| Reader | Extensions |
| --- | --- |
| ASE | .xyz, .extxyz, .cif, .pdb, .mol, .sdf, .xsf, .traj, .gen, .gro, .cell, .res |
| pymatgen with ASE | .cssr, .mcif |

These imports show geometry only. The last frame is selected for multi-frame
ASE input. Extra quantities such as magnetic moments, charges and calculation
results are outside this import. Use ordered structures with identifiable
elements. For cell-free molecules the importer translates the atoms into a
temporary box with 10 Å padding per side. The box is hidden by default but
is included when exporting to POSCAR. A supplied 3D cell is retained.
The source files are left unchanged.

## Installation

The launcher uses the absolute executable path in `QROBOT_VIEWER_PYTHON`,
then `viewer/.venv-macos/bin/python3` if present, then the launcher's Python.
The viewer runs in a separate process. Other commands need no viewer dependencies.

For PNG only, install NumPy and Pycairo in that interpreter. On Ubuntu
24.04 use `sudo apt install python3-numpy python3-cairo` and
`export QROBOT_VIEWER_PYTHON=/usr/bin/python3`.

For the desktop, run these commands from the Q-Robot root on Ubuntu 24.04.

```sh
sudo apt install g++ swig python3-dev python3-numpy python3-opengl python3-gi-cairo gir1.2-gtk-4.0 gir1.2-adw-1
export QROBOT_VIEWER_PYTHON=/usr/bin/python3
PYTHON="$QROBOT_VIEWER_PYTHON" bash viewer/install/build-ubuntu-py3.sh
```

On macOS with Homebrew and Xcode command line tools, use the Homebrew
Python matching PyGObject.

```sh
brew install python gtk4 libadwaita pygobject3 py3cairo numpy swig
"$(brew --prefix)/bin/python3" -m venv --system-site-packages viewer/.venv-macos
viewer/.venv-macos/bin/python -m pip install PyOpenGL
bash viewer/install/build-macos-py3.sh
```

Native builds can regenerate tracked SWIG wrappers. Review changes before
committing. Update the viewer through Q-Robot. The old standalone branch,
installer and release instructions in the imported documentation are historical.

## Source and license

The [viewer](../viewer/) comes from p4vasp's gtk4 branch at
`8a0cf69088fddbc091a19faccdf691d1e43dac44`. Its [GPL license](../viewer/LICENSE),
[credits](../viewer/AUTHORS.md) and individual third-party notices remain in
place. The root MIT license does not replace those terms.
