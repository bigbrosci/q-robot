# Q-Robot visualization

Open **Tutorial** from the main menu for copyable `qr` examples and links to
the viewer, installation and agent guides. Press **F1** for keyboard and mouse
shortcuts. Open **Q-Robot updates** in the main menu to check GitHub now,
read release notes, skip a version or turn off daily checks. You can also
set `QROBOT_NO_UPDATE_CHECK=1` to disable startup checks. Preferences live in
`~/.q-robot/update.json`. You can keep working offline.

**Update now** fast-forwards a clean `main` checkout to the selected Q-Robot
release tag. Save your work first. Follow any rebuild instructions from the
repository root before restarting. Other installations open the release page.
The viewer checks `bigbrosci/q-robot` tags of the same major version. For a
release, match `viewer/lib/p4vasp/qrobot_version.py` to the `vX.Y.Z` tag
and add a `## [X.Y.Z]` section to the root `CHANGELOG.md`.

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
the robot and daily quote. **Open** below the quote includes recent files.
The empty Structure view has a centered **Open** button. With a model loaded,
the folder button on the left opens another file. Ctrl+O and drag-and-drop
also work. Select another section to return to
your documents. Opening a file from Welcome selects **Structure**.
Use `./list` for a path named like a command.
Adding `-o` or `--output` exports a single structure without opening a window.
Existing `qr view` and `qr render` commands still work.

PNG export reads structure files without GTK, prints
the saved path and returns a nonzero exit code on failure. Existing PNGs
are replaced by default. Pass `--no-clobber` for automated runs. For a
quick preview use `--renderer fast --size 800x600`.

## Scripts

Choose **Scripts** in the sidebar or search for Scripts
with Ctrl+K. Filter by action group or search for a command, file name,
input or output. The list includes extensions and older command names.
Usage is a syntax template. Replace placeholders before using it. For example,
`qr --dry-run reformat POSCAR d` previews the command without writing a
file. Use `qr show reformat` to inspect the same metadata in a terminal.
Copying a command does not execute it. Review effects before using --confirm.

## Shortcuts and Resources

**Shortcuts** groups the keyboard and mouse controls by context. Press F1
for the same bindings alongside terminal examples.

**Resources** opens an offline library. Expand a topic or select a group
to browse its entries. Search for a tag such as `ENCUT`, a file such as
`XDATCAR`, a book author or a Chinese lesson title such as 吸附能. Use the
arrows to return to previous results. Related articles stay inside the
viewer. External links open in your browser. **Links** opens the editable
database list, tools and websites. The reference pages are available in
both editions. Some lessons use Professional tools.

In **Settings → Elements**, select a tile to edit the element. The 18
columns resize together with the dialog.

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

## Professional previews

In Community Edition, select any locked sidebar entry to preview its controls
in grey alongside the current document. Select **Structure** to resume editing.
The **Activate** button at the bottom opens the five-step guide. Successful
activation from a preview returns to that feature with its controls enabled.
Activation requires the opt-in [annual offline pilot](licensing.md). The following workflow
through NEB results documents the earlier full viewer for reference.

### From a geometric model to a calculation

1. Open or edit a structure in **Structure**, or build a model in **Modeling**
   and open it in a tab. Select the frame you want and click the shortcut
   labeled with the active tab and **Inputs Prep.**
2. In **Inputs Prep. → Models**, choose an open model and review the POSCAR
   preview. Selecting a model also selects its document tab. INCAR, KPOINTS
   and POTCAR use that same geometry. Unsaved edits are included.
3. Choose the pseudopotential library in **Settings → General → POTCAR**.
   The POTCAR page shows the active library. You can choose a potential for
   each element and save those preferences without changing the library.
4. Select the files to include and click **Generate calculation folder**.
   The new folder always contains POSCAR. Existing folders are protected.
5. Click **Run** in the confirmation message or the sidebar. The last folder
   generated successfully in this window supplies the default inputs.
   The saved files stay unchanged if you edit a tab afterward. Generate a
   new folder to include later edits. Opening Run never starts a calculation.

### Run methods

**VASP** uses the saved files. **Choose folder** overrides the prepared
folder. Use **Inputs Prep. → Run** in the panel to return to the latest
prepared folder. Without either, VASP uses the active document's folder.

For pre-relaxation, select **UMA**, **MACE**, **UFF** or **EMT** in **Run**.
The source selector offers the prepared POSCAR and open structure tabs.
A manual tab selection overrides the prepared source. Optimization opens
a trajectory tab. Review the final frame and send it through Inputs Prep.
to create a new VASP calculation. Single-point evaluation leaves the tab
unchanged.

- UMA requires FAIR Chemistry, access to the weights and an appropriate task.
  MACE has its own model options. Both use separate Python environments.
- UFF uses RDKit and ASE together in the science Python selected by
  `QROBOT_SCIENCE_PYTHON`. Use a single neutral closed-shell molecule with
  explicit hydrogens. Check the inferred connectivity. UFF ignores periodicity,
  rejects bonds crossing the cell boundary and keeps the cell fixed.
- EMT is a test potential. Keep force-field energies separate from VASP energies.

### Run VASP locally

1. In **Settings → General → Local VASP**, select your installed VASP program
   and a matching MPI launcher. Auto searches PATH for `vasp_std` on macOS
   and Linux, `VASP.exe` on Windows, and `mpiexec` for parallel runs.
2. Review the saved INCAR, POSCAR, KPOINTS and POTCAR files. The structure
   button opens POSCAR in the viewer. POTCAR previews show only TITEL, ZVAL
   and ENMAX. The file check accepts an omitted KPOINTS when INCAR specifies
   KSPACING. It checks file availability, not scientific validity.
3. Choose the core count (default 4). One core runs VASP directly. Multiple
   cores use `mpiexec -n N` with one OpenMP thread per process. Click **Start**
   and check the folder and command before confirming. Back up any previous
   results first. VASP may overwrite them.
4. The panel shows the process ID, `q-robot-*.log` path and eventual exit code.
   Changing panels leaves the process running. Keep the window open to track
   it. A zero exit code alone does not establish convergence.

This is a local launch only. It does not submit to Slurm. The process helper
and its tests are adapted from [p4vasp 1.19.0](https://github.com/p4vasp/p4vasp/commit/000602cb8ef06ef7b41d34bbd72b73f94a90ee1e).

### NEB results

In **Analysis → NEB results**, choose the root containing the numbered image
directories, or open an image's POSCAR first. Each image including both
endpoints needs an OUTCAR. The reader checks for missing indices and uses
IMAGES from the root INCAR when available. Click **Refresh** to reread.

The plot uses image index and the last `energy(sigma->0)` from each OUTCAR,
relative to image 00. The forward and reverse barriers are the highest sampled
energy minus the initial and final energies respectively. Reaction energy is
final minus initial. Check convergence separately. Images from an in-progress
run can represent different ionic steps. The plot tab exports CSV and figures.

## Support

Open **Support** below **Scripts** for QQ groups VI and I, WeChat and
the WeChat public account. Click a code to enlarge it or copy a group number.
The images are loaded locally only on this page.

## Activate

Open **Activate** directly below **Support**, or use Ctrl+K and search for
Activate.

1. Contact **Support** to purchase or renew a license.
2. Select **Copy ID** below your registration ID.
3. Send that ID to the issuer in a private message.
4. Wait for a code for this installation. Copy the entire `QR1-` code.
5. Select **Paste**, then **Activate** to verify the code offline.

The registration ID is available before the issuer verification key is configured.
Typing and Paste work without a key. Activate checks for the key on submission. Use the same installation for all five steps.
After activation the five unlocked features return to their usual positions
below Structure and Activate disappears.
Use **Settings → General** to check the expiry date or renew.
If activation is unavailable, follow
the [pilot setup](licensing.md) or contact Support.

## Installation

Use `bash install/install.sh` from the Q-Robot root on macOS or Ubuntu
24.04+. See [installation](../install/INSTALL.md) for prerequisites.
The commands below describe alternative manual setups.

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
