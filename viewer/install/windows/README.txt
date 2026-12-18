p4vasp V2 for Windows x64 - experimental portable folder (GTK4 interface)

Keep this entire folder together. Double-click p4vasp.exe to start.
Do not move only the EXE: _internal and model-worker contain required libraries/data.
No separate Python, GTK or MSYS2 installation should be needed.
An independent clean-machine acceptance check is still required.
V2 is the GTK4 version; the 1.x (GTK3) version is a separate download.

Open files: "Open" at the top left (Ctrl+O), drag a file or folder into the
window, or start from a terminal: p4vasp.exe POSCAR (or vasprun.xml, or a
folder). Each file gets a tab; the groups on the left (Structure, Modeling,
Input files, Analysis, AI assistant) act on the current tab. F1 shows help.

For errors or command-line PNG export, use p4v.exe.
  p4v.exe POSCAR -o image.png

VASP tools, no window, in a terminal:
  p4v.exe tools
  p4v.exe energy C:\path\to\calculations --csv energy.csv
  p4v.exe structure .     (also minforce, extract, supercell,
                          unselect, sortz; add --json for scripts)

Optional: add the p4vasp folder to PATH so p4v works in any folder.
  1. Settings > System > About > Advanced system settings > Environment
     Variables (or search Windows for "environment variables").
  2. Under "User variables", select Path > Edit > New, and enter the full
     path of this p4vasp folder (the one holding p4vasp.exe and p4v.exe).
  3. Click OK and open a new terminal. Then, from any folder:
       p4v energy .          (cmd and PowerShell; p4v.exe also works)
  Keep the whole folder in place; PATH points to the folder, not a copy.
  To undo, remove that entry from Path again.

Bundled science: ASE bulk/surface and RDKit SMILES generation/initial optimization
work through the included model-worker executable. No PATH or Python setup is
required. pymatgen supports s/p/d/f projected DOS analysis from VASP DOSCAR/XML.
Keep model-worker with the main application; its private runtime is
separate from GTK. These are initial structures, not DFT-optimized results.

The structure view uses OpenGL when the graphics driver offers it and Cairo
otherwise; set the environment variable P4VASP_V2_RENDERER=cairo to force Cairo.
The AI assistant is off by default; the cloud assistant needs the anthropic
package, which this build does not include.

Optional synthetic diagnostics (use new/empty output folders):
  p4v.exe --check-runtime C:\path\to\new-output
  p4vasp.exe --check-gui C:\path\to\new-gui-output
  p4v.exe --check-models C:\path\to\new-model-output
  p4vasp.exe --check        (opens the window, prints GTK versions, quits)
The GUI check opens the window for about 5 seconds. Each check writes
report.json and exits. They do not establish scientific result correctness.

Windows image replay companions use PowerShell .ps1 scripts. The copied command
is PowerShell syntax. Paths refer to the exporting machine; update them if moved.
PowerShell script execution is subject to your device's execution policy.
No security-policy bypass is included. This build is not code-signed.

Homepage: https://p4vasp.github.io
Source and project license:
https://github.com/p4vasp/p4vasp
See LICENSE and _internal/dependency-licenses for bundled dependency notices.
This development package is not yet an installer or a signed public release.

Headless projected DOS example (no GUI):
  p4v.exe DOSCAR 1-3 d both -6 0 result.csv
Surface Save POSCAR includes surface.json and Python/Bash rebuild scripts.
Bash companions require Bash (e.g. MSYS2); standalone Python needs ASE/pymatgen.
The exported Bash fallback calls this installation's p4v.exe.
