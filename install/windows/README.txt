p4vasp Windows x64 - experimental portable folder

Keep this entire folder together. Double-click p4vasp.exe to start.
Do not move only the EXE: _internal and model-worker contain required libraries/data.
No separate Python, GTK or MSYS2 installation should be needed.
An independent clean-machine acceptance check is still required.

For errors or command-line PNG export, use p4v.exe.
  p4v.exe POSCAR -o image.png

VASP tools (1.0.0 and newer builds), no window, in a terminal:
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

Structure import (new builds): launch p4vasp.exe test.xyz, or use File/Open,
then Show. XYZ/extxyz, CIF, PDB, MOL/SDF, XSF and ASE trajectory are supported.
Cell-free structures receive 10 Angstrom of padding on each Cartesian side;
complete cells and atom order are retained. Supported multi-frame formats use
the last frame. This imports geometry, not complete calculation metadata.

Vibrations (new builds): open a VASP frequency OUTCAR and click Vibrations,
or use that panel's Open button. Modes animate in an embedded GTK preview;
imaginary modes support dimensionless Scale -1..1 and new POSCAR export.
ASE harmonic/ideal-gas corrections require explicit mode/parameter review.

Optional synthetic diagnostics (use new/empty output folders):
  p4v.exe --check-runtime C:\path\to\new-output
  p4v.exe --check-gui C:\path\to\new-gui-output
  p4v.exe --check-models C:\path\to\new-model-output
These open test windows, write synthetic outputs/reports and exit the process.
They do not establish full normal shutdown or scientific result correctness.

Windows image replay companions use PowerShell .ps1 scripts. The copied command
is PowerShell syntax. Paths refer to the exporting machine; update them if moved.
PowerShell script execution is subject to your device's execution policy.
No security-policy bypass is included. This build is not code-signed.
The separate GLUT k-point viewer and external databases are not validated.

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
