# utils: legacy example scripts

Small scripts from the original p4vasp (2003–2005). They are not used by the
program and are untested on Python 3; several are examples meant to be edited
(fixed atom ranges, file names). Run one inside a calculation folder with the
p4vasp library on `PYTHONPATH`, e.g. `PYTHONPATH=lib python3 utils/dos.py`.

Replaced on 2026-12-05 by tested commands (`p4v tools`, implemented in
`bin/vasp_tools.py`, see `doc/usage_commands.md`):

| Old script | New command |
| --- | --- |
| getenergy.py | `p4v energy` |
| final2poscar.py, initial2poscar.py, final2xyz.py, initial2xyz.py | `p4v structure --step final/initial [--xyz]` |
| minforce_poscar.py | `p4v minforce` |
| extract.py | `p4v extract` |
| replicate.py | `p4v supercell` |
| notselective.py | `p4v unselect` |
| sortatomsZ.py (sorted the wrong atoms after the first element) | `p4v sortz` |

Known broken on Python 3 (2026-12-05 review): `scanPotcar.py` (use `p4v pp`),
`testdae.py`. Unverified without suitable data: the vasprun.xml/CHGCAR scripts.
