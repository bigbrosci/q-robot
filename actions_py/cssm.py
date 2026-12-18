#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cleave close-packed slab models for the metals in brain/data.py.

For every metal in ``dict_metals`` (or the metals given on the command line),
write POSCAR_<M>_<n> for n x n x 4 slabs, n = 1..5:
bcc(110), hcp(0001) or fcc(111), bottom two layers fixed, the lowest atom
moved to z = 0 (so all 15 A of vacuum lies above the slab).

Usage:
    cssm.py [METAL ...]
"""

import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parent.parent
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))

from actions_py.bootstrap import ensure_repo_root

ensure_repo_root()

from ase.build import bcc110, fcc111, hcp0001
from ase.constraints import FixAtoms
from ase.io import write

from brain.data import bcc, dict_metals, fcc, hcp

LAYERS = 4
VACUUM = 7.5  # per side before the slab is moved to the bottom of the cell


def build_slab(metal, n, data=dict_metals):
    """Return an n x n x 4 slab with its bottom two layers fixed."""
    lattice_a = float(data[metal][2])
    if metal in bcc:
        slab = bcc110(metal, a=lattice_a, size=(n, n, LAYERS), vacuum=VACUUM)
    elif metal in hcp:
        slab = hcp0001(metal, a=lattice_a, c=float(data[metal][3]), size=(n, n, LAYERS), vacuum=VACUUM)
    elif metal in fcc:
        slab = fcc111(metal, a=lattice_a, size=(n, n, LAYERS), vacuum=VACUUM)
    else:
        raise ValueError(f"{metal}: add it to the bcc, hcp or fcc list in brain/data.py")
    # ASE builds layers bottom-up with n*n atoms each.
    slab.set_constraint(FixAtoms(indices=[atom.index for atom in slab if atom.index < n * n * 2]))
    slab.translate((0.0, 0.0, -slab.positions[:, 2].min()))
    return slab


def main(argv=None) -> int:
    metals = (argv if argv is not None else sys.argv[1:]) or list(dict_metals)
    status = 0
    for metal in metals:
        if metal not in dict_metals:
            print(f"{metal}: no lattice data in brain/data.py dict_metals", file=sys.stderr)
            status = 1
            continue
        for n in range(1, 6):
            try:
                slab = build_slab(metal, n)
            except ValueError as exc:
                print(exc, file=sys.stderr)
                status = 1
                break
            name = f"POSCAR_{metal}_{n}"
            write(name, slab, format="vasp", direct=False, vasp5=True)
            print(f"Wrote {name}")
    return status


if __name__ == "__main__":
    sys.exit(main())
