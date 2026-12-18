#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prepare POSCAR_xps for a core-level (ICORELEVEL) calculation.

Originally written by Qiang Li (2018-2019).  The selected atom (0-based
index) is moved to the front as its own species block so that a separate
POTCAR entry or core-hole settings can be applied to it, e.g. for atom 12 (O)
in a Cu/C/O slab:  O  Cu C O  /  1  36 4 3.

Ref: https://www.vasp.at/wiki/index.php/ICORELEVEL

Usage:
    xps.py ATOM_INDEX [-i POSCAR] [-o POSCAR_xps]
"""

import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parent.parent
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))

from actions_py.bootstrap import ensure_repo_root

ensure_repo_root()

import argparse

from ase.io import read, write


def symbol_runs(symbols):
    runs = []
    for symbol in symbols:
        if runs and runs[-1][0] == symbol:
            runs[-1][1] += 1
        else:
            runs.append([symbol, 1])
    return [tuple(run) for run in runs]


def make_xps_structure(atoms, index):
    """Return (atoms with ``index`` first, species/count groups for writing)."""
    if not 0 <= index < len(atoms):
        raise ValueError(f"atom index {index} is outside 0..{len(atoms) - 1}")
    order = [index] + [i for i in range(len(atoms)) if i != index]
    reordered = atoms[order]
    # Keep the excited atom as a separate block even if the next atom has the
    # same element; ASE would otherwise merge them into one group.
    groups = [(reordered[0].symbol, 1)] + symbol_runs(reordered.get_chemical_symbols()[1:])
    return reordered, groups


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("index", type=int, help="0-based index of the atom with the core hole")
    parser.add_argument("-i", "--input", default="POSCAR")
    parser.add_argument("-o", "--output", default="POSCAR_xps")
    args = parser.parse_args(argv)

    atoms = read(args.input, format="vasp")
    try:
        reordered, groups = make_xps_structure(atoms, args.index)
    except ValueError as exc:
        parser.error(str(exc))
    write(args.output, reordered, format="vasp", direct=False, vasp5=True, symbol_count=groups)
    print(f"Wrote {args.output}: species blocks {' '.join(f'{s}:{n}' for s, n in groups)}")
    print("Build the POTCAR in the same block order (the first entry is the excited atom).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
