#!/usr/bin/env python3
"""Swap (or set) the elements of atoms in a POSCAR.

Usage:
    switch_atoms.py INDEX_A INDEX_B                 # swap the two elements
    switch_atoms.py INDEX_A ELE_A INDEX_B ELE_B     # same, checking that atom
                                                    # INDEX_A is ELE_A and
                                                    # atom INDEX_B is ELE_B
    switch_atoms.py --set 7=Ni --set 19=Mo          # set elements explicitly

Indices are 0-based.  Example: atom 7 is Mo and atom 19 is Ni;
``switch_atoms.py 7 Mo 19 Ni`` writes atom 7 as Ni and atom 19 as Mo (this is
what the old four-argument form did when the elements were the current ones).
Options: -i/--input (default POSCAR), -o/--output (default POSCAR_switched).
Atom order is kept, so the species line may contain repeated elements; build
the POTCAR in the same order.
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


def switch_atoms(input_file, output_file, index_a, element_a, index_b, element_b):
    """Write ``input_file`` with atom ``index_a`` set to ``element_a`` and
    atom ``index_b`` set to ``element_b`` (kept for importers)."""
    return set_elements(input_file, output_file, {index_a: element_a, index_b: element_b})


def set_elements(input_file, output_file, assignments):
    atoms = read(input_file, format="vasp")
    symbols = atoms.get_chemical_symbols()
    for index, element in assignments.items():
        symbols[index] = element
    atoms.set_chemical_symbols(symbols)
    write(output_file, atoms, format="vasp")
    return atoms


def _species_line(symbols):
    runs = []
    for symbol in symbols:
        if runs and runs[-1][0] == symbol:
            runs[-1][1] += 1
        else:
            runs.append([symbol, 1])
    return " ".join(s for s, _ in runs), " ".join(str(n) for _, n in runs)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("args", nargs="*", help="INDEX_A INDEX_B or INDEX_A ELE_A INDEX_B ELE_B")
    parser.add_argument("--set", action="append", default=[], metavar="INDEX=ELE", help="Set an element explicitly")
    parser.add_argument("-i", "--input", default="POSCAR")
    parser.add_argument("-o", "--output", default="POSCAR_switched")
    args = parser.parse_args(argv)

    atoms = read(args.input, format="vasp")
    symbols = atoms.get_chemical_symbols()

    def index(text):
        i = int(text)
        if not 0 <= i < len(symbols):
            parser.error(f"index {i} is outside 0..{len(symbols) - 1}")
        return i

    assignments = {}
    if args.set:
        if args.args:
            parser.error("use either positional arguments or --set, not both")
        for item in args.set:
            key, _, element = item.partition("=")
            if not element:
                parser.error(f"--set expects INDEX=ELE, got {item!r}")
            assignments[index(key)] = element
    elif len(args.args) in (2, 4):
        if len(args.args) == 2:
            ia, ib = index(args.args[0]), index(args.args[1])
        else:
            ia, ib = index(args.args[0]), index(args.args[2])
            for i, expected in ((ia, args.args[1]), (ib, args.args[3])):
                if symbols[i] != expected:
                    parser.error(f"atom {i} is {symbols[i]}, not {expected}; "
                                 f"use --set {i}=ELE to set an element explicitly")
        assignments = {ia: symbols[ib], ib: symbols[ia]}
    else:
        parser.error("give INDEX_A INDEX_B, INDEX_A ELE_A INDEX_B ELE_B, or --set")

    new = set_elements(args.input, args.output, assignments)
    for i, element in sorted(assignments.items()):
        print(f"atom {i}: {symbols[i]} -> {element}")
    names, counts = _species_line(new.get_chemical_symbols())
    print(f"Written {args.output}; species line: {names} / {counts}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
