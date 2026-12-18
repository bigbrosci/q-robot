#!/usr/bin/env python3
"""Center and wrap the structure, preserving order and cell."""

import argparse
from pathlib import Path
from ase.io import read, write


def wrap_atoms(filename, *, in_place=False):
    atoms = read(filename)
    atoms.center()
    atoms.wrap(pbc=True)
    if in_place:
        write(filename, atoms)
    else:
        write(str(filename) + "_centered", atoms, format="vasp", vasp5=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--in-place", action="store_true", help="Overwrite the input in its original format")
    args = parser.parse_args(argv)
    try:
        wrap_atoms(args.file, in_place=args.in_place)
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(1, f"Could not center {args.file}: {exc}\n")


if __name__ == "__main__":
    main()
