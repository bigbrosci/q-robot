#!/usr/bin/env python3
"""
Convert a VASP structure from Cartesian coordinates to direct coordinates using ASE.

This helper reads a POSCAR/CONTCAR-like file with ASE, keeps the same structure
and lattice, and writes the output in VASP direct-coordinate format. By default
it writes `<input>_direct` so the original file stays untouched.
"""

import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parents[2]
brain_root = repo_root / "brain"
for candidate in (repo_root, brain_root):
    if str(candidate) not in sys.path:
        sys.path.insert(0, str(candidate))

from actions_py.bootstrap import ensure_repo_root

ensure_repo_root()

import argparse
import shutil

from ase.io import read, write


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Convert Cartesian coordinates in a VASP file to direct coordinates using ASE."
    )
    parser.add_argument(
        "-i",
        "--input",
        default="POSCAR",
        help="Input POSCAR/CONTCAR file (default: POSCAR)",
    )
    parser.add_argument(
        "-o",
        "--output",
        help="Output file name (default: <input>_direct)",
    )
    parser.add_argument(
        "--in-place",
        action="store_true",
        help="Overwrite the input file after saving a <input>_back backup",
    )
    args = parser.parse_args()

    input_path = Path(args.input)
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    atoms = read(input_path, format="vasp")

    if args.in_place:
        backup_path = input_path.with_name(f"{input_path.name}_back")
        shutil.copy2(input_path, backup_path)
        output_path = input_path
    else:
        output_path = Path(args.output) if args.output else input_path.with_name(f"{input_path.name}_direct")

    write(output_path, atoms, format="vasp", direct=True, vasp5=True)
    print(f"Wrote direct-coordinate structure to {output_path}")
    if args.in_place:
        print(f"Saved backup of the original file to {backup_path}")


if __name__ == "__main__":
    main()
