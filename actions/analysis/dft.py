#!/usr/bin/env python3
"""Read structure geometry or requested py4vasp quantities as JSON."""
import argparse
import json
from pathlib import Path
import sys

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from brain.dft import FORMATS, QUANTITIES, report


def encode(value):
    if hasattr(value, "tolist"):
        return value.tolist()
    raise TypeError(f"Cannot export {type(value).__name__} as JSON")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", help="Structure, vaspout.h5 or its directory")
    parser.add_argument("--format", dest="fmt", choices=sorted({*FORMATS.values(), "aims"}))
    parser.add_argument("--slab", action="store_true", help="Use the a,b surface plane")
    parser.add_argument("--pair", nargs=2, type=int, metavar=("I", "J"),
                        help="Zero-based reference and target indices. Implies --slab.")
    parser.add_argument("--quantity", dest="quantities", action="append", choices=QUANTITIES, default=[])
    parser.add_argument("--history", action="store_true", help="Read all energy steps")
    parser.add_argument("--selection", help="py4vasp selection for one energy, band or DOS request")
    args = parser.parse_args(argv)
    try:
        print(json.dumps(report(**vars(args)), default=encode, allow_nan=False))
    except Exception as exc:
        # py4vasp readers raise quantity-specific exceptions on missing datasets.
        print(f"Cannot read DFT data: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
