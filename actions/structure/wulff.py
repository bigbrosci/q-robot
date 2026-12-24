#!/usr/bin/env python3
"""Build a clean metal nanoparticle with ASE and save a new POSCAR."""
import argparse
import json
from pathlib import Path
import sys

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from brain.wulff import DATA, build


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("element", type=str.capitalize, choices=DATA["metals"])
    size = parser.add_mutually_exclusive_group(required=True)
    size.add_argument("--atoms", type=int)
    size.add_argument("--diameter", type=float, help="Maximum atom-center separation in nm")
    parser.add_argument("--vacuum", type=float, default=8, help="Å per side")
    parser.add_argument("-o", "--output", type=Path, default=Path("POSCAR"))
    args = parser.parse_args()
    try:
        result = build(args.element, atoms=args.atoms, diameter=args.diameter, vacuum=args.vacuum)
        with args.output.open("x", encoding="utf8") as stream:
            stream.write(result.pop("poscar"))
    except (ValueError, OSError, ImportError) as exc:
        parser.error(str(exc))
    print(json.dumps(dict(result, output=str(args.output))))


if __name__ == "__main__":
    main()
