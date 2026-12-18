#!/usr/bin/env python3
"""Repeat a VASP cell and write POSCARex."""

import argparse
from ase.io.vasp import read_vasp, write_vasp


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file")
    parser.add_argument("repeats", type=int, nargs=3, metavar="N")
    args = parser.parse_args()
    if min(args.repeats) < 1:
        parser.error("Repeat counts must be positive")
    try:
        cell = read_vasp(args.file)
        write_vasp("POSCARex", cell * tuple(args.repeats), direct=True, sort=True)
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(1, f"Could not expand {args.file}: {exc}\n")


if __name__ == "__main__":
    main()
