#!/usr/bin/env python3
"""Compatibility entry for center_atoms --in-place."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from actions.structure.center_atoms import main, wrap_atoms as center


def wrap_atoms(filename):
    center(filename, in_place=True)


if __name__ == "__main__":
    main(["--in-place", *sys.argv[1:]])
