#!/usr/bin/env python3
"""Legacy INCAR generator entry point.

This script is kept as a lightweight compatibility wrapper around
``brain.incar`` so older ``in.py`` workflows continue to work.
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from actions.inputs.get_incar import run_cli


def main(argv=None):
    tasks = sys.argv[1:] if argv is None else argv
    return run_cli(tasks or ["--defaults"])


if __name__ == "__main__":
    sys.exit(main())
