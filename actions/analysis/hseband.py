#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parents[2]
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))

from brain.eigenval import save_eigenval_hse, write_band_energy


def main():
    try:
        save_eigenval_hse()
        write_band_energy("EIGENVAL-HSE")
    except (OSError, ValueError, IndexError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
