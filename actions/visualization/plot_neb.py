#!/usr/bin/env python3
import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(repo_root))

import argparse
from actions.visualization.plot_dft import main as plot


def main() -> int:
    parser = argparse.ArgumentParser(description="Plot a NEB energy profile from image folders.")
    parser.add_argument("name", nargs="?", default="neb", help="Output name prefix (default: neb)")
    parser.add_argument("--dirs", help="Comma-separated image directories (default: auto-detect)")
    parser.add_argument("-o", "--output", help="Output figure name (default: <name>.png)")
    args = parser.parse_args()

    argv = ["--type", "neb", "--name", args.name]
    if args.dirs:
        argv.extend(["--dirs", args.dirs])
    if args.output:
        argv.extend(["--out", args.output])
    return plot(argv)


if __name__ == "__main__":
    sys.exit(main())
