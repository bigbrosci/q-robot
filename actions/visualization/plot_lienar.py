#!/usr/bin/env python3
import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(repo_root))

from actions.visualization.plot_dft import main as plot


def main():
    defaults = ["--type", "linear", "-i", "data.csv", "--x-column", "De",
                "--y-column", "Ea", "--out", "data.png"]
    return plot(defaults + sys.argv[1:])


if __name__ == "__main__":
    sys.exit(main())
