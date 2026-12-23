#!/usr/bin/env python3
"""Collect local VASP evidence without querying a scheduler or changing files."""
import argparse
import json
from pathlib import Path
import sys

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from brain.summary import summarize


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", nargs="*", default=["."], type=Path)
    parser.add_argument("--children", action="store_true", help="Scan immediate, non-hidden subdirectories")
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--structures", action="store_true", help="Embed local CONTCAR or POSCAR in JSON")
    args = parser.parse_args()
    if args.structures and not args.json:
        parser.error("--structures requires --json")
    folders = args.directories
    if args.children:
        try:
            folders = [child for parent in folders for child in sorted(Path(parent).iterdir())
                       if not child.name.startswith(".") and not child.is_symlink() and child.is_dir()]
        except OSError as error:
            parser.error(str(error))
    rows = [summarize(path, args.structures) for path in dict.fromkeys(folders)]
    if args.json:
        print(json.dumps(dict(schema="qrobot.summary.v1", scheduler="unchecked", runs=rows), allow_nan=False))
    else:
        print("Directory\tStatus\tIonic\tSCF\tE(sigma->0) eV\tTOTEN eV\tMax |F| eV/Å\tDiagnostics")
        for row in rows:
            values = [row[k] for k in ("directory", "status", "ionic_step", "electronic_step",
                                       "sigma0_eV", "toten_eV", "max_force_eV_A")]
            notes = [d["code"] for d in row["diagnostics"]] + row["warnings"]
            print(*("-" if v is None else v for v in values), ", ".join(notes), sep="\t")


if __name__ == "__main__":
    main()
