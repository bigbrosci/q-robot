#!/usr/bin/env python3
"""Read-only job inspection for people and agents."""
import argparse
import json
from pathlib import Path
import sys

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from brain.job import inspect_calculation


def marker(value):
    if value is None:
        return "unknown"
    return "present" if value else "absent"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", default=".")
    parser.add_argument("--user", help="Slurm user (default: current user)")
    parser.add_argument("--skip-slurm", action="store_true", help="Read local files only. Queue state remains unknown.")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    try:
        report = inspect_calculation(args.directory, user=args.user, skip_slurm=args.skip_slurm).as_dict()
    except (OSError, RuntimeError, ValueError, OverflowError) as error:
        print(f"Inspection failed: {error}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps(report))
        return 0
    print(report["directory"])
    if report["jobs"]:
        for job in report["jobs"]:
            print(f"Job {job['job_id']} is {job['state']}. Output not inspected.")
    else:
        print("Slurm skipped. Activity unknown." if args.skip_slurm else
              f"No matching job listed for {report['user']}.")
        output = report["output"]
        print("OUTCAR:", output["reason"])
        print(f"Finish marker: {marker(output['finished_marker'])}   "
              f"Kill marker: {marker(output['killed_marker'])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
