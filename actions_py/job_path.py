#!/usr/bin/env python3
"""Print the working directory of a Slurm job ID (partial IDs allowed).

The job-ID -> directory cache is kept by brain.job (``update_record``), so the
path is still available after the job has left the queue.

Usage:
    job_path.py JOB_ID
"""

import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parent.parent
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))

from actions_py.bootstrap import ensure_repo_root

ensure_repo_root()

from brain.job import get_path


def main(argv=None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        print(__doc__.strip(), file=sys.stderr)
        return 2
    try:
        path = get_path(args[0])
    except (RuntimeError, FileNotFoundError) as exc:
        print(f"Error: cannot query Slurm: {exc}", file=sys.stderr)
        return 1
    if path is None:
        print(f"{args[0]}\tNot found")
        return 1
    print(f"{args[0]}\t{path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
