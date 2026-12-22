#!/usr/bin/env python3
"""Report Slurm state, then classify a finished VASP calculation.

Active jobs are deliberately not inspected or added to any result list.  Once a
calculation directory is no longer present in ``squeue``, its OUTCAR and the
tail of vasp.log are used to classify it as completed or failed.
"""

from __future__ import annotations

import argparse
import getpass
from pathlib import Path
import sys


repo_root = Path(__file__).resolve().parents[2]
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))

from actions.bootstrap import ensure_repo_root

ensure_repo_root()

from brain.outcar import ConvergenceSummary
from brain.job import inspect_calculation, log_was_killed, slurm_jobs_for_directory


RESULTS_FILE = "check_results.txt"
GOOD_LIST = "list_good.txt"
BAD_LIST = "list_bad.txt"
RERUN_LIST = "list_rerun.txt"
SCRATCH_LIST = "list_scratch.txt"
FAILED_LIST = "failed_list.txt"
AUTOMATION_SCRATCH = 10
AUTOMATION_RERUN = 11
AUTOMATION_COMPLETED = 12


def append_line(path: str | Path, text: str) -> None:
    with Path(path).open("a", encoding="utf-8") as handle:
        handle.write(text + "\n")


def calculation_paths(input_path: str | Path) -> tuple[Path, Path]:
    """Return the absolute calculation directory and OUTCAR path."""
    resolved = Path(input_path).expanduser().resolve()
    if resolved.is_dir():
        return resolved, resolved / "OUTCAR"
    if resolved.is_file() or resolved.name == "OUTCAR":
        return resolved.parent, resolved
    # The command's only supported file input is OUTCAR, so a missing path with
    # any other name is best treated as an intended calculation directory.
    return resolved, resolved / "OUTCAR"


def record_completed(summary: ConvergenceSummary) -> None:
    calc_dir = str(summary.calc_dir)
    append_line(
        RESULTS_FILE,
        f"{calc_dir}, Good: {summary.reason} Ionic: {summary.ionic_step}, NSW: {summary.nsw}, "
        f"Electronic: {summary.electronic_step}, NELM: {summary.nelm}.",
    )
    append_line(GOOD_LIST, calc_dir)


def record_failed(summary: ConvergenceSummary, killed: bool) -> None:
    calc_dir = str(summary.calc_dir)
    reason = (
        "vasp.log reports KILLED BY SIGNAL."
        if killed
        else summary.reason
    )
    append_line(
        RESULTS_FILE,
        f"{calc_dir}, Bad: {reason} Ionic: {summary.ionic_step}, NSW: {summary.nsw}, "
        f"Electronic: {summary.electronic_step}, NELM: {summary.nelm}.",
    )
    append_line(BAD_LIST, calc_dir)
    if killed:
        append_line(FAILED_LIST, calc_dir)

    action = summary.action or ("rerun" if summary.ionic_step > 1 else "scratch")
    append_line(RERUN_LIST if action == "rerun" else SCRATCH_LIST, calc_dir)
    append_line(RESULTS_FILE, f"{calc_dir}, Action: {action}.")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Report whether a VASP calculation is still in Slurm. Only jobs no "
            "longer in the queue are checked for convergence or failure."
        )
    )
    parser.add_argument(
        "input_path",
        help="Calculation directory, or its OUTCAR file",
    )
    parser.add_argument(
        "--user",
        default=getpass.getuser(),
        help="Slurm user to query (default: current user)",
    )
    parser.add_argument(
        "--skip-slurm",
        action="store_true",
        help="Skip the queue query and classify immediately (useful off-cluster)",
    )
    parser.add_argument(
        "--automation",
        action="store_true",
        help=(
            "Return status 10 for scratch, 11 for rerun, and 12 for completed; "
            "active jobs return 0"
        ),
    )
    return parser


def main() -> int:
    args = build_parser().parse_args()
    calc_dir, outcar_path = calculation_paths(args.input_path)

    if not calc_dir.is_dir():
        print(f"Error: calculation directory does not exist: {calc_dir}", file=sys.stderr)
        return 2

    try:
        inspection = inspect_calculation(calc_dir, user=args.user, skip_slurm=args.skip_slurm,
                                         outcar=outcar_path)
    except RuntimeError as exc:
        print(f"Error: cannot determine Slurm status: {exc}", file=sys.stderr)
        print("No result files were changed. Use --skip-slurm to classify off-cluster.", file=sys.stderr)
        return 2
    except (OSError, ValueError, OverflowError) as exc:
        print(f"Error: cannot inspect calculation: {exc}", file=sys.stderr)
        return 2
    if inspection.jobs:
        for job_id, state in inspection.jobs:
            print(f"Job {job_id} is {state} in Slurm: {calc_dir}")
        print("The job is still active; no convergence or failure files were changed.")
        return 0
    if not args.skip_slurm:
        print(f"No active Slurm job found for {calc_dir}; checking finished-job output.")

    summary = inspection.summary
    killed = bool(inspection.killed)
    if summary.converged and not killed:
        record_completed(summary)
        print(f"COMPLETED: {calc_dir} ({summary.reason})")
        if args.automation:
            return AUTOMATION_COMPLETED
    else:
        record_failed(summary, killed)
        reason = "KILLED BY SIGNAL" if killed else summary.reason
        action = summary.action or ("rerun" if summary.ionic_step > 1 else "scratch")
        print(f"FAILED: {calc_dir} ({reason}) Action: {action}.")
        if args.automation:
            return AUTOMATION_RERUN if action == "rerun" else AUTOMATION_SCRATCH
    return 0


if __name__ == "__main__":
    sys.exit(main())
