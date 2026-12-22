#!/usr/bin/env python3
"""Helpers for monitoring VASP jobs, primarily on Slurm systems."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import islice
from tempfile import NamedTemporaryFile
from pathlib import Path
import getpass
import re
import shutil
import subprocess
import os
from typing import Iterable

try:
    from .outcar import ConvergenceSummary, reverse_lines, summarize_convergence
except ImportError:
    from outcar import ConvergenceSummary, reverse_lines, summarize_convergence


LEGACY_REPORT = Path.home() / "bin" / "Q_robot" / "reports" / "job_list.txt"


def _default_report() -> Path:
    """Job-record cache: $QROB_JOB_REPORT, else <repo>/reports/job_list.txt.

    The pre-2026-12 location ~/bin/Q_robot/reports/job_list.txt is still used
    when it exists and the new file does not, so existing records are kept.
    """
    env = os.environ.get("QROB_JOB_REPORT")
    if env:
        return Path(env).expanduser()
    report = Path(__file__).resolve().parent.parent / "reports" / "job_list.txt"
    if not report.exists() and LEGACY_REPORT.exists():
        return LEGACY_REPORT
    return report


DEFAULT_REPORT = _default_report()


@dataclass
class SlurmJob:
    job_id: str
    state: str | None = None
    name: str | None = None
    work_dir: str | None = None
    raw: str | None = None


@dataclass
class JobCalcStatus:
    calc_dir: Path
    incar_exists: bool
    oszicar_exists: bool
    outcar_exists: bool
    nelm_incar: int
    nsw_incar: int
    nelm_oszicar: int
    nsw_oszicar: int
    converged: bool
    finished: bool
    warning: str | None = None


def _run_command(command: list[str]) -> str:
    try:
        process = subprocess.run(command, capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.TimeoutExpired) as error:
        raise RuntimeError(f"{command[0]} unavailable: {error}") from error
    if process.returncode != 0:
        raise RuntimeError(process.stderr.strip() or f"Command failed: {' '.join(command)}")
    return process.stdout


def get_line(file_in: str, look_up: str) -> tuple[int, list[str]]:
    line_num = 0
    with open(file_in, encoding="utf-8", errors="ignore") as data_in:
        lines = data_in.readlines()
    for num, line in enumerate(lines):
        if look_up in line:
            line_num = num
    return line_num, lines


def _read_text_lines(path: Path) -> list[str]:
    if not path.is_file():
        return []
    return path.read_text(encoding="utf-8", errors="ignore").splitlines()


def _extract_incar_int(lines: Iterable[str], key: str, default: int) -> int:
    pattern = re.compile(rf"^\s*{re.escape(key)}\s*=\s*([-+]?\d+(?:\.\d+)?)", re.IGNORECASE)
    for raw_line in lines:
        line = raw_line.split("#", 1)[0].split("!", 1)[0].strip()
        match = next((m for field in line.split(";") if (m := pattern.search(field))), None)
        if match:
            try:
                return int(float(match.group(1)))
            except ValueError:
                return default
    return default


def cycles_in(path: str = ".") -> tuple[int, int]:
    """Return NELM and NSW values from INCAR."""
    file_in = Path(path) / "INCAR"
    lines = _read_text_lines(file_in)
    nelm_in = _extract_incar_int(lines, "NELM", 60)
    nsw_in = _extract_incar_int(lines, "NSW", 0)
    return nelm_in, nsw_in


def cycles_osz(path: str = ".") -> tuple[int, int]:
    """Return the last electronic and ionic step counts from OSZICAR."""
    file_in = Path(path) / "OSZICAR"
    if not file_in.is_file():
        return 0, 0
    ionic = None
    for line in reverse_lines(file_in):
        step = re.match(r"\s*(\d+)\s+.*?\bF\s*=", line)
        if step:
            ionic = int(step[1])
        elif ionic is not None:
            electronic = re.match(r"\s*[A-Za-z0-9_-]+:\s*(\d+)\b", line)
            if electronic:
                return int(electronic[1]), ionic
    return 0, 0


def converge_and_finish(path: str = ".") -> list[str]:
    """Return ['Yes'|'No', 'Yes'|'No'] for convergence and normal finish."""
    outcar = Path(path) / "OUTCAR"
    if not outcar.exists():
        return ["No", "No"]

    summary = summarize_convergence(outcar)
    finished = "Yes" if summary.finished else "No"
    return ["Yes" if summary.converged else "No", finished]


def get_calc_status(path: str = ".") -> JobCalcStatus:
    """Summarize the local VASP calculation state for one working directory."""
    calc_dir = Path(path).resolve()
    nelm_in, nsw_in = cycles_in(calc_dir)
    nelm_osz, nsw_osz = cycles_osz(calc_dir)
    convergence, finish = converge_and_finish(calc_dir)

    warning = None
    if nsw_osz >= 5 and nelm_osz == nelm_in and nelm_in > 0:
        warning = "Electronic steps reached NELM; check convergence."

    return JobCalcStatus(
        calc_dir=calc_dir,
        incar_exists=(calc_dir / "INCAR").is_file(),
        oszicar_exists=(calc_dir / "OSZICAR").is_file(),
        outcar_exists=(calc_dir / "OUTCAR").is_file(),
        nelm_incar=nelm_in,
        nsw_incar=nsw_in,
        nelm_oszicar=nelm_osz,
        nsw_oszicar=nsw_osz,
        converged=(convergence == "Yes"),
        finished=(finish == "Yes"),
        warning=warning,
    )


def check_one_job(path: str = ".") -> None:
    status = get_calc_status(path)
    print(
        f"{status.calc_dir}\tNSW_INCAR:\t {status.nsw_incar} \t NSW_OSZICAR:\t {status.nsw_oszicar} \t "
        f"Converge:\t {'Yes' if status.converged else 'No'} \t Finish:\t {'Yes' if status.finished else 'No'}"
    )
    if status.warning:
        print(f"Warning: {status.warning}")


def list_slurm_jobs(user_id: str | None = None) -> list[SlurmJob]:
    """Return current Slurm jobs for a user using a parseable squeue format."""
    user = user_id or getpass.getuser()
    output = _run_command(["squeue", "-h", "-u", user, "-o", "%i|%T|%j|%Z"])
    jobs: list[SlurmJob] = []
    for line in output.splitlines():
        if not line.strip():
            continue
        parts = line.split("|", 3)
        if len(parts) != 4 or not re.match(r"^\d", parts[0].strip()) or not parts[1].strip() or not Path(parts[3].strip()).is_absolute():
            raise RuntimeError("Invalid squeue record. Job cache not updated.")
        job_id, state, name, work_dir = parts
        jobs.append(SlurmJob(job_id=job_id.strip(), state=state.strip(), name=name.strip(), work_dir=work_dir.strip() or None))
    return jobs


def get_slurm_job(job_id: str) -> SlurmJob:
    """Read one Slurm job record from scontrol."""
    output = _run_command(["scontrol", "show", "job", str(job_id)])
    flat = output.replace("\n", " ")

    def extract(field: str) -> str | None:
        match = re.search(rf"\b{field}=(.*?)(?=\s+\w+=|$)", flat.strip())
        return match.group(1) if match else None

    return SlurmJob(
        job_id=str(job_id),
        state=extract("JobState"),
        name=extract("JobName"),
        work_dir=extract("WorkDir"),
        raw=output,
    )


def get_slurm_job_state(job_id: str | int) -> str | None:
    """Return the Slurm state string for one job ID."""
    return get_slurm_job(str(job_id)).state


def get_slurm_jobs_by_state(user_id: str | None = None) -> dict[str, list[SlurmJob]]:
    """Group current Slurm jobs by their queue state."""
    grouped: dict[str, list[SlurmJob]] = {}
    for job in list_slurm_jobs(user_id):
        key = job.state or "UNKNOWN"
        grouped.setdefault(key, []).append(job)
    return grouped


def get_id_slurm(user_id: str) -> list[str]:
    """Compatibility wrapper returning only job IDs."""
    return [job.job_id for job in list_slurm_jobs(user_id)]


def get_dir_slurm(job_id: str) -> str | None:
    """Compatibility wrapper returning the job working directory."""
    return get_slurm_job(str(job_id)).work_dir


def get_id_qstat(user_id: str) -> list[str]:
    """Legacy compatibility stub; returns an empty list when qstat is unavailable."""
    if shutil.which("qstat") is None:
        return []
    output = _run_command(["qstat", "-u", user_id])
    list_out = output.splitlines()[2:]
    return [line.split()[0] for line in list_out if line.split()]


def get_dir_qstat(job_id: str) -> str | None:
    """Legacy compatibility stub for non-Slurm systems."""
    if shutil.which("qstat") is None:
        return None
    output = _run_command(["qstat", "-j", str(job_id)])
    for line in output.splitlines():
        if "workdir" in line.lower():
            return line.split(":", 1)[1].strip()
    return None


def load_job_record(report: str | Path = DEFAULT_REPORT) -> dict[str, str]:
    record_path = Path(report)
    if not record_path.exists():
        return {}
    result: dict[str, str] = {}
    with record_path.open(encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if ":" not in line:
                continue
            job_id, job_path = line.rstrip().split(":", 1)
            result[job_id.strip()] = job_path.strip()
    return result


def write_job_record(records: dict[str, str], report: str | Path = DEFAULT_REPORT) -> None:
    record_path = Path(report)
    record_path.parent.mkdir(parents=True, exist_ok=True)
    def order(job_id: str):
        return (0, int(job_id)) if job_id.isdecimal() else (1, job_id)

    tmp = NamedTemporaryFile(mode="w", dir=record_path.parent, encoding="utf-8", delete=False)
    try:
        with tmp:
            for job_id in sorted(records, key=order):
                tmp.write(f"{job_id}:{records[job_id]}\n")
        Path(tmp.name).replace(record_path)
    finally:
        Path(tmp.name).unlink(missing_ok=True)


def update_record(user_id: str | None = None, report: str | Path = DEFAULT_REPORT) -> dict[str, str]:
    """Refresh the local cache of Slurm job IDs to working directories."""
    records = load_job_record(report)
    for job in list_slurm_jobs(user_id):
        if job.work_dir:
            records[job.job_id] = job.work_dir
    write_job_record(records, report)
    return records


def get_path(job_id: str | int, report: str | Path = DEFAULT_REPORT) -> str | None:
    """Return the cached job path, allowing partial numeric job IDs."""
    records = update_record(report=report)
    job_id_str = str(job_id)
    if job_id_str in records:
        return records[job_id_str]
    matches = [key for key in records if key.startswith(job_id_str)]
    if not matches:
        return None
    if len(matches) > 1:
        raise ValueError(f"Ambiguous job prefix {job_id_str!r}. Specify the full job ID.")
    return records[matches[0]]


def get_job_status(job_id: str | int, report: str | Path = DEFAULT_REPORT) -> dict[str, str | bool | None]:
    """Return queue and calculation status for one Slurm job ID."""
    job_id_str = str(job_id)
    work_dir = get_path(job_id_str, report=report)
    queue_job = None
    try:
        queue_job = get_slurm_job(job_id_str)
    except RuntimeError:
        queue_job = None

    result: dict[str, str | bool | None] = {
        "job_id": job_id_str,
        "state": queue_job.state if queue_job else None,
        "name": queue_job.name if queue_job else None,
        "work_dir": work_dir or (queue_job.work_dir if queue_job else None),
        "converged": None,
        "finished": None,
        "warning": None,
    }

    calc_path = result["work_dir"]
    if isinstance(calc_path, str) and calc_path:
        calc_status = get_calc_status(calc_path)
        result["converged"] = calc_status.converged
        result["finished"] = calc_status.finished
        result["warning"] = calc_status.warning

    return result


def slurm_jobs_for_directory(calc_dir: Path, user: str) -> list[tuple[str, str]]:
    """Match resolved working directories. Invalid output is never an empty queue."""
    output = _run_command(["squeue", "-h", "-u", user, "-o", "%i|%T|%Z"])
    requested = calc_dir.resolve()
    matches = []
    for line in output.splitlines():
        if not line.strip():
            continue
        fields = [part.strip() for part in line.split("|", 2)]
        if len(fields) != 3 or not all(fields) or not fields[0][0].isdigit() or not Path(fields[2]).is_absolute():
            raise RuntimeError("squeue returned an invalid job ID, state or working directory")
        job_id, state, directory = fields
        if Path(directory).resolve() == requested:
            matches.append((job_id, state))
    return matches


def log_was_killed(log_path: Path, tail_lines: int = 100) -> bool:
    """Read only the requested tail of vasp.log."""
    if not log_path.is_file():
        return False
    return any("KILLED BY SIGNAL:" in line for line in islice(reverse_lines(log_path), max(0, tail_lines)))


@dataclass(frozen=True)
class JobInspection:
    directory: Path
    user: str
    queue: str
    jobs: tuple[tuple[str, str], ...] = ()
    summary: ConvergenceSummary | None = None
    killed: bool | None = None

    def as_dict(self) -> dict:
        """Report observations separately. Unknown observations are null."""
        result = dict(schema_version=1, directory=str(self.directory), user=self.user,
                      queue=self.queue, jobs=[dict(job_id=i, state=s) for i, s in self.jobs],
                      output=None)
        s = self.summary
        if s is not None:
            evidence = s.outcar_exists and s.nsw_known and s.nelm > 0 and s.electronic_step > 0
            result["output"] = dict(
                path=str(s.outcar_path), exists=s.outcar_exists, killed_marker=self.killed,
                finished_marker=s.finished if s.outcar_exists else None,
                converged=s.converged if evidence else None,
                mode=s.mode if evidence else None,
                nsw=s.nsw if s.nsw_known else None, nelm=s.nelm or None,
                ionic_step=s.ionic_step or None, electronic_step=s.electronic_step or None,
                reason=s.reason if evidence or not s.outcar_exists else "Insufficient OUTCAR evidence.",
            )
        return result


def inspect_calculation(directory: str | Path, *, user: str | None = None,
                        skip_slurm: bool = False, outcar: Path | None = None) -> JobInspection:
    """Inspect a folder without changing tracking lists, caches or calculations."""
    folder = Path(directory).expanduser().resolve()
    if not folder.is_dir():
        raise NotADirectoryError(f"Calculation directory does not exist: {folder}")
    user = user or getpass.getuser()
    if not skip_slurm:
        jobs = slurm_jobs_for_directory(folder, user)
        if jobs:
            return JobInspection(folder, user, "active", tuple(jobs))
    path = outcar if outcar is not None else folder / "OUTCAR"
    if path.exists() and not path.is_file():
        raise ValueError(f"Expected an OUTCAR file: {path}")
    summary = summarize_convergence(path)
    log = folder / "vasp.log"
    killed = log_was_killed(log) if log.is_file() else None
    return JobInspection(folder, user, "skipped" if skip_slurm else "not_listed",
                         summary=summary, killed=killed)
