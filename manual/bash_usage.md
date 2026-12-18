# Bash helper scripts

Bash commands share [functional folders](../actions/README.md) with Python tools.
Use `qr show NAME.sh` to check a script or follow [setup](../install/INSTALL.md)
for direct invocation.

## 中文说明
Bash 和 Python 脚本按功能存放在 `actions/` 下。使用 `qr show NAME.sh` 查看用法和路径。

## Per-script usage

### `autocheck.sh`
- **Purpose:** Monitor one or more VASP folders through Slurm and automatically resubmit failed jobs every 30 minutes.
- **Usage:** `nohup autocheck.sh job_list.txt > autocheck.log 2>&1 &` or `nohup autocheck.sh FOLDER [FOLDER ...] > autocheck.log 2>&1 &`
- **Details:** In job-list mode, put one calculation folder on each line; relative paths are interpreted relative to the list file. Active jobs are left unchanged. Converged folders are removed atomically from `job_list.txt` and appended to `job_done.txt` in the same directory. Scratch failures run `sbatch run_vasp_single`; failures after multiple ionic steps first run `save_calculations.sh` and then submit. Use `--interval SECONDS` to change the period or `--once` for one check without waiting.

### `bader.sh`
- **Purpose:** Produce charge-summing input before running the VTST `bader` utility.
- **Usage:** `bader.sh [--cleanup]`
- **Details:** Runs `chgsum.pl AECCAR0 AECCAR2` to generate `CHGCAR_sum`, then invokes `bader CHGCAR -ref CHGCAR_sum`. Set BADER_BIN for an external executable. An existing sum stops the command. --cleanup removes only the newly created sum after success.

### `bk.sh`
- **Purpose:** Safely back up a file or directory by creating a gzipped `.tar.gz` archive and keeping the original. Existing archives are never overwritten.
- **Usage:** `bk.sh <file-or-dir>`
- **Details:** Checks for existence, archives the target, and reports the archive path.

### `ej.sh`
- **Purpose:** Enter the working directory of a Slurm job (uses `scontrol`).
- **Usage:** `ej.sh <job-id>`
- **Details:** Reads the `WorkDir` of the job, cds into it, and optionally drops you into a shell for inspection.

### `get_mag.sh`
- **Purpose:** Extract magnetization entries from `OUTCAR` for particular atoms or the entire block.
- **Usage:** `get_mag.sh <atom-index> [index …]` or `get_mag.sh all`
- **Details:** Assumes `OUTCAR` plus `CONTCAR` (preferred) or `POSCAR` are present; the script prints the requested lines from the last magnetization block.

### `get_ts.sh`
- **Purpose:** Pick a transition-state image from multiple NEB directories for follow-up frequency calculations.
- **Usage:** `get_ts.sh`
- **Details:** Calls `liste.sh`, sorts the energies numerically (`sort -g`), and prints the highest-energy line.

### `liste.sh`
- **Purpose:** Display the most recent energy for jobs in `list`, or scan subdirectories when `list` is absent.
- **Usage:** `liste.sh`
- **Details:** If a `list` file exists, it reads job names from there; otherwise it falls back to scanning subdirectories like the old `ta.sh`. It prints one tab-separated `<job> <energy>` line per matching `OUTCAR`.

### `rmall.sh`
- **Purpose:** Unified cleanup helper for light or deep VASP file removal.
- **Usage:** `rmall.sh [light|deep] [--dry-run]`
- **Details:** `light` removes logs and common temporary outputs; `deep` removes everything from `light` plus large charge/wavefunction files such as `CHG*`, `WAVE*`, `AE*`, `DOS*`, and `PRO*`. Use `--dry-run` to preview matches before deletion.

### `save_calculations.sh`
- **Purpose:** Archive the main output files by appending a suffix, keeping the current run’s data intact.
- **Usage:** `save_calculations.sh [tag]`
- **Details:** Moves `CONTCAR`, `POSCAR`, `OUTCAR`, `DOSCAR`, `XDATCAR`, `OSZICAR`, and `vasprun.xml` to versions with the tag (or an auto-incremented number) and copies the tagged `CONTCAR` back to `POSCAR` (falls back to the saved `POSCAR` if `CONTCAR` is empty). Refuses to overwrite existing tagged files, skips missing files, and exits 1 when nothing usable was found, so `autocheck.sh` does not resubmit.

### `zpe.sh`
- **Purpose:** Estimate the zero-point energy correction from `OUTCAR` vibrational frequencies.
- **Usage:** `zpe.sh [OUTCAR]`
- **Details:** Sums the real-mode `f  =` energies of the first mode block only (NWRITE=3 repeats ignored), divides by 2000, and prints the value.

## Tips
- These scripts are most reliable when run from the same directory that contains the VASP outputs they read or modify.
- Check the relevant folder in `actions/` if you need to tweak a script for your scheduler or naming conventions; they are intentionally simple so you can adapt them quickly.

### 中文说明
确保在包含 `OUTCAR`/`CONTCAR` 的目录下运行这些脚本，必要时根据你的作业系统调整脚本内容。本手册为集中式文档，其内容与 `manual/usage_py.md` 配合使用，可快速了解全部 Bash 与 Python 工具。
