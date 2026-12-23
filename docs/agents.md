# Running Q-Robot from an agent

For headless previews use `q-robot POSCAR -o preview.png --no-clobber`
in the calculation directory. Check the exit code and PNG. Omitting `-o` opens a desktop window. See [setup](visualization.md).

Use an argument list and an explicit calculation directory. The launcher does
not require a shell or a running service. Activate the scientific environment
first. For a command that only reads a calculation, start with

```bash
q-robot list --read-only --json
q-robot show --json get_abc
qr --json --read-only --cwd ./calculation get_abc
```

## DFT inspection

Use `qr --read-only dft CONTCAR --pair 0 1` with zero-based indices.
Plain dft stdout is JSON. With launcher --json, parse the stdout field of the
successful envelope once more. See [catalysis](catalysis.md). Record the
original path and file hash separately. A report contains only the basename.
Avoid loading grids or all bands into a prompt. Never treat a geometry
measurement as convergence evidence.

## Calculation summaries

```bash
qr summary run_dir --json
qr --read-only --json summary run_a run_b
qr summary runs --children --structures --json > runs.json
```

The first and third forms emit a `qrobot.summary.v1` object with a `runs`
array. The second wraps it under `data`. Check the exit code and each
row separately. An empty directory scan returns an empty array. Children
are immediate nonhidden directories, excluding symlinks. Scheduler state
is always unchecked. No result authorizes resubmission.

- `missing` means no OUTCAR. `error` means a folder or file access problem.
  `incomplete` means no final timing marker. A job may still be active.
- `converged` requires final timing, iteration and electronic evidence,
  plus an accuracy marker for recognized relaxations. `limit_reached`
  means a recorded NELM or relaxation NSW limit without the corresponding
  convergence marker. Other completed outputs are `unconfirmed`.
- Parameters come from the first 4,000 OUTCAR lines. Results use the last
  20,000 lines and diagnostics also check 200 trailing vasp.log lines.
  Inspect warnings and diagnostics even for converged rows. Missing data
  are null. Steps are last observed indices. Energies are separate
  `sigma0_eV` and `toten_eV` values. `max_force_eV_A` includes fixed atoms.
- EIGENVAL and [DOSCAR](https://vasp.at/wiki/index.php/DOSCAR) fields
  describe headers only. No band gap or spectral completeness is inferred.
- Reports contain absolute paths. Optional structures include raw CONTCAR
  or fallback POSCAR text up to 1 MiB each. Check provenance before sharing
  or comparing results, particularly for copied or restarted calculations.

## Job inspection

```bash
qr --read-only --json job_status ./calculation
qr --read-only --json job_status ./calculation --skip-slurm
```

Check the exit code first. On success read `data.schema_version` (currently 1),
`directory`, `user`, `queue`, `jobs` and `output` inside the launcher’s `data` object.
A successful inspection can describe an unfinished or failed calculation.

| queue | Meaning |
| --- | --- |
| active | Matching jobs appear in jobs with job_id and state. Output is null and files are left unread. |
| not_listed | No matching job was listed under the selected user. Check output evidence separately. |
| skipped | Local files only. Queue activity is unknown. |

Output includes the OUTCAR path, existence, mode, NSW, NELM, ionic and
electronic steps, reason, converged, finished_marker and killed_marker.
Null means unknown. A killed log can coexist with an OUTCAR convergence
marker. Escalate conflicting evidence for review. Never infer permission to
restart from this report. A failed queue query returns a nonzero status.
Keep the error and stop instead of retrying with --skip-slurm.

See the [job and module review](job-brain-review.md) for remaining limits.

## Discovery

`list --json` returns an array. `show --json NAME` returns a single record.
Add `--all` to list research extensions and compatibility names. Use
`--group GROUP` to narrow the list. All records include these fields.

| Field | Meaning |
| --- | --- |
| name, group, script | Stable command name, functional group and source path relative to the checkout |
| description, usage | Purpose and representative invocation or argument pattern |
| required_inputs | File conventions and conditions, including alternatives and mode-specific inputs |
| outputs | Default outputs or descriptions of variable outputs |
| dependencies | Additional packages or programs beyond the Python standard library |
| effects | Possible operations across modes, including optional switches |
| requires_confirm | Whether the launcher requires --confirm before the action name |

A compatibility record also has a replacement. Usage strings can contain
placeholders. Build the arguments explicitly. Discovery and previews do not
inspect the working files or validate the scientific assumptions.

The effects vocabulary includes read, write, overwrite_input, move, delete,
edit_repository, submit and interactive. The read-only filter accepts only a
record whose effects are exactly `["read"]`. It is a command selection check.
It does not sandbox subprocesses or prevent Python and libraries from creating
caches. Direct script calls bypass the launcher.

## Execution

Place all launcher switches before the command name. The dry run returns
action, cwd, argv, effects and requires_confirm. It never starts the action.
For ordinary execution the process status follows the script. JSON mode
returns action, returncode, stdout and stderr. Error responses from the
launcher carry error and returncode. Parse JSON even on a nonzero exit.

```python
import json
import subprocess
from pathlib import Path


def inspect_cell(folder):
    folder = Path(folder).resolve(strict=True)
    if not any((folder / name).is_file() for name in ("CONTCAR", "POSCAR")):
        raise FileNotFoundError("Expected a structure file")
    process = subprocess.run(
        ["qr", "--json", "--read-only", "--cwd", str(folder), "get_abc"],
        capture_output=True, text=True, timeout=60,
    )
    result = json.loads(process.stdout)
    if process.returncode:
        raise RuntimeError(result.get("error") or result.get("stderr") or result["stdout"])
    return result["stdout"]
```

The output streams contain text. Verify expected files and their contents
before continuing. Use plain mode for large streaming output. In JSON mode,
stdin is closed, plots use a noninteractive backend, and wf_plot receives
--no-show. Supply layer numbers to switch_layers. For get_incar, pass tasks,
--defaults or --list. Use job_path instead of ej.sh.

The checker can write tracking lists. With `check_converge --automation`,
10 means scratch, 11 means rerun, and 12 means completed. A running job can
return 0. Read the status message. Never infer authorization to submit, move,
or delete files from a status code or a preview. See the
[migration guide](migration.md) for command-specific effects.
