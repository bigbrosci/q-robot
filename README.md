# Q-Robot

VASP tools for preparing structures and inputs, reading calculation outputs,
and managing jobs. One command exposes 70 Python and 10 Bash actions to
terminal users and agents.

## Start here

From the checkout, use Python 3.10 or newer. Discovery and previews need only
the standard library. See [installation](install/INSTALL.md) for the scientific
environment and optional direct script access.

```bash
export PATH="$PWD/bin:$PATH"
q-robot list magnetization
q-robot show reformat
q-robot run get_incar --list
```

To try a complete example with ASE installed, work in a fresh directory.

```bash
work=$(mktemp -d)
q-robot run --cwd "$work" get_metal_bulk Cu fcc --a 3.6
q-robot run --cwd "$work" reformat POSCAR d
q-robot run --cwd "$work" get_abc
```

The first command after directory creation writes POSCAR. The next writes
POSCAR_direct beside it. The last prints lattice dimensions, area and volume.

## Agent and batch usage

```bash
q-robot list --json
q-robot show --json zpe
q-robot run --dry-run --json --cwd "$work" reformat POSCAR d
q-robot run --json --cwd "$work" reformat POSCAR d
```

- Place launcher options **before the action name**. Everything after the name
  goes to the script, including flags. Python names accept an optional .py
  suffix. Bash actions require .sh, so zpe and zpe.sh are distinct.
- Discovery reads metadata without running scripts. Use show to inspect usage.
  Some scripts treat --help as input. Detailed dependencies and file lists are
  available for a subset of commands. Check the script when those are absent.
- A launcher dry run prints the working directory and argument vector without
  checking scientific inputs or invoking the action.
- JSON execution closes stdin and captures action, returncode, stdout and
  stderr. Output streams are strings. Check the exit code and expected files.
  Some scripts report errors in text or use special codes, including
  check_converge --automation. Use plain mode for streaming large outputs.
- Unknown actions, missing directories and refused operations return 2 with
  an error field in JSON mode. Interactive shells and the INCAR GUI require
  plain mode. For unattended INCAR use, supply tasks or --list.

Actions run with your permissions. They can overwrite calculation files.
Use a separate work directory, preserve originals, and verify outputs.
The launcher requires --confirm for autocheck.sh, save_calculations.sh,
rmall.sh, bk.sh, bader.sh and update_incar. These can submit jobs, move or
delete files, or modify the codebase. Direct scripts bypass this check.
Never use confirmation as a substitute for authorization.

## Migration and development

The active implementation comes from qrob. Replace the old actions/ PATH
entry with bin/ and use [the current setup](install/INSTALL.md). The older
q-robot scripts, parsers and manual remain in [legacy/](legacy/) for reference.
They may depend on their original layout. The launcher excludes them.

- [Action examples](actions_py/USAGE.md) and [agent guidance](AGENTS.md)
- [Python actions](actions_py/), [shell actions](actions_bash/) and [shared code](brain/)
- [Command inventory](actions_py/catalog.py) and [detailed records](actions_py/registry.py)

Register new commands in the inventory or the detailed registry. Run
`python -m pytest -q` from this checkout. Tests use fixtures and do not
establish live cluster readiness.
