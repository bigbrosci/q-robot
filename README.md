<img align="right" src="viewer/data/icons/io.github.bigbrosci.QRobot.png" width="104" alt="Q-Robot">

# Q-Robot v1.0.0

The **Community Edition** desktop viewer includes Welcome, Structure,
Scripts, Shortcuts, Resources, Support and Settings. Modeling, Inputs Prep., Run, Analysis and AI Assistant
show disabled previews. Choose **Activate** at the bottom of a preview to
open the registration guide.
Code verification requires the issuer’s public key. Try the [annual offline pilot](docs/licensing.md)
with `python -m licensing demo` and a disposable activation code.

This preview changes desktop navigation only. The existing command-line
tools, previously published source and their licenses remain available.
Check the product version with `qr --version`.

Build a nanoparticle with `qr wulff Cu --atoms 300` or desktop
[Modeling → Wulff Construction](docs/wulff.md).

Compare local calculations with `qr summary runs --children`. Add `--json`
for the [report format](docs/agents.md#calculation-summaries) and `--structures` to
include geometries for the offline web viewer.

Inspect catalyst slabs with [Structure → Measure, qr dft and the web viewer](docs/catalysis.md).
Read [the DFT software comparison](docs/dft-software.md) for supported workflows
and proposed extensions. `qr dft vaspout.h5 --quantity energy` uses the optional
py4vasp reader. `qr dft CONTCAR --slab` uses ASE.

Run `qr web` to open the [offline Community web interface](docs/web.md) for POSCAR,
CONTCAR and XYZ files. You can also open [web/index.html](web/index.html)
from a local checkout in a WebGL browser.

Run `qr` to open the viewer, `qr crystal.cif` to open a file, or
`qr molecule.xyz -o preview.png` to export a PNG.
The longer `q-robot` command remains available.
The viewer also reads POSCAR, CONTCAR and other structure formats.
See [viewer setup and GPL license](docs/visualization.md).

VASP tools for preparing structures and inputs, reading calculation outputs,
and managing jobs. The launcher lists 76 core actions in six groups. Four
research extensions and four compatibility names are available on request.

## Start here

On **macOS** or **Ubuntu 24.04+**, run this from the repository root.

```bash
bash install/install.sh
```

Open a new terminal and run `qr` for the desktop, `qr web` for the browser,
or `qr list` for the command catalog. See [prerequisites and options](install/INSTALL.md)
for Homebrew, Intel Macs and manual setup.

For manual use from the checkout, use Python 3.10 or newer. Discovery and previews need only
the standard library. See [installation](install/INSTALL.md) for the scientific
environment and optional direct script access.

```bash
export PATH="$PWD/bin:$PATH"
qr list magnetization
qr list --group structure
qr list --group extensions
qr show reformat
qr get_incar --list
```

Inspect a calculation without updating job lists with
`qr --read-only --json job_status DIR`. Add `--skip-slurm` for local files only.
See the [agent guide](docs/agents.md#job-inspection).

Run scripts directly with `qr NAME ARGS`, for example `qr check_converge DIR`.
Preview with `qr --dry-run check_converge DIR --skip-slurm`. The older
`qr run NAME ARGS` form still works. A bare action name takes priority over
a matching path. Use `qr ./NAME` or `qr view NAME` to open that path.

To try a complete example with ASE installed, work in a fresh directory.

```bash
work=$(mktemp -d)
qr --cwd "$work" get_metal_bulk Cu fcc --a 3.6
qr --cwd "$work" reformat POSCAR d
qr --cwd "$work" get_abc
```

The first command after directory creation writes POSCAR. The next writes
POSCAR_direct beside it. The last prints lattice dimensions, area and volume.

## POTCAR preparation

Set `qr pp --library /path/to/potcars` once per machine. Inspect choices
with `qr pp --list Cu`, then run `qr pp` in a calculation directory to
write POTCAR in POSCAR order. [Personal defaults](actions/USAGE.md#qr-pp)
also apply to Inputs Prep. [Cluster installation](install/INSTALL.md)
requires no desktop environment for this command.

## Agent and batch usage

The [agent guide](docs/agents.md) covers the JSON fields, exit codes, and a
Python example. Use the read-only filter when inspecting a calculation.

```bash
qr list --read-only --json
qr --json --read-only --cwd "$work" get_abc
qr list --all --json
qr show --json zpe
qr --dry-run --json --cwd "$work" reformat POSCAR d
qr --json --cwd "$work" reformat POSCAR d
```

- Place launcher options **before the action name**. The launcher handles a lone
  -h or --help after the name as a request for metadata. Other trailing
  arguments go to the script. Python names accept an optional .py
  suffix. Bash actions require .sh, so zpe and zpe.sh are distinct.
- Discovery reads metadata without running scripts. Use show to inspect usage.
  Each command declares its inputs, outputs, dependencies and possible effects.
  --read-only filters by those declarations. It does not sandbox execution.
- A launcher dry run prints the working directory and argument vector without
  checking scientific inputs or invoking the action.
- JSON execution closes stdin and captures action, returncode, stdout and
  stderr. Output streams are strings. Check the exit code and expected files.
  Some scripts report errors in text or use special codes, including
  check_converge --automation. Use plain mode for streaming large outputs.
- Unknown actions, missing directories and refused operations return 2 with
  an error field in JSON mode. Interactive shells and the INCAR GUI require
  plain mode. For unattended INCAR use, supply tasks, --defaults or --list.

Actions run with your permissions. They can overwrite calculation files.
Use a separate work directory, preserve originals, and verify outputs.
The launcher requires --confirm for autocheck.sh, save_calculations.sh,
rmall.sh, bk.sh, bader.sh and update_incar. These can submit jobs, move or
delete files, or modify the codebase. Direct scripts bypass this check.
Never use confirmation as a substitute for authorization.

## Migration and development

See the [migration guide](docs/migration.md) for old command names, changed
file handling and recovery of historical scripts. The old actions/ PATH entry
should be replaced with bin/. See [installation](install/INSTALL.md).

- [Actions by function](actions/README.md) and [shared code](brain/)
- [Command registry](actions/registry.py) and [agent guidance](AGENTS.md)
- [Python examples](actions/USAGE.md) and [Bash helpers](manual/bash_usage.md)

For a new action, add the executable under its group, register its description,
usage, inputs, outputs, dependencies, effects and group in `actions/registry.py`.
Add tests and run `python -m pytest -q`.
Tests use local fixtures. Verify scheduler behavior separately on the target
cluster before relying on automation.
