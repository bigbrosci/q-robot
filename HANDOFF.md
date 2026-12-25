# Q-Robot Handoff

For cluster POTCAR setup use [install_cluster.sh](install/INSTALL.md#clusters-with-python-3).
Check each machine with `qr --read-only pp --list Cu`. Keep licensed libraries
and personal settings outside Git.

On macOS or Ubuntu 24.04+, run `bash install/install.sh` in the checkout
and reopen the terminal. See [installation](install/INSTALL.md). Rebuild
on each device. Do not transfer .qrobot environments between machines.

Use `qr dft CONTCAR --slab` or desktop Structure → Measure for surface geometry.
See [catalysis](docs/catalysis.md) before importing HDF5 or transferring JSON
between devices. Install py4vasp-core in the scientific interpreter for HDF5.

Open Welcome with `qr web`, then select Structure. Try `qr web --guest` for a Chrome guest window. For a standalone copy, transfer the
complete `web/` folder including vendor files and open index.html. See
[Q-Robot Web](docs/web.md) for format limits and checks.

Build a nanoparticle with `qr wulff Cu --atoms 300` or desktop
[Modeling → Wulff Construction](docs/wulff.md).

Compare local calculations with `qr summary runs --children`. Add `--json`
for the [report format](docs/agents.md#calculation-summaries) and `--structures` to
include geometries for the offline web viewer.

Use `qr --read-only --json job_status DIR` for job inspection. Offline,
append `--skip-slurm` and treat queue activity as unknown. See the
[report format](docs/agents.md#job-inspection) and [review](docs/job-brain-review.md).

Run actions with `qr NAME ARGS` or preview with `qr --dry-run NAME ARGS`.
**Shortcuts** shares the F1 bindings. **Resources** reads the offline
`viewer/data/resources/learning.json` library. The **Links** button opens
the existing website manager. No other checkout is needed.
Use **Scripts** or Ctrl+K → Scripts for read-only action usage in both editions.
Run `qr FILE` to open a structure or `qr FILE -o image.png` to export.
In **AI Assistant**, the structure summary and conversation copy buttons
sit immediately before Save. The switch and model share one row.
Find **Open** below the Welcome quote or in the Structure canvas.
**Q-Robot updates** checks GitHub for same-major releases. Test on a clean
`main` checkout only. Set `QROBOT_NO_UPDATE_CHECK=1` for offline startup.
For GTK4 and headless PNGs, use [the bundled viewer](docs/visualization.md).
Install dependencies per machine and use QROBOT_VIEWER_PYTHON when needed.
Check `qr --version` for v1.0.0. The Community desktop shows five
Professional previews with disabled controls. Click **Activate** below a
preview or in the sidebar below **Support** to open the
five-step registration guide. Copy ID works before setup.
Typing and Paste are always available. Verification requires the issuer key. After activation use Settings → General
for renewal. For the local pilot run
`python -m licensing demo`. See [licensing](docs/licensing.md) for persistent
offline registration and annual renewal. An active license can be updated
from Settings → General → Renew Professional. Install cryptography>=41 in both Pythons.
Run `viewer/.venv-macos/bin/python viewer/test/testV2Community.py` on a Mac
with the viewer installed to check navigation with a temporary structure.

The earlier full viewer used Structure or Modeling → Inputs Prep. → Run. Configure the
POTCAR library and local VASP/MPI paths per machine in Settings → General.
For molecular UFF set QROBOT_SCIENCE_PYTHON to a Python with RDKit and ASE.
See [Run methods](docs/visualization.md#run-methods).

## Start Here

Open the actual Q-Robot checkout, then read [AGENTS.md](AGENTS.md) and the current
summary in [PROJECT_MEMORY.md](PROJECT_MEMORY.md). The shorthand "开工" means
this handoff procedure. Continue the user's specified task; with no pending
task, report readiness rather than inventing a calculation to run.

Run these read-only checks from the checkout:

```bash
pwd
git status --short
python3 --version
command -v python3
```

Read the relevant implementation and applicable local skill. An open IDE tab
does not change the requested project. APARE is an external reference project;
its MKM parameters, model states, and instructions are not Q-Robot defaults.

## Repository Map

| Area | Purpose |
| --- | --- |
| bin/q-robot | Terminal and agent launcher. See [README](README.md) for JSON and preview examples. |
| actions/ | [All commands by function](actions/README.md), registry and launcher helpers |
| extensions/ | Links to research tools available through `list --group extensions` |
| docs/ | [Migration guide](docs/migration.md) and archive location |
| brain/ | Shared parsers, parameter data, and helpers |
| tests/ | Parser and analysis regression checks (`tests/test_upgrade_2026_12.py` covers the 2026-12 fixes) |
| reports/ | Local, git-ignored Slurm job-record cache (`$QROB_JOB_REPORT` overrides) |
| install/ | Shell setup snippets and qrob_env.yml |
| incar_gui/ | Separate Flask INCAR interface; see its INTRODUCTION.md |
| manual/ | Broader and historical documentation; verify examples against code |
| .agents/skills/ | Reusable input-preparation and job-triage methods |

## Environment and Portability

The maintained environment recipe is [install/qrob_env.yml](install/qrob_env.yml)
(Python 3.11), with shell snippets [install/bashrc](install/bashrc) and
[install/zshrc](install/zshrc). Add bin/ to PATH for the launcher. Preserve relative
links when copying the checkout. Older scripts can use the direct setup snippets.
Review shell snippets for this machine before sourcing them. Do not assume
another user's absolute paths, environment, private POTCAR library, or Slurm
commands are available. No installation or shell-profile change is automatic.

## Common Commands

From the checkout, set DIR to the intended calculation directory.

```bash
bin/q-robot list --read-only --json
bin/q-robot list --all --json
bin/q-robot show --json reformat
bin/qr --dry-run --json --cwd "$DIR" reformat POSCAR d
```

See the [agent guide](docs/agents.md) for execution modes. The preview does not write files. See [usage](actions/USAGE.md) for
conversion details. The separate get_potcars.py is external to this repository.

For code changes, use the relevant existing tests from the checkout:

```bash
python3 -m pytest -q tests/test_cli.py tests/test_outcar_readers.py
python3 -m pytest -q tests/test_analysis_efficiency.py
```

Scale verification to the change. Documentation-only edits need link and diff
checks, not physical calculations. A syntax check with Python 3.5 grammar is
not execution on Python 3.5; record the actual interpreter tested. Scheduler
fixtures do not prove live-cluster success.

## Job and Data Boundaries

Check queue state and calculation evidence before recommending a rerun.
check_converge.py can append tracking files even though it does not submit jobs;
--skip-slurm does not prove a job is inactive. autocheck.sh can save and submit
jobs even with --once. Use the job-triage skill before touching these workflows.
Preserve raw files and existing failure records. Submit or resubmit only when
requested by the user. Do not include credentials or private POTCAR contents
in handoff records.

## Finish a Task

Update PROJECT_MEMORY.md with what changed, why, evidence and validation scope,
and the next action. Keep command behavior in USAGE.md, navigation here, and
reusable procedures in skills. Record incomplete work explicitly; do not turn
a proposal, a successful import, or a previous device's check into acceptance.
