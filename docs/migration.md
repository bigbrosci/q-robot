# Migrating to the grouped Q-Robot actions

Use the launcher from this checkout. It resolves the selected script relative to
the repository and runs it in the specified calculation directory. Add only
`bin/` to PATH for the standard interface.

## POTCAR settings

`qr pp` and Inputs Prep use the saved Q-Robot library first, followed by
`QROBOT_POTCAR_DIR`, `QROB_POTCAR_DIR`, `~/.q-robot/potcars`, then
`~/.qrob/potcars`, before older viewer discovery. A broken explicit path
should be corrected with `qr pp --library PATH`. Old books-based CLI
installations remain a last fallback for writing. Configure a library
to use the [shared defaults](../actions/USAGE.md#qr-pp).

Until the first save, the desktop and CLI can read the previous
`~/.p4vasp/resources/potcar.json`. New saves use
`~/.q-robot/resources/potcar.json` and leave other applications' settings alone.

Use `qr web` for the offline browser viewer. Use `qr web --guest` for a Chrome guest window. The name web is now reserved.
For a local folder named web, use `qr ./web` or `qr view web`.

The new read-only action `qr dft FILE` returns JSON. Use `qr view ./dft`
to open a directory named dft. The older commands remain available.

Use `qr summary DIR --json` to inspect local results. Open a folder named summary with `qr ./summary`.

The new `qr wulff` command creates a cluster. Use `qr ./wulff` for a directory named wulff.

## Find a command

| Command | Scope |
| --- | --- |
| `q-robot list` | 76 primary actions |
| `q-robot list --group structure` | Structure creation and editing |
| `q-robot list --group inputs` | VASP inputs and training data |
| `q-robot list --group analysis` | Calculation outputs, geometry, bands and DOS |
| `q-robot list --group thermochemistry` | Entropy, free energy and zero-point energy |
| `q-robot list --group visualization` | Plots |
| `q-robot list --group jobs` | Job status, automation and file operations |
| `q-robot list --group extensions` | Four specialized research tools |
| `q-robot list --group compatibility` | Four older names |
| `q-robot list --all --json` | All 84 names, with group and relative script path |

All Python and Bash entry points live in six [functional folders](../actions/README.md).
The old `actions_py/` and `actions_bash/` directories have been removed.
Replace direct paths in scripts with the grouped paths printed by `qr show NAME`.
Replace the two old PATH entries with Q-Robot's `bin/` for the launcher.
The four research links in `extensions/` remain available.
For instance, `qr show in` points to `actions/inputs/in.py` and `qr show get_G_NxHy`
points to `actions/thermochemistry/get_G_NxHy.py`.
Keep symlinks enabled when cloning or copying the tree. The launcher accepts an
explicit name from any group. Use `q-robot show --json NAME` to inspect it.
The replacement field provides the preferred command for an older name.

## Equivalent invocations

Run an action directly with `qr NAME ARGS`. For example, use
`qr check_converge DIR --skip-slurm`. The old `qr run NAME ARGS` form still works.
Place launcher options first, as in `qr --dry-run check_converge DIR`.
Use `qr ./NAME` or `qr view NAME` to open a file or directory named like an action.

The examples below show arguments after `qr`.

| Old | Preferred | Behavior |
| --- | --- | --- |
| `in` | `get_incar --defaults` | Write default INCAR without a GUI. Bare get_incar opens the GUI. |
| `in neb` | `get_incar neb` | Pass tasks through to the shared INCAR builder. |
| `plot_neb rxn --dirs 00,01,02,03` | `plot_dft --type neb --name rxn --dirs 00,01,02,03` | Keep image order and output prefix. |
| `plot_lienar` | `plot_dft --type linear -i data.csv --x-column De --y-column Ea -o data.png` | Preserve the older defaults. Both column names can be changed together. |
| `wrap_atoms POSCAR` | `center_atoms POSCAR --in-place` | Overwrite the original. Omit --in-place to write POSCAR_centered separately. |

## Research extensions

- `get_gas_N2` assumes a Ru/N structure and two N atoms.
- `get_top_sites` excludes N and H and writes GA_dict.txt and GA_matrix.csv.
- `get_G_NxHy` uses its own spin and symmetry assumptions, a 100 cm⁻¹ floor
  and a default temperature of 400 K.
- `model_sim` generates nitrogen adsorption candidates on a four-layer
  bimetallic (111) slab. It creates directories and writes structures.

## File handling and scientific differences

- expand, get_z, pp, center_atoms, wrap_atoms and vtotav now return nonzero on
  missing input. An invalid vtotav axis is rejected. A failed POTCAR assembly
  leaves the previous file in place. Always check output files as well as status.
- bk.sh retains the source and refuses an existing archive. bader.sh preserves
  AECCAR files and CHG. It refuses an existing CHGCAR_sum. Only --cleanup
  removes the newly generated sum after a successful analysis. Set BADER_BIN
  to the path of a compatible executable outside x86-64 Linux.
- get_mag and get_mag_ase use zero-based atom indices. get_mag.sh accepts
  one-based row numbers or all. swap_atoms changes positions. switch_atoms
  changes chemical identities.
- dire2cart backs up the source and replaces its constraints. For a separate
  converted file that retains selective flags and omits velocities, use reformat.
- check_converge can append status lists. autocheck.sh may resubmit jobs even
  with --once. Use Bash 4 or newer for its associative arrays. Only operate a
  scheduler under explicit authorization.

## Archived files

The local tag `archive/before-cleanup` identifies merge commit `f42fae3`.
It preserves 259 files under legacy/, four under deprecated/, the older
250-file friends/vtst/ bundle and update.sh. The active VTST scripts remain
in friends/vtstscripts-1040/. The tag is local. The commit also remains in
the branch history.

Examples of archive-only workflows include the Ru45 microkinetic scripts,
AB slab utilities, Quantum ESPRESSO helpers, literature tools and older
Gaussian conversions. Some require their original dependencies or layout.
Inspect the archived files without modifying the current checkout.

```bash
git ls-tree -r --name-only f42fae3 -- legacy deprecated friends/vtst
git show f42fae3:legacy/README.md
```

The retired update.sh staged the entire worktree and attempted to push main.
Use explicit Git staging, review and publication steps instead.
