# Q-Robot actions

Python and Bash commands live together by purpose. Use `qr list --all` to
see all 80 commands and `qr show NAME` to check arguments, effects and
the implementation path before running a command.

| Folder | Python | Bash | Purpose |
| --- | ---: | ---: | --- |
| [structure](structure/) | 28 | 0 | Build, convert, edit and displace structures |
| [inputs](inputs/) | 11 | 0 | Prepare VASP inputs, k-points and training data |
| [analysis](analysis/) | 18 | 4 | Measure geometry and extract energies, charges, bands and DOS |
| [thermochemistry](thermochemistry/) | 7 | 1 | Calculate entropy, zero-point corrections and free energies |
| [visualization](visualization/) | 4 | 0 | Plot DFT, NEB, linear fits and work functions |
| [jobs](jobs/) | 2 | 5 | Check, monitor and manage jobs and calculation files |

Counts include research tools and older command names. They exclude
shared modules, the atom selector import shim and the Linux Bader executable
in `analysis/`. The interactive structure viewer lives in [viewer](../viewer/).

## Discover and run

```sh
qr list --group structure
qr list --group extensions
qr list --group compatibility
qr show get_top_sites
qr run --dry-run get_abc
```

The six regular groups list 72 core commands. The four research tools
and four compatibility commands retain their own discovery filters even
though each file now lives with related tools. For example, `plot_neb`
is listed under compatibility and lives beside `plot_dft` in visualization.

## Maintain a command

Edit the grouped file. [registry.py](registry.py) defines the functional
folders in `FUNCTIONS`, the research set in `EXTENSIONS` and old names in
`REPLACEMENTS`. [catalog.py](catalog.py) formats the metadata for the launcher.
Keep the original paths in `actions_py/`, `actions_bash/` and `extensions/`
as relative links only. See [usage](USAGE.md) and the [migration guide](../docs/migration.md).
