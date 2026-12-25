# Q-Robot action usage

Use `qr dft POSCAR --pair 0 1` for slab geometry or `qr dft vaspout.h5 --quantity energy` for a [portable report](../docs/catalysis.md).

Build a nanoparticle with `qr wulff Cu --atoms 300` or desktop
[Modeling → Wulff Construction](../docs/wulff.md).

Compare local calculations with `qr summary runs --children`. Add `--json`
for the [report format](../docs/agents.md#calculation-summaries) and `--structures` to
include geometries for the offline web viewer.

For read-only queue and OUTCAR evidence, use `qr --read-only --json job_status DIR`.
Add `--skip-slurm` for offline inspection. The older `check_converge` writes tracking lists.

Use `qr list` for core actions and `qr list --all` to include
extensions and compatibility names. Run actions as `qr NAME ARGS`, for example
`qr check_converge DIR --skip-slurm`. The examples below use direct scripts.
See the [migration guide](../docs/migration.md) for equivalent launcher calls.
Use `get_incar --defaults` to write default inputs without opening the GUI.
`center_atoms FILE` writes FILE_centered and `--in-place` overwrites FILE.
`pp` assembles a temporary file before replacing POTCAR. Missing components
cause a nonzero exit and leave the previous file intact.

## reformat.py

Purpose
- Read a VASP POSCAR/CONTCAR and rewrite it explicitly in Direct or Cartesian coordinates.

Usage
```bash
reformat.py FILE [c|d]
```

- `FILE`: input structure file.
- `c`: write `<input>_cartesian`.
- `d`: write `<input>_direct`.
- Default mode is `c`.

Examples
```bash
reformat.py POSCAR d
reformat.py CONTCAR
```

Output retains selective-dynamics flags and ends after the expected atom
coordinates; the optional velocity block is removed. If trimming fails, the
script prints a warning; check the output before using it.

## get_potcars.py (Standalone)

This separate utility is kept outside the QRob repository (moved out on
2026-10-30).

Requires only the Python standard library; intended for Python 3.5-3.10.
It can run outside this repository without ASE or QRob modules. Edit POTCAR_DIR
near the top of the file to point at your cluster's POTCAR library.

```bash
get_potcars.py
get_potcars.py Fe C H O
get_potcars.py Fe_pv O
```

- No arguments: read ./POSCAR, falling back to ./00/POSCAR for NEB.
- Explicit arguments: preserve the given order, including repeated entries.
- For each name, look up `<POTCAR_DIR>/<name>/POTCAR`; a bare element also
  falls back to `<element>_sv/POTCAR`. Explicit variants use only their exact name.
- VASP5 reads the element/count header. VASP4 requires a title containing only
  element symbols matching the count groups; otherwise give explicit arguments.
- Write ./POTCAR, replacing an existing output only after copying succeeds.
  Missing potentials or invalid input leave an existing POTCAR unchanged.

With the script outside PATH, use `python3 /path/to/get_potcars.py` followed by
the same arguments. The standalone script has its own compatibility requirements.

## qr pp

Use a personal library with one folder per potential, such as `Cu/POTCAR`
and `Cu_pv/POTCAR`. The desktop Inputs Prep page and CLI share choices
per library in `~/.q-robot/resources/potcar.json`. Reopen the desktop
after changing preferences externally. See [cluster setup](../install/INSTALL.md).

```bash
qr pp --library /path/to/potcars
qr pp --list Cu             # * marks the active folder
qr pp --default Cu O_h      # exact installed folder names
qr pp --defaults            # overrides alongside VASP Wiki recommendations
qr pp --default Cu_pv       # restore the recommended Cu choice
```

The commands above leave calculation files untouched. Use
`qr --read-only pp --list Cu` or `qr --read-only pp --defaults` for inspection.
The recommendations come from the bundled [VASP Wiki](https://vasp.at/wiki/Recommended_pseudopotentials)
table. Check the installed folders before selecting a variant.

In a calculation directory, `qr pp` (also `pp.py`) reads POSCAR, falling
back to 00/POSCAR for NEB. It preserves species order and repeated entries.
For ambiguous old POSCAR titles give the order explicitly, e.g. `qr pp Cu O`.
An explicit variant like `qr pp Cu_pv O` overrides the Cu preference for
that invocation. With a configured library the command validates all datasets
before replacing POTCAR atomically. Back up any existing output you need.

## sort_atoms.py

Purpose
- Reorder atoms in a VASP-format file by element groups.

Usage
```bash
sort_atoms.py -i FILE --mode element [--elements ELE1 ELE2 ...]
```

- `FILE`: input POSCAR or compatible VASP-format file.
- `ELE1 ELE2 ...`: optional desired element order.
- If no elements are provided, atoms are grouped alphabetically.

Examples
```bash
sort_atoms.py -i POSCAR --mode element
sort_atoms.py -i POSCAR --mode element --elements Fe C H O
sort_atoms.py -i POSCAR --mode z
sort_atoms.py -i POSCAR --mode z-within-element --elements Ni C H O
```

## Notes

- Structure tools such as reformat.py and sort_atoms.py require ASE.
  The standalone get_potcars.py does not.
- Many other maintained commands live in the [functional folders](README.md); read the script header or `registry.py` for quick hints on dependencies and outputs.

## Efficient analysis of large outputs

Scalar OUTCAR readers in `brain/outcar.py` read backwards in 64 KiB chunks and
stop at the last matching record. Final energy, Fermi level, magnetization,
geometry, and iteration lookups no longer load and index the entire OUTCAR.
Frequency and convergence analyses stream through the records they need.
Convergence classification and automation exit codes remain unchanged.

Energy readers retain their energy definitions: `get_energy()` returns
`energy(sigma->0)`, while `get_toten()` returns free-energy TOTEN.
`get_GS_species.py` retains its explicit TOTEN fallback. The shared frequency
reader preserves repeated modes. Since 2026-12, thermochemistry scripts
(`zpe.py`, `zpe.sh`, `entropy.py`, `get_entropy.py`, `get_species_entropy.py`,
`get_GS_species.py`, `get_G_NxHy.py`) use `brain.outcar.get_vibrational_modes()`,
which takes one complete mode block: NWRITE=3 repeats are counted once and
degenerate modes are kept (the old value-based deduplication dropped them).
`get_G_NxHy.py` keeps its 100 cm-1 floor. `get_mag.py`, `update_incar.py` read
only the `tot` column via `get_total_magnetization()`; the old `get_mag.py`
summed s+p+d+tot and reported twice the moment.

These readers are used by the thermochemistry, magnetization, bandgap,
NEB plotting, database update, and job-checking commands. `zpe.py` needs ASE
only when `--temperature` is requested. Geometry manipulation and
thermochemistry continue to use ASE. `get_mag_ase.py` retains its ASE-based
reader for selecting arbitrary ionic frames.

Additional changes reduce intermediate storage: XML-to-ML_AB conversion
streams calculation elements, MD coordinate extraction streams frames,
`dcenter.py` loads the DOS table once and integrates using NumPy, and
POTCAR concatenation copies data in chunks. APIs that return all configurations
still retain those requested results in memory.

The Gaussian-log utility is archived at `f42fae3:deprecated/get_energy.py`. There is no `get_energies.py` in this checkout. For a single
VASP energy from Python, use `brain.outcar.get_energy("path/to/OUTCAR")`.

Validation: run `python -m pytest -q`. ASE is needed for the geometry and ML_AB
integration tests; lxml additionally enables interrupted-XML recovery tests.
