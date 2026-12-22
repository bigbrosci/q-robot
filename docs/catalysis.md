# Heterogeneous catalysis in Q-Robot

Use one surface convention across desktop, CLI and browser. Start with the
example before interpreting a calculation. See also the [DFT software comparison](dft-software.md).

## Inspect an adsorption geometry

1. Run `qr web` and select **Structure**. The example contains four Pt(111) layers and an upright CO
   molecule. The bottom two layers are fixed. The 1.850 Å Pt–C separation
   and 1.150 Å C–O distance are **illustrative starting values**. No relaxation
   or energy calculation was performed.
2. Use **Side** to check vertical separation or **Top** to examine lateral
   alignment. Choose **Clear**, then select a substrate atom followed by
   the adsorbate anchor. The example uses Pt 59 and C 65 in the web display.
   Choose C 65 then O 66 to inspect the molecule itself.
3. In the desktop app, open **Structure → Measure**, turn on **Slab geometry**
   and select atoms in the same order. The normal distance table retains
   the explicitly selected periodic copies. The slab values use the nearest
   in-plane image of the base atoms.
4. In Python and the CLI use **zero-based** indices. The corresponding
   example pair is 58 and 64. The web UI numbers atoms starting at 1.

From a scientific Python environment with ASE, inspect a local structure.
Replace the filenames and atom IDs with those from your own model.

```bash
qr show dft
qr --dry-run dft CONTCAR --pair 0 14
qr --read-only dft CONTCAR --pair 0 14
qr dft slab.pwi --slab
qr dft pw.in --format espresso-in --slab
qr dft geometry.in --slab
qr dft catalyst.cell --slab
qr dft catalyst.cif --slab
```

The command writes JSON to standard output. To open it in the browser, save
stdout to a **new** file. The following subshell refuses an existing filename.

```bash
(set -C && qr dft CONTCAR --pair 0 14 > geometry.json)
```

Check exit status before using the report. A failed redirection workflow
can leave an empty file. Open the JSON in `qr web`. The page recomputes
measurements from the geometry. The `qrobot.structure.v1` report includes
Cartesian atom rows in Å, cell rows, source name, format, PBC, reader version
and optional quantities. It can contain unpublished data. Keep it local.

## Interpret the numbers

- The plane is spanned by **a** and **b**. Its area is |a × b|. The normal
  is the normalized cross product. The repeat distance is |c · normal|.
- Height Δ is the second position minus the first, projected onto the normal.
  This is a signed **pair** separation. A rumpled surface may require a
  fitted plane or multiple site atoms to define an adsorption height.
- Lateral displacement and total distance use the nearest image in a and b.
  The report gives the translation of the second atom. The c axis is never
  wrapped for a pair. Align a separated slab and adsorbate in the same c
  image before measuring. Slab mode explicitly imposes this boundary choice.
- Sort the projected nuclear positions modulo the normal repeat and include
  the gap across the periodic boundary. The largest gap and its complement
  (nuclear span) include adsorbates. A gap can be internal to a porous model.
  This measurement alone cannot establish vacuum convergence.
- Verify that the input describes a physical slab. A boxed molecule or bulk
  crystal also has cell vectors. No automated assignment of adsorption
  sites, oxidation states or catalytic activity is made.
- For a [VASP POSCAR](https://vasp.at/wiki/index.php/POSCAR), the web viewer
  shows selective dynamics flags in lattice directions. FFF atoms can be
  dimmed. Reports include flags when ASE constraints can represent them.
  Missing flags mean no flags were supplied by the reader.

## Use py4vasp with VASP HDF5

Install the optional reader in the scientific Python environment. Set
`QROBOT_SCIENCE_PYTHON` to that interpreter if the launcher uses another one.

```bash
python -m pip install ase py4vasp-core
qr dft --help
qr dft vaspout.h5 --quantity energy --quantity force --quantity stress
qr dft vaspout.h5 --quantity energy --history
qr dft vaspout.h5 --quantity dos --selection 'Pt(d)'
qr dft vaspout.h5 --quantity bandgap --quantity workfunction
(set -C && qr dft vaspout.h5 --quantity energy --quantity force --slab > run.json)
```

The [py4vasp setup guide](https://vasp.at/py4vasp/latest/) describes the
HDF5 build requirements. Use a compatible version of VASP and py4vasp.
A directory argument selects its vaspout.h5. Open that file directly in
the desktop viewer for the last geometry. Browser users open the exported
JSON. The browser has no Python dependency and cannot open raw HDF5.

Q-Robot calls [Calculation.from_file](https://vasp.at/py4vasp/latest/calculation/calculation/)
and reads the [structure](https://vasp.at/py4vasp/latest/calculation/structure/)
through ASE. Request a quantity explicitly to read it. An unavailable dataset
or unsupported selection fails the command. For projections, the requested
species and orbital channels must exist in the calculation.
[Energy](https://vasp.at/py4vasp/latest/calculation/energy/) history covers
all ionic steps when requested. Geometry and [forces](https://vasp.at/py4vasp/latest/calculation/force/)
still refer to the last frame. The browser shows final energy entries and
maximum all-atom force magnitude, including constrained atoms. Other
requested data, such as [DOS](https://vasp.at/py4vasp/latest/calculation/dos/)
or [work function](https://vasp.at/py4vasp/latest/calculation/workfunction/),
remain in the JSON. The command targets structure-bearing calculations and
JSON-compatible data. Complex arrays and nonfinite values are rejected.
Large grid or band exports can exceed memory or the browser's 8 MiB limit.

Preserve energy labels. Compare like quantities using consistent settings
and reference states. Neither the last frame nor a small force by itself
establishes convergence. Keep raw electronic energies, ZPE and thermal
corrections separate. This reader never launches VASP or submits a job.
