#!/usr/bin/env python3
"""Command-line tools for VASP folders, run with the science Python (ASE).

Usually started through the p4v command, e.g. `p4v energy` or
`p4v structure vasprun.xml`; `p4v tools --help` lists everything.
Outputs are never replaced unless --force is given.
With --json every command prints one JSON object (schema p4vasp-cli/1) on
stdout instead of text; see doc/usage_commands.md.
"""
import argparse
import csv
import io
import json
import math
import os
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

SCHEMA = 'p4vasp-cli/1'  # same envelope as lib/p4vasp/cli_json.py (this script runs isolated with -I)


class Reporter:
    """Text for people, or one JSON envelope for scripts and AI agents (--json)."""
    def __init__(self, command, as_json=False):
        self.command, self.json, self.files, self.warnings = command, as_json, [], []

    def say(self, text=''):
        if not self.json: print(text)

    def warn(self, text):
        self.warnings.append(text)
        if not self.json: print('Warning: '+text, file=sys.stderr)

    def wrote(self, path):
        self.files.append(str(Path(path).resolve()))
        return path

    def emit(self, result=None, error=None):
        envelope = dict(schema=SCHEMA, command=self.command, ok=error is None, result=result,
                        files=self.files, warnings=self.warnings)
        if error is not None: envelope['error'] = error
        print(json.dumps(clean(envelope), ensure_ascii=False, allow_nan=False))


def clean(value):
    """JSON-safe copy: non-finite floats become null, paths and tuples become text and lists."""
    if isinstance(value, float): return value if math.isfinite(value) else None
    if isinstance(value, dict): return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [clean(v) for v in value]
    if isinstance(value, Path): return str(value)
    if hasattr(value, 'item') and not isinstance(value, (str, bytes)): return clean(value.item())  # NumPy scalars
    return value


def need_ase():
    try:
        import ase  # noqa: F401
        import numpy  # noqa: F401
    except ImportError as error:
        raise RuntimeError('ASE is unavailable in this Python. Run: bash install/install-science.sh ('+str(error)+')')


# ---------------------------------------------------------------- reading

def calculation_file(path):
    """A folder means its vasprun.xml (else OUTCAR); a file is used as given."""
    path = Path(path)
    if path.is_dir():
        for name in ('vasprun.xml', 'OUTCAR'):
            if (path/name).is_file():
                return path/name
        raise ValueError('%s has no vasprun.xml or OUTCAR' % path)
    if not path.is_file():
        raise ValueError('%s does not exist' % path)
    return path


def read_one(path):
    """One structure; files ASE cannot name (POSCAR_x, my_slab) are read as POSCAR."""
    from ase.io import read
    from ase.io.formats import UnknownFileTypeError
    try:
        return read(str(path))
    except UnknownFileTypeError:
        return read(str(path), format='vasp')


def read_steps(path):
    """All ionic steps of a run (vasprun.xml/OUTCAR/XDATCAR) or one structure."""
    from ase.io import read
    path = calculation_file(path)
    name = path.name.lower()
    if name.startswith(('vasprun', 'outcar', 'xdatcar')) or name.endswith('.xml'):
        steps = read(str(path), index=':')
    else:
        steps = [read_one(path)]
    if not steps:
        raise ValueError('%s holds no structure' % path)
    return path, steps


def read_structure(path):
    path = Path(path)
    if not path.is_file():
        raise ValueError('%s does not exist' % path)
    return read_one(path)


def fmax(atoms):
    """Largest force on atoms that may move (selective dynamics respected)."""
    import numpy as np
    try:
        forces = atoms.get_forces()
    except Exception:
        return None
    return float(np.linalg.norm(forces, axis=1).max()) if len(forces) else None


def neb_forces(folder):
    """Per-step NEB forces of a VTST NEB image, read from its OUTCAR.

    In VTST NEB runs the forces stored in vasprun.xml are neither the true
    forces nor the NEB forces; VTST prints the NEB force it compares with
    EDIFFG as 'FORCES: max atom, RMS' once per ionic step. None if not NEB.
    """
    outcar = Path(folder)/'OUTCAR'
    if not outcar.is_file():
        return None
    neb = False
    values = []
    with outcar.open(errors='replace') as handle:
        for line in handle:
            if 'CHAIN: Running the NEB' in line:
                neb = True
            elif 'FORCES: max atom, RMS' in line:
                try:
                    values.append(float(line.split()[4]))
                except (IndexError, ValueError):
                    pass
    return values if neb and values else None


def energies(atoms):
    """(E(sigma->0), free energy TOTEN) in eV, None where not stored."""
    def get(consistent):
        try:
            return float(atoms.get_potential_energy(force_consistent=consistent))
        except Exception:
            return None
    return get(False), get(True)


# ---------------------------------------------------------------- writing

def reserve(path, force):
    path = Path(path)
    if path.exists() and not force:
        raise ValueError('%s exists; choose another name or add --force' % path)
    return path


def write_poscar(atoms, path, comment, force=False):
    """POSCAR in direct coordinates, species blocks and selective flags kept."""
    from ase.io.vasp import write_vasp
    path = reserve(path, force)
    buffer = io.StringIO()
    write_vasp(buffer, atoms, direct=True, sort=False, vasp5=True)
    lines = buffer.getvalue().splitlines(True)
    lines[0] = ' '.join(str(comment).split())+'\n'
    path.write_text(''.join(lines))
    return path


def write_xyz(atoms, path, comment, force=False):
    path = reserve(path, force)
    lines = ['%d\n' % len(atoms), ' '.join(str(comment).split())+'\n']
    for symbol, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.positions):
        lines.append('%-2s %16.10f %16.10f %16.10f\n' % (symbol, x, y, z))
    path.write_text(''.join(lines))
    return path


def fixed_flags(atoms):
    """N x 3 booleans, True where VASP would get F (fixed)."""
    import numpy as np
    from ase.io.vasp import _handle_ase_constraints
    if not atoms.constraints:
        return np.zeros((len(atoms), 3), bool)
    return np.array(_handle_ase_constraints(atoms), bool)


def reorder(atoms, order):
    """Atoms in a new order, carrying their selective flags along."""
    from ase.io.vasp import set_constraints
    flags = fixed_flags(atoms)[order]
    result = atoms.copy()
    result.set_constraint()
    result = result[list(order)]
    set_constraints(result, flags)
    return result


def species_order(atoms):
    """Group atoms by species in order of first appearance, stable within each."""
    symbols = atoms.get_chemical_symbols()
    first = {s: i for i, s in reversed(list(enumerate(symbols)))}
    return sorted(range(len(atoms)), key=lambda i: (first[symbols[i]], i))


def blocks(atoms):
    """[(symbol, [indices])] for consecutive species blocks as in POSCAR."""
    result = []
    for i, symbol in enumerate(atoms.get_chemical_symbols()):
        if result and result[-1][0] == symbol:
            result[-1][1].append(i)
        else:
            result.append((symbol, [i]))
    return result


def natural_key(text):
    return [int(x) if x.isdigit() else x.lower() for x in re.split(r'(\d+)', str(text))]


def label(path):
    try:
        return os.path.relpath(path)
    except ValueError:
        return str(path)


# ---------------------------------------------------------------- commands

def number(value, digits):
    return '' if value is None else '%.*f' % (digits, value)


def cmd_energy(options, out):
    rows = []
    folders = set()
    for start in options.paths or ['.']:
        start = Path(start)
        if start.is_file():
            folders.add(start.parent)
            continue
        if not start.is_dir():
            raise ValueError('%s does not exist' % start)
        for folder, dirs, files in os.walk(start):
            dirs[:] = [d for d in dirs if not d.startswith('.')]
            if 'vasprun.xml' in files or 'OUTCAR' in files:
                folders.add(Path(folder))
    for folder in sorted(folders, key=lambda p: natural_key(label(p))):
        row = dict(folder=label(folder), path=str(folder.resolve()), steps=None, e0_eV=None, toten_eV=None,
                   fmax_eV_per_A=None, fmax_kind=None, efermi_eV=None, source=None, note='')
        for name in ('vasprun.xml', 'OUTCAR'):
            path = folder/name
            if not path.is_file():
                continue
            try:
                _, steps = read_steps(path)
            except Exception as error:
                row['note'] = '%s unreadable: %s' % (name, str(error).splitlines()[0][:60] if str(error) else type(error).__name__)
                continue
            last = steps[-1]
            e0, free = energies(last)
            force = fmax(last)
            neb = neb_forces(folder)
            efermi = None
            try:
                efermi = last.calc.get_fermi_level()
            except Exception:
                pass
            row.update(steps=len(steps), source=name, note='', e0_eV=e0, toten_eV=free,
                       fmax_eV_per_A=force, fmax_kind=None if force is None else 'stored',
                       efermi_eV=None if efermi is None else float(efermi))
            if neb:
                row.update(fmax_eV_per_A=neb[-1], fmax_kind='NEB (VTST)', note='NEB force (VTST)')
            break
        rows.append(row)
    if not rows:
        raise ValueError('No vasprun.xml or OUTCAR found.')
    header = ('folder', 'steps', 'E(sigma->0)/eV', 'TOTEN/eV', 'fmax/eV/A', 'E_fermi/eV', 'source', 'note')
    table = [header]+[(r['folder'], '' if r['steps'] is None else str(r['steps']), number(r['e0_eV'], 6),
                       number(r['toten_eV'], 6), number(r['fmax_eV_per_A'], 4), number(r['efermi_eV'], 4),
                       r['source'] or '', r['note']) for r in rows]
    widths = [max(len(line[i]) for line in table) for i in range(len(header))]
    for line in table:
        out.say('  '.join(cell.ljust(width) for cell, width in zip(line, widths)).rstrip())
    out.say('\nfmax: largest force on atoms free to move (selective dynamics), from the source file.\n'
            'Rows marked "NEB force (VTST)" show the NEB force VTST compares with EDIFFG, from OUTCAR.')
    if options.csv:
        path = reserve(options.csv, options.force)
        with path.open('w', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(header)
            writer.writerows(line for line in table[1:])
        out.wrote(path)
        out.say('Wrote %s' % path)
    return dict(rows=rows, fmax_note='Largest force on atoms free to move; NEB (VTST) rows use the OUTCAR NEB force.')


def pick_step(steps, step):
    if step == 'final':
        return len(steps)-1
    if step == 'initial':
        return 0
    try:
        index = int(step)
    except ValueError:
        raise ValueError('--step must be initial, final or a step number')
    if not -len(steps) <= index < len(steps):
        raise ValueError('step %d is outside 0..%d' % (index, len(steps)-1))
    return index % len(steps)


def structure_info(atoms):
    return dict(formula=atoms.get_chemical_formula(), natoms=len(atoms))


def cmd_structure(options, out):
    path, steps = read_steps(options.source)
    index = pick_step(steps, options.step)
    atoms = steps[index]
    suffix = 'xyz' if options.xyz else ''
    name = {'final': 'final', 'initial': 'initial'}.get(options.step, 'step%d' % index)
    output = options.output or ('%s.xyz' % name if options.xyz else 'POSCAR_%s' % name)
    comment = '%s step %d of %d from %s' % (atoms.get_chemical_formula(), index, len(steps)-1, label(path))
    written = out.wrote((write_xyz if suffix else write_poscar)(atoms, output, comment, options.force))
    out.say('Wrote %s (%s, step %d of %d)' % (written, atoms.get_chemical_formula(), index, len(steps)-1))
    e0, _ = energies(atoms)
    return dict(structure_info(atoms), output=str(Path(written).resolve()), format='xyz' if suffix else 'poscar',
                step=index, last_step=len(steps)-1, source=str(path.resolve()), e0_eV=e0, fmax_eV_per_A=fmax(atoms))


def cmd_minforce(options, out):
    path, steps = read_steps(options.source)
    forces = [fmax(atoms) for atoms in steps]
    neb = neb_forces(path.parent)
    kind = 'fmax'
    if neb and len(neb) == len(steps):
        forces, kind = neb, 'NEB force (VTST)'
    elif neb:
        out.warn('VTST NEB run, but its %d NEB force lines do not match %d steps; using stored forces.'
                 % (len(neb), len(steps)))
    valid = [(f, i) for i, f in enumerate(forces) if f is not None]
    if not valid:
        raise ValueError('%s stores no forces' % path)
    force, index = min(valid)
    atoms = steps[index]
    e0, _ = energies(atoms)
    comment = '%s lowest %s %.4f eV/A at step %d of %d from %s' % (
        atoms.get_chemical_formula(), kind, force, index, len(steps)-1, label(path))
    written = out.wrote(write_poscar(atoms, options.output or 'POSCAR_minforce', comment, options.force))
    energy = '' if e0 is None else ', E(sigma->0) %.6f eV' % e0
    out.say('Step %d of %d has the lowest %s %.4f eV/A%s (last step: %.4f).' % (
        index, len(steps)-1, kind, force, energy, forces[-1] if forces[-1] is not None else float('nan')))
    out.say('Wrote %s' % written)
    return dict(structure_info(atoms), output=str(Path(written).resolve()), step=index, last_step=len(steps)-1,
                force_eV_per_A=force, force_kind='NEB (VTST)' if kind != 'fmax' else 'stored',
                last_force_eV_per_A=forces[-1], e0_eV=e0, source=str(path.resolve()))


def kpoints_text(root):
    node = root.find('kpoints')
    if node is None:
        raise ValueError('vasprun.xml has no kpoints section')
    generation = node.find('generation')
    if generation is not None:
        scheme = generation.get('param', 'Gamma')
        fields = {v.get('name'): (v.text or '').split() for v in generation.findall('v')}
        if scheme.lower().startswith(('g', 'm')) and 'divisions' in fields:
            shift = fields.get('usershift', ['0', '0', '0'])
            return 'KPOINTS from vasprun.xml\n0\n%s\n%s\n%s\n' % (
                scheme, ' '.join(fields['divisions']), ' '.join(shift))
    points = node.find("varray[@name='kpointlist']")
    weights = node.find("varray[@name='weights']")
    if points is None:
        raise ValueError('vasprun.xml has no k-point list')
    rows = [(v.text or '').split() for v in points.findall('v')]
    wrows = [(v.text or '').split() for v in weights.findall('v')] if weights is not None else [['1']]*len(rows)
    lines = ['KPOINTS from vasprun.xml (explicit list)', str(len(rows)), 'Reciprocal']
    lines += ['%s %s %s %s' % (r[0], r[1], r[2], w[0]) for r, w in zip(rows, wrows)]
    return '\n'.join(lines)+'\n'


def incar_text(root):
    node = root.find('incar')
    if node is None:
        raise ValueError('vasprun.xml has no incar section')
    lines = []
    for item in node:
        name = item.get('name')
        if not name:
            continue
        value = ' '.join((item.text or '').split())
        lines.append('%s = %s' % (name, value))
    return '\n'.join(lines)+'\n'


def cmd_extract(options, out):
    from ase.io import read
    path = calculation_file(options.source)
    if not path.name.lower().endswith('.xml') and not path.name.startswith('vasprun'):
        raise ValueError('extract needs a vasprun.xml')
    root = ET.parse(str(path)).getroot()
    incar = incar_text(root)
    kpoints = kpoints_text(root)
    atoms = read(str(path), index=0)
    folder = Path(options.directory)
    targets = [folder/'POSCAR', folder/'INCAR', folder/'KPOINTS']
    for target in targets:
        reserve(target, options.force)
    folder.mkdir(parents=True, exist_ok=True)
    write_poscar(atoms, targets[0], 'Initial structure from %s' % label(path), options.force)
    targets[1].write_text(incar)
    targets[2].write_text(kpoints)
    for target in targets: out.wrote(target)
    out.say('Wrote %s' % ', '.join(str(t) for t in targets))
    note = ('vasprun.xml records only some INCAR tags. Tags such as IMAGES, LCLIMB or NCORE may be '
            'missing; compare with the original INCAR. POTCAR is not written: use p4v pp.')
    if out.json: out.warnings.append(note)
    else: out.say('Note: '+note.replace('may be missing', 'may be\nmissing'))
    tags = dict(line.split(' = ', 1) for line in incar.splitlines() if ' = ' in line)
    return dict(structure_info(atoms), directory=str(folder.resolve()), source=str(path.resolve()), incar=tags)


def cmd_supercell(options, out):
    atoms = read_structure(options.input)
    sizes = (options.nx, options.ny, options.nz)
    if min(sizes) < 1:
        raise ValueError('repetitions must be positive integers')
    flags = fixed_flags(atoms)
    from ase.io.vasp import set_constraints
    import numpy as np
    plain = atoms.copy()
    plain.set_constraint()
    bigger = plain.repeat(sizes)
    set_constraints(bigger, np.tile(flags, (int(np.prod(sizes)), 1)))
    bigger = reorder(bigger, species_order(bigger))
    output = options.output or '%s_%dx%dx%d' % (Path(options.input).name, *sizes)
    comment = '%s %dx%dx%d supercell of %s' % (bigger.get_chemical_formula(), *sizes, label(options.input))
    written = out.wrote(write_poscar(bigger, output, comment, options.force))
    out.say('Wrote %s (%d atoms)' % (written, len(bigger)))
    return dict(structure_info(bigger), output=str(Path(written).resolve()), repeat=list(sizes),
                input=str(Path(options.input).resolve()))


def cmd_unselect(options, out):
    atoms = read_structure(options.input)
    atoms.set_constraint()
    output = options.output or Path(options.input).name+'.notselective'
    comment = '%s without selective dynamics, from %s' % (atoms.get_chemical_formula(), label(options.input))
    written = out.wrote(write_poscar(atoms, output, comment, options.force))
    out.say('Wrote %s' % written)
    return dict(structure_info(atoms), output=str(Path(written).resolve()), input=str(Path(options.input).resolve()))


def cmd_sortz(options, out):
    atoms = read_structure(options.input)
    z = atoms.positions[:, 2]
    order = []
    for _, indices in blocks(atoms):
        order += sorted(indices, key=lambda i: (z[i], i))
    atoms = reorder(atoms, order)
    output = options.output or Path(options.input).name+'.sorted'
    comment = '%s sorted by z within each species, from %s' % (atoms.get_chemical_formula(), label(options.input))
    written = out.wrote(write_poscar(atoms, output, comment, options.force))
    out.say('Wrote %s' % written)
    return dict(structure_info(atoms), output=str(Path(written).resolve()), input=str(Path(options.input).resolve()))


def parser():
    top = argparse.ArgumentParser(prog='p4v', description='VASP command-line tools (ASE). Outputs are never replaced without --force.')
    sub = top.add_subparsers(dest='command', required=True, metavar='command')

    p = sub.add_parser('energy', help='energy/force table of every vasprun.xml or OUTCAR below folders')
    p.add_argument('paths', nargs='*', help='folders to search (default: current folder)')
    p.add_argument('--csv', help='also write the table to this CSV file')
    p.set_defaults(run=cmd_energy)

    p = sub.add_parser('structure', help='write one ionic step of a run as POSCAR or XYZ')
    p.add_argument('source', help='vasprun.xml, OUTCAR, XDATCAR or a calculation folder')
    p.add_argument('--step', default='final', help='initial, final (default) or a step number from 0')
    p.add_argument('--xyz', action='store_true', help='write XYZ instead of POSCAR')
    p.add_argument('-o', '--output', help='output file (default: POSCAR_final, final.xyz, ...)')
    p.set_defaults(run=cmd_structure)

    p = sub.add_parser('minforce', help='write the ionic step with the lowest fmax as POSCAR')
    p.add_argument('source', help='vasprun.xml, OUTCAR or a calculation folder')
    p.add_argument('-o', '--output', help='output file (default: POSCAR_minforce)')
    p.set_defaults(run=cmd_minforce)

    p = sub.add_parser('extract', help='rebuild POSCAR, INCAR and KPOINTS from a vasprun.xml')
    p.add_argument('source', help='vasprun.xml or a calculation folder')
    p.add_argument('-d', '--directory', default='inputs_from_vasprun', help='output folder (default: inputs_from_vasprun)')
    p.set_defaults(run=cmd_extract)

    p = sub.add_parser('supercell', help='repeat a structure NX x NY x NZ, keeping species blocks and selective flags')
    p.add_argument('input', help='POSCAR, CONTCAR or another structure file')
    for axis in ('nx', 'ny', 'nz'):
        p.add_argument(axis, type=int)
    p.add_argument('-o', '--output', help='output file (default: INPUT_NXxNYxNZ)')
    p.set_defaults(run=cmd_supercell)

    p = sub.add_parser('unselect', help='remove selective dynamics')
    p.add_argument('input')
    p.add_argument('-o', '--output', help='output file (default: INPUT.notselective)')
    p.set_defaults(run=cmd_unselect)

    p = sub.add_parser('sortz', help='sort atoms by z within each species block')
    p.add_argument('input')
    p.add_argument('-o', '--output', help='output file (default: INPUT.sorted)')
    p.set_defaults(run=cmd_sortz)

    for command in sub.choices.values():
        command.add_argument('--force', action='store_true', help='replace existing output files')
        command.add_argument('--json', action='store_true',
                             help='print one JSON object (schema %s) instead of text' % SCHEMA)
    return top


def main(args=None):
    options = parser().parse_args(args)
    out = Reporter(options.command, options.json)
    try:
        need_ase()
        from ase.io import ParseError
        errors = (OSError, ValueError, RuntimeError, ET.ParseError, ParseError)
    except RuntimeError as error:
        errors, failure = (), error
    else:
        failure = None
    if failure is None:
        try:
            result = options.run(options, out)
        except errors as error:
            failure = error
        else:
            if out.json: out.emit(result)
            return 0
    if out.json: out.emit(error=str(failure))
    else: print('p4v %s: %s' % (options.command, failure), file=sys.stderr)
    return 1


if __name__ == '__main__':
    raise SystemExit(main())
