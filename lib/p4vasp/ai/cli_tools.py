"""p4vasp command-line functions as AI tools (shared by V1 and V2; no GTK).

Each tool runs one ``p4v`` command (bin/vasp_tools.py, bulk, potcar, relax, PNG export)
in a subprocess, with ``--json`` where the command has it.  Rules:
- every path is relative to the calculation folder and must stay inside it;
- inputs must exist; outputs must not (``--force`` is never passed, PNG export gets
  ``--no-clobber``), so nothing is replaced;
- tools that write files have ``changes_files=True``: the GUI asks the user first and shows
  the command line from :func:`command_line`.
"""
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

MAX_CHARS = 20000
PROTOTYPES = ('sc', 'fcc', 'bcc', 'diamond', 'hcp', 'bct', 'rocksalt', 'zincblende', 'cesiumchloride',
              'fluorite', 'wurtzite', 'orthorhombic', 'rhombohedral')


class CliError(Exception):
    """Reported to the model as an error result."""


def _p(kind, description, **extra):
    return dict(type=kind, description=description, **extra)


PATH_IN = 'path of an existing file or folder, relative to the calculation folder'
PATH_OUT = 'new file name, relative to the calculation folder; it must not exist yet'

# name: (description, properties, required, changes_files, inputs, outputs, build, timeout)
# build(arguments) -> argv after "p4v"; inputs/outputs name the path arguments to check.
SPECS = {
    'energy_table': (
        'Energy and force table of every vasprun.xml or OUTCAR in the given folders '
        '(default: the calculation folder): final energy, max force, steps, convergence. Read only.',
        {'folders': _p('array', 'folders to search, relative to the calculation folder', items={'type': 'string'})},
        (), False, ('folders',), (),
        lambda a: ['energy', *(a.get('folders') or ['.'])], 300),
    'write_structure_step': (
        'Write one ionic step of a run (vasprun.xml, OUTCAR, XDATCAR or a folder) as POSCAR or XYZ. '
        'step counts from 0 (first); -1 is the last; default: the last step.',
        {'source': _p('string', PATH_IN), 'output': _p('string', PATH_OUT),
         'step': _p('integer', 'ionic step (0 = first, -1 = last)'), 'xyz': _p('boolean', 'write XYZ instead of POSCAR')},
        ('source', 'output'), True, ('source',), ('output',),
        lambda a: ['structure', a['source'], '-o', a['output'], *(['--step', str(a['step'])] if 'step' in a else []),
                   *(['--xyz'] if a.get('xyz') else [])], 300),
    'write_lowest_force_structure': (
        'Write the ionic step with the lowest maximum force of a run as POSCAR.',
        {'source': _p('string', PATH_IN), 'output': _p('string', PATH_OUT)},
        ('source', 'output'), True, ('source',), ('output',),
        lambda a: ['minforce', a['source'], '-o', a['output']], 300),
    'extract_inputs': (
        'Rebuild POSCAR, INCAR and KPOINTS from a vasprun.xml into a new folder.',
        {'source': _p('string', PATH_IN), 'directory': _p('string', 'new folder, relative to the calculation folder')},
        ('source', 'directory'), True, ('source',), ('directory',),
        lambda a: ['extract', a['source'], '-d', a['directory']], 300),
    'make_supercell': (
        'Repeat a structure nx x ny x nz times, keeping species blocks and selective-dynamics flags.',
        {'input': _p('string', PATH_IN), 'nx': _p('integer', 'repeats along a'), 'ny': _p('integer', 'repeats along b'),
         'nz': _p('integer', 'repeats along c'), 'output': _p('string', PATH_OUT)},
        ('input', 'nx', 'ny', 'nz', 'output'), True, ('input',), ('output',),
        lambda a: ['supercell', a['input'], str(a['nx']), str(a['ny']), str(a['nz']), '-o', a['output']], 300),
    'remove_selective_dynamics': (
        'Write a copy of a structure without selective dynamics (all atoms free).',
        {'input': _p('string', PATH_IN), 'output': _p('string', PATH_OUT)},
        ('input', 'output'), True, ('input',), ('output',),
        lambda a: ['unselect', a['input'], '-o', a['output']], 300),
    'sort_atoms_by_z': (
        'Write a copy of a structure with the atoms of each species sorted by height (z).',
        {'input': _p('string', PATH_IN), 'output': _p('string', PATH_OUT)},
        ('input', 'output'), True, ('input',), ('output',),
        lambda a: ['sortz', a['input'], '-o', a['output']], 300),
    'build_bulk': (
        'Build a bulk crystal POSCAR from an ASE prototype and lattice parameters in Å '
        '(b for orthorhombic, c for hcp/bct/wurtzite/orthorhombic, alpha for rhombohedral, u for wurtzite). '
        'Use experimental or computed lattice constants the user gives or confirms.',
        {'formula': _p('string', 'e.g. Cu or NaCl'), 'prototype': _p('string', 'crystal prototype', enum=list(PROTOTYPES)),
         'cell': _p('string', 'cell type', enum=['primitive', 'orthorhombic', 'cubic']),
         'a': _p('number', 'lattice parameter a in Å'), 'b': _p('number', 'b in Å'), 'c': _p('number', 'c in Å'),
         'alpha': _p('number', 'rhombohedral angle in degrees'), 'u': _p('number', 'wurtzite internal coordinate'),
         'repeat': _p('array', 'supercell repeats along a, b, c', items={'type': 'integer'}),
         'output': _p('string', PATH_OUT)},
        ('formula', 'prototype', 'cell', 'a', 'output'), True, (), ('output',),
        lambda a: ['bulk', a['formula'], a['prototype'], a['cell'], '--a', str(a['a']),
                   *[x for k in ('b', 'c', 'alpha', 'u') if k in a for x in ('--'+k, str(a[k]))],
                   *(['--repeat', *map(str, a['repeat'])] if a.get('repeat') else []), '-o', a['output']], 300),
    'write_potcar': (
        'Assemble POTCAR from the local pseudopotential library in the species order of a POSCAR '
        '(or of the given elements, e.g. Cu_pv O). The POTCAR content itself is never shown.',
        {'output': _p('string', PATH_OUT), 'poscar': _p('string', 'structure giving the species order (default POSCAR)'),
         'elements': _p('array', 'explicit potentials in order', items={'type': 'string'})},
        ('output',), True, ('poscar',), ('output',),
        lambda a: ['potcar', *(a.get('elements') or []), *(['--poscar', a['poscar']] if a.get('poscar') else []),
                   '-o', a['output']], 120),
    'render_structure_png': (
        'Save a picture (PNG) of a POSCAR/CONTCAR without opening a window.',
        {'structure': _p('string', PATH_IN), 'output': _p('string', PATH_OUT + ' (.png)'),
         'view': _p('string', 'viewing direction', enum=['top', 'front', 'side']),
         'rotate': _p('string', 'extra rotations in degrees, e.g. 30x,-20y'),
         'size': _p('string', 'WIDTHxHEIGHT, default 800x800'),
         'model': _p('string', 'atom style', enum=['spheres', 'ball-stick', 'stick', 'space-filling']),
         'white_background': _p('boolean', 'white instead of transparent background'),
         'hide_cell': _p('boolean', 'hide the cell')},
        ('structure', 'output'), True, ('structure',), ('output',),
        lambda a: [a['structure'], '-o', a['output'], '--no-clobber',
                   *[x for k in ('view', 'rotate', 'size', 'model') if a.get(k) for x in ('--'+k, str(a[k]))],
                   *(['--white-background'] if a.get('white_background') else []),
                   *(['--no-cell'] if a.get('hide_cell') else [])], 300),
    'force_field_energy': (
        'Single-point energy and forces of a structure with a machine-learning force field '
        '(emt, mace-mp-medium, uma-s-1p1 ...). Not a VASP energy. Read only.',
        {'input': _p('string', PATH_IN), 'model': _p('string', 'force field, default emt')},
        ('input',), False, ('input',), (),
        lambda a: ['relax', a['input'], '--model', a.get('model') or 'emt', '--single'], 1800),
    'pre_relax': (
        'Pre-relax a structure with a machine-learning force field before VASP (default emt; '
        'mace-mp-medium or uma-s-1p1 if installed). Writes the relaxed POSCAR plus a trajectory '
        'and a JSON record beside it. Force-field energies are not VASP energies.',
        {'input': _p('string', PATH_IN), 'output': _p('string', PATH_OUT),
         'model': _p('string', 'force field, default emt'), 'fmax': _p('number', 'force criterion in eV/Å, default 0.05'),
         'steps': _p('integer', 'maximum optimizer steps, default 500'),
         'relax_cell': _p('boolean', 'also relax the cell (bulk only)')},
        ('input', 'output'), True, ('input',), ('output',),
        lambda a: ['relax', a['input'], '--model', a.get('model') or 'emt', '-o', a['output'],
                   *(['--fmax', str(a['fmax'])] if 'fmax' in a else []),
                   *(['--steps', str(a['steps'])] if 'steps' in a else []),
                   *(['--cell'] if a.get('relax_cell') else [])], 3600),
}
JSON_COMMANDS = {'energy', 'structure', 'minforce', 'extract', 'supercell', 'unselect', 'sortz', 'bulk',
                 'potcar', 'relax'}


def p4v_command():
    """How to start p4v: the same Python and checkout, or p4v.exe in the Windows package."""
    if getattr(sys, 'frozen', False):
        exe = Path(sys.executable).with_name('p4v.exe')
        return [str(exe if exe.is_file() else Path(sys.executable))]
    import p4vasp
    return [sys.executable, str(Path(p4vasp.p4vasp_home)/'p4v.py')]


def command_line(name, arguments):
    """The command a tool would run, for the confirmation card."""
    return 'p4v ' + ' '.join(shlex.quote(x) for x in SPECS[name][6](arguments))


def inside(folder, value, must_exist):
    if not isinstance(value, str) or not value.strip():
        raise CliError('Empty path.')
    path = (folder/value).resolve()
    if path != folder and folder not in path.parents:
        raise CliError('%s is outside the calculation folder.' % value)
    if path.name == 'POTCAR' and must_exist:
        raise CliError('POTCAR is not read.')
    if must_exist and not path.exists():
        raise CliError('%s does not exist.' % value)
    if not must_exist and path.exists():
        raise CliError('%s already exists; choose a new name.' % value)
    return path


def check_paths(name, folder, arguments):
    _, _, _, _, inputs, outputs, _, _ = SPECS[name]
    for key in inputs:
        values = arguments.get(key)
        for value in (values if isinstance(values, list) else [values] if values is not None else []):
            inside(folder, value, True)
    for key in outputs:
        inside(folder, arguments[key], False)


def run(name, folder, arguments, runner=None):
    """Run the tool; returns text for the model (the JSON result, or the command output)."""
    folder = Path(folder).resolve()
    check_paths(name, folder, arguments)
    argv = SPECS[name][6](arguments)
    if argv[0] in JSON_COMMANDS:
        argv.append('--json')
    import p4vasp
    env = dict(os.environ, P4VASP_HOME=str(p4vasp.p4vasp_home),
               PYTHONPATH=os.pathsep.join(filter(None, [str(Path(p4vasp.p4vasp_home)/'lib'), os.environ.get('PYTHONPATH')])))
    command = p4v_command() + argv
    try:
        done = (runner or subprocess.run)(command, cwd=str(folder), env=env, capture_output=True, text=True,
                                          timeout=SPECS[name][7])
    except subprocess.TimeoutExpired:
        raise CliError('p4v %s took too long and was stopped.' % argv[0]) from None
    except OSError as error:
        raise CliError('Cannot start p4v: %s' % error) from None
    lines = [line for line in (done.stdout or '').splitlines() if line.strip()]
    if argv[-1] == '--json' and lines:
        try:
            result = json.loads(lines[-1])
        except ValueError:
            result = None
        if isinstance(result, dict):
            text = json.dumps(result, ensure_ascii=False)
            if len(text) > MAX_CHARS:
                text = text[:MAX_CHARS] + ' [truncated]'
            if result.get('ok') is False or done.returncode:
                raise CliError(text)
            return text
    text = ((done.stdout or '') + (done.stderr or '')).strip()[-MAX_CHARS:]
    if done.returncode:
        raise CliError(text or 'p4v %s failed (exit %d).' % (argv[0], done.returncode))
    return text or 'Done.'
