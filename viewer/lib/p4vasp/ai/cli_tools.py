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
              'fluorite', 'wurtzite', 'orthorhombic', 'rhombohedral', 'rutile', 'anatase')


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
        'Build a bulk crystal POSCAR from a prototype and lattice parameters in Å '
        '(b for orthorhombic, c for hcp/bct/wurtzite/orthorhombic/rutile/anatase, alpha for rhombohedral, '
        'u for wurtzite/rutile/anatase). rutile and anatase take an MX2 formula such as TiO2 '
        '(TiO2 rutile: a 4.594, c 2.959, u 0.305; anatase: a 3.785, c 9.514, u 0.208); cell primitive or '
        'orthorhombic (conventional). If the structure the user wants is not one of the prototypes, say so '
        'instead of using a different prototype. Use lattice constants the user gives or confirms.',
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
    'cleave_surface': (
        'Cleave a surface slab POSCAR (the function of Models › surface): from a bulk structure file in the '
        'folder and Miller indices, or from an ASE metal preset (fcc111, fcc100, fcc110, bcc100, bcc110, bcc111, '
        'hcp0001) with element and lattice constant. Sets in-plane repeats, number of layers, bottom layers '
        'fixed with selective dynamics, total vacuum and whether the slab sits at the bottom of the cell. '
        'For a metal surface with a given lattice constant use the preset; build_bulk first only when the '
        'surface needs a bulk file. With a bulk file the in-plane cell comes from that cell: a conventional '
        'cubic cell gives a larger surface cell than the primitive one (fcc(111) from the cubic cell has 4 '
        'atoms per layer, from the primitive cell 1). Report the atoms, layers, fixed atoms and vacuum from the '
        'result and check them against the request.',
        {'bulk': _p('string', PATH_IN + ' (bulk POSCAR/CONTCAR/CIF); leave out when using preset'),
         'miller': _p('array', 'Miller indices h k l (with bulk)', items={'type': 'integer'}),
         'preset': _p('string', 'ASE metal surface', enum=['fcc111', 'fcc100', 'fcc110', 'bcc100', 'bcc110',
                                                             'bcc111', 'hcp0001']),
         'symbol': _p('string', 'element of the preset, e.g. Cu'),
         'a': _p('number', 'preset cubic (or hcp) lattice constant a in Å'),
         'c': _p('number', 'hcp0001 lattice constant c in Å'),
         'repeat': _p('array', 'in-plane repetitions nx, ny (e.g. [2, 2] for 2x2)', items={'type': 'integer'}),
         'layers': _p('integer', 'number of atomic layers'),
         'fixed_layers': _p('integer', 'bottom layers fixed (F F F), default 0'),
         'vacuum_total': _p('number', 'total vacuum between the slab and its periodic image in Å '
                                      '(a "vacuum of 10 Å" means 10); default 15'),
         'bottom': _p('boolean', 'slab at the bottom of the cell with all vacuum above (default: centred)'),
         'output': _p('string', PATH_OUT)},
        ('layers', 'output'), True, ('bulk',), ('output',),
        lambda a: ['slab', *([a['bulk']] if a.get('bulk') else []),
                   *(['--miller', *map(str, a['miller'])] if a.get('miller') else []),
                   *[x for k in ('preset', 'symbol', 'a', 'c') if a.get(k) not in (None, '') for x in ('--'+k, str(a[k]))],
                   *(['--repeat', *map(str, a['repeat'])] if a.get('repeat') else []),
                   '--layers', str(a['layers']), '--fixed', str(a.get('fixed_layers', 0)),
                   *(['--vacuum-total', str(a['vacuum_total'])] if a.get('vacuum_total') is not None else []),
                   *(['--bottom'] if a.get('bottom') else []), '-o', a['output']], 300),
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
    # Batch 3 (1.8.0): analysis of finished runs, p4v analyze (lib/p4vasp/analysis_cli.py).
    'band_gap': (
        'Band gap of a finished run from vasprun.xml: gap, direct or indirect, VBM and CBM energies and their '
        'k-points, per spin when spin-polarized. Read only.',
        {'source': _p('string', 'vasprun.xml or its folder; default the calculation folder')},
        (), False, ('source',), (),
        lambda a: ['analyze', 'bands', a.get('source') or '.'], 300),
    'dos_summary': (
        'DOS of a finished run (vasprun.xml, or DOSCAR with POSCAR beside it): Fermi level and DOS at E_F; with atoms or elements also the band '
        'centre, width, filling and upper edge of the chosen orbitals (d-band centre), as on the DOS page. Read only.',
        {'source': _p('string', 'vasprun.xml, DOSCAR or their folder; default the calculation folder'),
         'atoms': _p('string', '1-based atom numbers or ranges, e.g. "1-4,9"'),
         'elements': _p('string', 'element symbols instead of atoms, e.g. "Pt" or "Pt,Ni"'),
         'orbitals': _p('string', 's, p, d, f or components such as dxy,dyz; default d'),
         'spin': _p('string', 'spin channels', enum=['both', 'up', 'down']),
         'emin': _p('number', 'lower energy limit relative to E_F in eV; default the full range'),
         'emax': _p('number', 'upper energy limit relative to E_F in eV; default the full range')},
        (), False, ('source',), (),
        lambda a: ['analyze', 'dos', a.get('source') or '.',
                   *[x for k in ('atoms', 'elements', 'orbitals', 'spin') if a.get(k) for x in ('--'+k, str(a[k]))],
                   *[x for k in ('emin', 'emax') if k in a for x in ('--'+k, str(a[k]))]], 300),
    'work_function': (
        'Work function of a slab from LOCPOT: vacuum level (maximum of the plane-averaged potential), Fermi level '
        'from vasprun.xml or OUTCAR beside it, and their difference. Read only.',
        {'source': _p('string', 'LOCPOT or its folder; default the calculation folder'),
         'axis': _p('string', 'surface normal', enum=['X', 'Y', 'Z'])},
        (), False, ('source',), (),
        lambda a: ['analyze', 'workfunction', a.get('source') or '.', '--axis', a.get('axis') or 'Z'], 300),
    'convergence_summary': (
        'Ionic convergence of a run (vasprun.xml): energy and maximum force per step, force on free coordinates, '
        'and whether EDIFFG in INCAR is met; optionally the force on chosen atoms. Read only.',
        {'source': _p('string', 'vasprun.xml or its folder; default the calculation folder'),
         'atoms': _p('string', '1-based atom numbers or ranges to report separately')},
        (), False, ('source',), (),
        lambda a: ['analyze', 'convergence', a.get('source') or '.', *(['--atoms', a['atoms']] if a.get('atoms') else [])], 300),
    'vibration_summary': (
        'Frequencies of a VASP frequency run (OUTCAR with IBRION 5-8): all modes in cm-1 (imaginary as negative), '
        'imaginary modes, zero-point energy. Read only.',
        {'source': _p('string', 'OUTCAR or its folder; default the calculation folder')},
        (), False, ('source',), (),
        lambda a: ['analyze', 'vibrations', a.get('source') or '.'], 300),
    'thermochemistry': (
        'Thermal corrections from a frequency run: harmonic (adsorbates: ZPE, U, S, F) or ideal gas (molecules: '
        'ZPE, H, S, G at the pressure). Imaginary modes are excluded; for the ideal gas the lowest real modes are '
        'treated as translations/rotations. Read only.',
        {'source': _p('string', 'OUTCAR or its folder; default the calculation folder'),
         'model': _p('string', 'harmonic for adsorbates/solids, gas for free molecules', enum=['harmonic', 'gas']),
         'temperature': _p('number', 'K'), 'pressure': _p('number', 'Pa, gas only; default 101325'),
         'geometry': _p('string', 'gas only', enum=['monatomic', 'linear', 'nonlinear']),
         'spin': _p('number', 'total spin S of the molecule, gas only; default 0'),
         'symmetry': _p('integer', 'rotational symmetry number, gas only; default 1'),
         'energy': _p('number', 'electronic energy in eV to add (else corrections only)'),
         'use_outcar_energy': _p('boolean', 'add the electronic energy read from OUTCAR')},
        ('model', 'temperature'), False, ('source',), (),
        lambda a: ['analyze', 'thermo', a.get('source') or '.', '--model', a['model'], '--temperature', str(a['temperature']),
                   *[x for k in ('pressure', 'geometry', 'spin', 'symmetry', 'energy') if k in a for x in ('--'+k, str(a[k]))],
                   *(['--outcar-energy'] if a.get('use_outcar_energy') else [])], 300),
    'export_plot_png': (
        'Save a plot of a finished run as a new PNG: dos (total and per element, optionally one orbital shell), '
        'bands (band structure along the KPOINTS path), convergence (energy and force per step) or workfunction '
        '(plane-averaged LOCPOT with vacuum and Fermi levels).',
        {'plot': _p('string', 'what to plot', enum=['dos', 'bands', 'convergence', 'workfunction']),
         'source': _p('string', 'vasprun.xml or folder (LOCPOT or folder for workfunction)'),
         'output': _p('string', PATH_OUT + ' (.png)'),
         'emin': _p('number', 'energy window below E_F in eV (dos -10, bands -4)'),
         'emax': _p('number', 'energy window above E_F in eV (dos 5, bands 4)'),
         'orbitals': _p('string', 'dos only: s, p, d or f projections per element'),
         'axis': _p('string', 'workfunction only', enum=['X', 'Y', 'Z']),
         'title': _p('string', 'plot title')},
        ('plot', 'source', 'output'), True, ('source',), ('output',),
        lambda a: ['analyze', 'plot', a['plot'], a['source'], '-o', a['output'],
                   *[x for k in ('emin', 'emax', 'orbitals', 'axis', 'title') if k in a and a[k] not in (None, '')
                     for x in ('--'+k, str(a[k]))]], 300),
}
JSON_COMMANDS = {'energy', 'structure', 'minforce', 'extract', 'supercell', 'unselect', 'sortz', 'bulk', 'slab',
                 'potcar', 'relax', 'analyze'}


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
