"""AI tools that prepare VASP inputs from a structure (shared by V1 and V2; no GTK).

analyze_structure   what the POSCAR is (bulk, slab, molecule ...) and suggested presets/k-points
list_incar_presets  the INCAR generator's presets (Settings-editable, ~/.p4vasp/resources)
write_vasp_inputs   INCAR (incar_generator, as the INCAR page), Gamma-centred KPOINTS and
                    POTCAR (p4v potcar) in one step; the card shows the files first.
Nothing is overwritten: when INCAR/KPOINTS/POTCAR exist, the model must pick a new folder,
and the structure is copied there as POSCAR.
"""
import json
from pathlib import Path

from p4vasp import input_advice

SECTIONS = ('d_start', 'd_elec', 'd_ionic', 'd_ismear')   # the INCAR page's standard sections


class InputError(Exception):
    pass


def _inside(folder, value):
    path = (folder/(value or '.')).resolve()
    if path != folder and folder not in path.parents:
        raise InputError('%s is outside the calculation folder.' % value)
    return path


def _structure(folder, name):
    path = _inside(folder, name or 'POSCAR')
    if not path.is_file():
        raise InputError('%s does not exist.' % (name or 'POSCAR'))
    try:
        return path, input_advice.read_poscar(path.read_text(encoding='utf-8', errors='replace'))
    except input_advice.PoscarError as error:
        raise InputError('%s: %s' % (name or 'POSCAR', error)) from None


def analyze_structure(folder, input='POSCAR'):
    _, poscar = _structure(folder, input)
    return json.dumps(input_advice.analyze(poscar), ensure_ascii=False)


def list_incar_presets():
    from p4vasp.incar_generator import load_presets
    config = load_presets()
    return json.dumps({'categories': {category: {name: entry['params'] for name, entry in items.items()}
                                      for category, items in config['categories'].items()},
                       'standard_sections_always_included': {k: config['standard'][k] for k in SECTIONS},
                       'note': 'Later presets override earlier ones; Tasks come last; custom tags override all.'},
                      ensure_ascii=False)


def plan(folder, structure='POSCAR', presets=(), custom='', kpoints=None, potcar=True, directory='.'):
    """Everything write_vasp_inputs will write, without writing: dict(target, files {name: text})."""
    from p4vasp.incar_generator import generate_incar, load_presets
    source, poscar = _structure(folder, structure)
    config = load_presets()
    known = {name for items in config['categories'].values() for name in items}
    unknown = [name for name in presets if name not in known]
    if unknown:
        raise InputError('Unknown presets %s; use list_incar_presets.' % ', '.join(unknown))
    target = _inside(folder, directory)
    if target.exists() and not target.is_dir():
        raise InputError('%s is a file.' % directory)
    grid = list(kpoints) if kpoints else input_advice.analyze(poscar, config['elements'])['suggested_kpoints']
    custom = custom or ''
    if 'MAGMOM' in presets and 'MAGMOM' not in custom.upper():
        # the generator's MAGMOM is a 0 placeholder; start from the element defaults instead
        mag = config['elements']['mag_value']
        custom = 'MAGMOM = %s\n' % '  '.join('%d*%s' % (n, mag.get(s, 0) or 0) for s, n in poscar['species'] if n) + custom
    try:
        incar = generate_incar(config, list(presets), list(SECTIONS), custom, poscar['species'],
                               poscar['comment'])
        kpoints_text = input_advice.kpoints_text(grid)
    except ValueError as error:
        raise InputError(str(error)) from None
    files = {'INCAR': incar, 'KPOINTS': kpoints_text}
    if target != source.parent:
        files['POSCAR'] = source.read_text(encoding='utf-8', errors='replace')
    names = list(files) + (['POTCAR'] if potcar else [])
    existing = [name for name in names if (target/name).exists()]
    if existing:
        raise InputError('%s already exist in %s; nothing is overwritten. Choose a new directory '
                         '(the structure is copied there as POSCAR).' % (', '.join(existing), directory or '.'))
    return dict(target=target, files=files, potcar=potcar,
                potcar_order=' '.join(s for s, n in poscar['species'] if n))


def preview(folder, arguments):
    p = plan(folder, **arguments)
    rel = str(p['target'].relative_to(Path(folder).resolve())) if p['target'] != Path(folder).resolve() else '.'
    lines = ['Folder: %s' % rel, '--- INCAR ---', p['files']['INCAR'].rstrip(),
             '--- KPOINTS ---', p['files']['KPOINTS'].rstrip()]
    if 'POSCAR' in p['files']:
        lines.append('--- POSCAR: copy of %s ---' % arguments.get('structure', 'POSCAR'))
    if p['potcar']:
        lines.append('--- POTCAR: %s (local library) ---' % p['potcar_order'])
    return '\n'.join(lines)


def write_vasp_inputs(folder, runner=None, **arguments):
    folder = Path(folder).resolve()
    p = plan(folder, **arguments)
    p['target'].mkdir(parents=True, exist_ok=True)
    written = []
    for name, text in p['files'].items():
        (p['target']/name).write_text(text, encoding='utf-8')
        written.append(name)
    result = {'folder': str(p['target']), 'written': written}
    if p['potcar']:
        from p4vasp.ai import cli_tools
        rel = p['target'].relative_to(folder)
        try:
            cli_tools.run('write_potcar', folder, {'output': str(rel/'POTCAR'), 'poscar': str(rel/'POSCAR')
                                                   if 'POSCAR' in p['files'] else arguments.get('structure') or 'POSCAR'},
                          runner=runner)
            written.append('POTCAR')
        except cli_tools.CliError as error:
            result['potcar_error'] = str(error)[:2000]
    return json.dumps(result, ensure_ascii=False)


PROPERTIES = {
    'structure': {'type': 'string', 'description': 'POSCAR/CONTCAR in the calculation folder (default POSCAR)'},
    'presets': {'type': 'array', 'items': {'type': 'string'},
                'description': 'INCAR preset names from list_incar_presets, e.g. PBE, Slab, Opt, ISPIN, MAGMOM'},
    'custom': {'type': 'string', 'description': 'extra INCAR lines "TAG = value", one per line; override presets'},
    'kpoints': {'type': 'array', 'items': {'type': 'integer'},
                'description': 'Gamma-centred grid, three integers (default: analyze_structure suggestion)'},
    'potcar': {'type': 'boolean', 'description': 'also assemble POTCAR from the local library (default true)'},
    'directory': {'type': 'string', 'description': 'folder for the inputs, relative to the calculation folder; '
                                                   'created if new. Default: beside a structure in its own p4vasp_ai/<system> folder, '
                                                   'else a new p4vasp_ai/<system> folder. '
                                                   '"." writes beside the structure in the calculation folder '
                                                   '(only when the user asks for that)'},
}
