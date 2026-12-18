"""Where the AI assistant puts the files it makes (1.18.3, user request 2026-12-17).

One folder per system inside p4vasp_ai: a new structure is saved as p4vasp_ai/<system>/POSCAR, the
VASP inputs (INCAR, KPOINTS, POTCAR) go beside it, and pictures go beside the structure they show.
Before, every file landed loose in p4vasp_ai and the inputs in folders like Pt_bulk_vasp_inputs_2.
Pure path logic, so it can be tested without running any command.
"""
from pathlib import Path
import re

AI_FOLDER = 'p4vasp_ai'
CHAT_FOLDER = 'chats'  # saved conversations: p4vasp_ai/chats
# Tools whose output is a structure; it becomes <system>/POSCAR.  The suffix names a derived
# structure when the given name says nothing (e.g. a supercell of p4vasp_ai/Pt_bulk/POSCAR).
STRUCTURE_TOOLS = {'write_structure_step': '_step', 'write_lowest_force_structure': '_min_force',
                   'make_supercell': '_supercell', 'remove_selective_dynamics': '_free',
                   'sort_atoms_by_z': '_sorted', 'build_bulk': '', 'cleave_surface': '', 'pre_relax': '_relaxed'}
# Tools whose output goes beside the structure (or run) they read: (input key, output key).
BESIDE_TOOLS = {'render_structure_png': ('structure', 'output'), 'export_plot_png': ('source', 'output'),
                'write_potcar': ('poscar', 'output')}
POSCAR_SUFFIXES = ('', '.vasp', '.poscar', '.contcar')
PLAIN = re.compile(r'[^A-Za-z0-9_.+-]+')


def is_bare(value):
    return isinstance(value, str) and value.strip() not in ('', '.') and not any(c in value for c in '/\\')


def bare_or_ai_root(value):
    """The file name when value is a bare name or p4vasp_ai/<name>; else None (the model chose a folder)."""
    if not isinstance(value, str):
        return None
    value = value.strip().replace('\\', '/')
    if value.startswith(AI_FOLDER + '/'):
        value = value[len(AI_FOLDER)+1:]
    return value if is_bare(value) else None


def system_stem(name):
    """'POSCAR_Pt_bulk' / 'Pt_bulk.vasp' / 'Pt-bulk-POSCAR' -> 'Pt_bulk'; 'POSCAR' -> ''."""
    stem = name
    if Path(name).suffix.lower() in POSCAR_SUFFIXES[1:]:
        stem = Path(name).stem
    stem = re.sub(r'^(POSCAR|CONTCAR)(?=$|[_.\-\s])[_.\-\s]*', '', stem, flags=re.I)
    stem = re.sub(r'[_.\-\s]*(?<![A-Za-z])(POSCAR|CONTCAR)$', '', stem, flags=re.I)
    return PLAIN.sub('_', stem).strip('._-')


def file_name(name, arguments):
    """POSCAR for a POSCAR-type name; other formats (XYZ, CIF) keep the name the model gave."""
    if arguments.get('xyz') or Path(name).suffix.lower() not in POSCAR_SUFFIXES:
        return name
    return 'POSCAR'


def formula(path):
    """Fe2O3 from a POSCAR's species and counts; '' if it can't be read."""
    try:
        lines = Path(path).read_text(encoding='utf-8', errors='replace').splitlines()
        species, counts = lines[5].split(), lines[6].split()
        return ''.join(s + (c if c != '1' else '') for s, c in zip(species, counts) if int(c))
    except (OSError, IndexError, ValueError):
        return ''


def system_folder_of(folder, relative):
    """'p4vasp_ai/Pt_bulk' when relative is a file (or folder) inside p4vasp_ai/<system>/; else None."""
    if not isinstance(relative, str) or not relative.strip():
        return None
    try:
        parts = (Path(folder)/relative).resolve().relative_to(Path(folder).resolve()/AI_FOLDER).parts
    except ValueError:
        return None
    if len(parts) >= 2 or (len(parts) == 1 and (Path(folder)/AI_FOLDER/parts[0]).is_dir()):
        return AI_FOLDER + '/' + parts[0]
    return None


def default_name(tool, arguments, folder, source):
    """A system name when the output name says nothing (e.g. 'POSCAR')."""
    if tool == 'build_bulk':
        return '_'.join(x for x in (arguments.get('formula'), arguments.get('prototype')) if x)
    if tool == 'cleave_surface':
        miller = ''.join(str(i) for i in arguments.get('miller') or [])
        return '_'.join(x for x in (arguments.get('symbol'), arguments.get('preset') or miller) if x)
    base = system_folder_of(folder, source) if source else None
    if base:
        return base.split('/')[-1] + STRUCTURE_TOOLS.get(tool, '')
    if not source:
        return ''
    path = (Path(folder)/source).resolve()
    if path.is_file() and Path(source).name.upper().startswith(('POSCAR', 'CONTCAR')):
        return formula(path)
    run = path if path.is_dir() else path.parent  # a run folder (vasprun.xml, OUTCAR): its name
    name = run.name if run != Path(folder).resolve() else ''
    return name + STRUCTURE_TOOLS.get(tool, '') if name else formula(path)


def unique(folder, name):
    """p4vasp_ai/<name>, numbered _2, _3 ... when that folder already exists."""
    name = PLAIN.sub('_', name).strip('._-') or 'structure'
    target, n = '%s/%s' % (AI_FOLDER, name), 1
    while (Path(folder)/target).exists():
        n += 1
        target = '%s/%s_%d' % (AI_FOLDER, name, n)
    return target


def structure_output(tool, arguments, folder, given, source):
    """p4vasp_ai/<system>/POSCAR for a structure the model named `given` (a bare name)."""
    name, default = system_stem(given), default_name(tool, arguments, folder, source)
    if name and not re.search('[A-Za-z]', name) and default:  # 'POSCAR_221' -> Pt_bulk_221
        name = re.sub(re.escape(STRUCTURE_TOOLS.get(tool, '')) + '$', '', default) + '_' + name if STRUCTURE_TOOLS.get(tool) else default + '_' + name
    name = name or default
    return unique(folder, name) + '/' + file_name(given, arguments)


def inputs_directory(folder, structure):
    """Where write_vasp_inputs writes when no folder is given: beside a structure that is already in its
    own system folder (if that folder has no INCAR or KPOINTS yet), else a new system folder."""
    base = system_folder_of(folder, structure)
    if base and Path(structure).name in ('POSCAR', 'CONTCAR') \
            and not any((Path(folder)/base/n).exists() for n in ('INCAR', 'KPOINTS')):
        return base
    name = system_stem(Path(structure).name)
    if not name and base:
        name = base.split('/')[-1]
    if not name:
        name = formula(Path(folder)/structure)
    return unique(folder, name or 'inputs')
