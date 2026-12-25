"""Local-only PAW library selection and exact-byte POTCAR assembly (no GUI)."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import tempfile

import p4vasp
from p4vasp.element_data import SYMBOLS
from p4vasp.resource_data import ResourceStore

NAME = r'[A-Z][a-z]?(?:[_.0-9][A-Za-z0-9_.+-]*)?'
DEFAULT_LIBRARY = 'potpaw_PBE.64'


def validate_settings(data):
    if not isinstance(data, dict) or type(data.get('version')) is not int or data['version'] != 1:
        raise ValueError('Unsupported POTCAR settings version.')
    if not isinstance(data.get('library'), str) or not isinstance(data.get('preferences'), dict):
        raise ValueError('Invalid POTCAR library/preferences.')
    recommendation = data.get('recommendation', {})
    if not isinstance(recommendation, dict) or not isinstance(recommendation.get('standard'), dict):
        raise ValueError('Missing POTCAR recommendation table.')
    for symbol, name in recommendation['standard'].items():
        check_name(name, symbol)
    for library, choices in data['preferences'].items():
        if not isinstance(library, str) or not isinstance(choices, dict):
            raise ValueError('Invalid per-library POTCAR preferences.')
        for symbol, name in choices.items(): check_name(name, symbol)
    return data


def check_name(name, symbol=None):
    if not isinstance(name, str) or not re.fullmatch(NAME, name):
        raise ValueError('Invalid potential name: '+str(name))
    element = re.match(r'[A-Z][a-z]?', name)[0]
    if element not in SYMBOLS or (symbol is not None and element != symbol):
        raise ValueError('Potential does not match element '+str(symbol)+': '+name)
    return element


def settings(store=None):
    return json.loads((store or ResourceStore()).read('potcar')[0])


def library_root():
    # Frozen distributions keep user data beside the launcher, outside _MEIPASS.
    import sys
    home = Path(sys.executable).parent if getattr(sys, 'frozen', False) else Path(p4vasp.p4vasp_home)
    return home/'database'


def potentials(folder):
    folder = Path(folder).expanduser().resolve()
    return {p.parent.name: p for p in sorted(folder.glob('*/POTCAR'))
            if p.is_file() and re.fullmatch(NAME, p.parent.name)}


def libraries(root=None):
    root = Path(root) if root is not None else library_root()
    if not root.is_dir(): return []
    candidates = [root] if potentials(root) else []
    candidates += [p for p in sorted(root.iterdir()) if p.is_dir() and potentials(p)]
    return [p.resolve() for p in candidates]


def library_label(folder):
    folder = Path(folder)
    metadata = folder/'.p4vasp-library.json'
    if metadata.exists():
        info = json.loads(metadata.read_text(encoding='utf-8'))
        return str(info.get('label', folder.name))
    return folder.name+' (version not verified)'


def choose_library(config, requested=None, root=None):
    value = requested or config['library']
    if not value and root is None:
        value = os.environ.get('QROBOT_POTCAR_DIR') or os.environ.get('QROB_POTCAR_DIR')
        if not value:
            for folder in (Path.home()/'.q-robot/potcars', Path.home()/'.qrob/potcars'):
                if folder.is_dir() and potentials(folder):
                    return folder.resolve()
    if value:
        direct = Path(value).expanduser()
        base = Path(root) if root is not None else library_root()
        aliases = ('potcars', '6.4')
        if not direct.exists() and (direct.resolve() in {(base/name).resolve() for name in aliases} or value in aliases) and (base/DEFAULT_LIBRARY).is_dir():
            direct = base/DEFAULT_LIBRARY
        if not direct.is_dir():
            matches = [p for p in libraries(root) if p.name == value]
            if len(matches) != 1: raise ValueError('Library not found: '+str(value))
            direct = matches[0]
        if not potentials(direct): raise ValueError('No element/POTCAR files in '+str(direct))
        return direct.resolve()
    found = libraries(root)
    if len(found) == 1: return found[0]
    if not found: raise ValueError('No POTCAR library. Copy element/POTCAR folders into '+str((Path(root) if root is not None else library_root())/DEFAULT_LIBRARY))
    raise ValueError('Several libraries found. Select one in Generate POTCAR, or use --library PATH.')


def preferred(config, library, symbol):
    library = Path(library).resolve()
    default = config['recommendation']['standard'].get(symbol, '')
    if library == (library_root()/DEFAULT_LIBRARY).resolve():
        for name in ('potcars', '6.4'):
            old = library_root()/name
            if not old.exists():
                default = config['preferences'].get(str(old.resolve()), {}).get(symbol, default)
    return config['preferences'].get(str(library), {}).get(symbol, default)


def save_preferences(store, library, choices=None, remember=True, expected=None):
    text, original = store.read('potcar')
    if expected is not None and original != expected:
        raise ValueError('POTCAR settings changed. Reopen this window before saving.')
    config = json.loads(text); library = str(Path(library).expanduser().resolve())
    if remember: config['library'] = library
    available = potentials(library)
    for symbol, name in (choices or {}).items():
        check_name(name, symbol)
        if name not in available: raise ValueError('Potential not found: '+name)
        entries = config['preferences'].setdefault(library, {})
        if name == config['recommendation']['standard'].get(symbol):
            entries.pop(symbol, None)
            if preferred(config, library, symbol) != name:
                # An older library alias can still carry an override.
                entries[symbol] = name
        else:
            entries[symbol] = name
        if not entries:
            config['preferences'].pop(library, None)
    return store.save('potcar', json.dumps(config, ensure_ascii=False, indent=2)+'\n', original)


def poscar_species(path):
    """Read explicit VASP5/6 species blocks; never guess from a VASP4 comment."""
    with Path(path).expanduser().open(encoding='utf-8-sig') as stream:
        lines = [stream.readline() for _ in range(7)]
    return poscar_text_species(''.join(lines))[0]


def poscar_text_species(text):
    """(species block names, counts) from POSCAR text with an explicit species line."""
    lines = (text.splitlines() + ['']*7)[:7]
    names = lines[5].split('!')[0].split()
    counts = lines[6].split('!')[0].split()
    if not names or all(re.fullmatch(r'\d+', s) for s in names):
        raise ValueError('POSCAR has no explicit species line. Specify elements: qr pp Cu O')
    for name in names: check_name(name)
    if len(counts) != len(names) or any(not re.fullmatch(r'\d+', n) for n in counts) or not any(int(n) for n in counts):
        raise ValueError('POSCAR species/count lines do not match.')
    return names, [int(n) for n in counts]


def prepare_for_poscar_text(text, store=None):
    """Plan a POTCAR for POSCAR text (e.g. NEB images) from the saved library defaults."""
    names, counts = poscar_text_species(text)
    config = settings(store); library = choose_library(config)
    records = plan(names, library, config)
    for record, count in zip(records, counts):
        record['count'] = count; record['electrons'] = count*record['zval']
    return dict(library=library, version=library_label(library), records=records,
                payload=b''.join(r['data'] for r in records),
                cutoff=max(r['enmax'] for r in records),
                electrons=sum(r['electrons'] for r in records))


def structure_species(structure):
    if structure is None or not len(structure): raise ValueError('No current structure. Open a POSCAR first.')
    from p4vasp.incar_generator import species_from_structure
    result = []
    for symbol, count in species_from_structure(structure):
        check_name(symbol); result.append(symbol)
    if not result: raise ValueError('Structure has no element identities.')
    return result


def read_potential(path, name):
    payload = Path(path).read_bytes()
    text = payload.decode('ascii', errors='replace')
    titles = re.findall(r'^\s*TITEL\s*=\s*(.+)$', text, re.M)
    if len(titles) != 1 or text.count('End of Dataset') != 1 or not payload.endswith(b'\n'):
        raise ValueError('Expected one complete PAW dataset in '+str(path))
    parts = titles[0].split()
    if len(parts) < 2 or parts[1] != name or not parts[0].startswith('PAW'):
        raise ValueError('Directory/TITEL mismatch for '+name)
    def number(tag):
        found = re.search(r'\b'+tag+r'\s*=\s*([-+0-9.EeDd]+)', text)
        value = float(found[1].replace('D','E').replace('d','e')) if found else 0
        if not math.isfinite(value) or value <= 0: raise ValueError('Missing/invalid '+tag+' in '+name)
        return value
    functional = re.search(r'\bLEXCH\s*=\s*(\w+)', text)
    if not functional: raise ValueError('Missing LEXCH in '+name)
    return dict(name=name, title=titles[0].strip(), functional=functional[1],
                zval=number('ZVAL'), enmax=number('ENMAX'),
                sha256=hashlib.sha256(payload).hexdigest(), path=str(Path(path).resolve()), data=payload)


def plan(species, library, config, overrides=None):
    if not species: raise ValueError('No species supplied.')
    available = potentials(library); records = []
    for index, requested in enumerate(species):
        symbol = check_name(requested)
        name = (overrides or {}).get(index) or (overrides or {}).get(symbol) or (requested if requested != symbol else preferred(config, library, symbol))
        if not name: raise ValueError('No recommendation for '+symbol+'. Choose a local potential explicitly.')
        check_name(name, symbol)
        if name not in available:
            raise ValueError('Missing '+name+' in '+str(library)+'. Select a different potential explicitly in Settings › Elements.')
        records.append(dict(symbol=symbol, **read_potential(available[name], name)))
    if len({r['functional'] for r in records}) != 1:
        raise ValueError('Cannot mix exchange-correlation families in one POTCAR.')
    return records


def write_potcar(records, output='POTCAR', overwrite=False):
    """Validate before writing; exact concatenation, exclusive creation by default."""
    if not records: raise ValueError('No potentials to write.')
    output = Path(output).expanduser()
    # Do not replace a symlink or accidentally edit an individual source POTCAR.
    if output.is_symlink(): raise ValueError('Refusing to replace a symbolic link.')
    if any(output.resolve() == Path(r['path']) for r in records):
        raise ValueError('Output would overwrite a source potential.')
    payload = b''.join(r['data'] for r in records)
    fd, temporary = tempfile.mkstemp(prefix='.p4vasp-potcar-', dir=output.parent)
    try:
        with os.fdopen(fd, 'wb') as stream: stream.write(payload)
        if overwrite: os.replace(temporary, output)
        else: os.link(temporary, output)  # Atomic, and fails if output already exists.
    finally:
        if os.path.exists(temporary): os.unlink(temporary)
    return output


def prepare_for_system(system, store=None):
    """Plan from the full initial structure and its local source, never cwd."""
    from urllib.parse import urlsplit, unquote
    if system is None: raise ValueError('Open a local POSCAR first.')
    url = str(system.URL or '')
    if not url: raise ValueError('Save and open a local POSCAR first.')
    parsed = urlsplit(url)
    if Path(url).drive: source = Path(url)
    elif parsed.scheme == 'file' and parsed.netloc in ('', 'localhost'):
        source = Path(unquote(parsed.path))
    elif parsed.scheme: raise ValueError('POTCAR generation requires a local structure file.')
    else: source = Path(url)
    source = source.expanduser().absolute()
    if source.is_dir(): source = source/'POSCAR'
    if not source.is_file(): raise ValueError('The source structure file is unavailable. Save/open a local POSCAR first.')
    structure = system.INITIAL_STRUCTURE
    species = structure_species(structure)
    from p4vasp.incar_generator import species_from_structure
    counts = [count for symbol, count in species_from_structure(structure)]
    config = settings(store); library = choose_library(config)
    records = plan(species, library, config)
    output = source.parent/'POTCAR'
    if output.resolve() == source.resolve(): raise ValueError('Output would overwrite the source structure file.')
    if output.resolve().is_relative_to(library): raise ValueError('Output must be outside the source potential library.')
    for record, count in zip(records, counts):
        record['count'] = count; record['electrons'] = count*record['zval']
    return dict(library=library, version=library_label(library), records=records,
                output=output, source=source,
                cutoff=max(r['enmax'] for r in records),
                electrons=sum(r['electrons'] for r in records))
