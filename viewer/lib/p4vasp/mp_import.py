"""Materials Project search and structure import, run in the short-lived science worker.

Uses the public REST API (api.materialsproject.org, header X-API-KEY) through urllib and
pymatgen, so no extra package is needed. The API key arrives on stdin and is never
written to results, files or error messages.
"""
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import sys
from urllib.parse import urlencode
import urllib.error
import urllib.request

# Source execution must work without importing native p4vasp extensions.
if __package__ in (None, ''):
    source = Path(__file__).resolve()
    sys.path = [item for item in sys.path if Path(item).resolve() != source.parent]
    sys.path.insert(0, str(source.parents[1]))

API = 'https://api.materialsproject.org/materials/summary/'
SEARCH_FIELDS = ('material_id', 'formula_pretty', 'symmetry', 'energy_above_hull', 'is_stable',
                 'nsites', 'theoretical', 'band_gap')
FETCH_FIELDS = ('material_id', 'formula_pretty', 'structure', 'symmetry', 'energy_above_hull', 'builder_meta')
CELLS = ('as stored', 'primitive', 'conventional')
SEARCH_LIMIT = 50
TIMEOUT = 30
_open = urllib.request.urlopen  # replaced in offline tests

ID = r'(?:mp|mvc)-\d+'
ELEMENT = r'[A-Z][a-z]?'


def parse_query(text):
    """mp-IDs, a chemical system (Li-Fe-O) or a formula (Fe2O3, wildcards allowed)."""
    text = str(text).strip()
    if not text or len(text) > 200:
        raise ValueError('Enter a Materials Project ID (mp-149), formula (Fe2O3) or chemical system (Li-Fe-O).')
    if re.fullmatch(ID+r'(?:\s*[,\s]\s*'+ID+r')*', text):
        return {'material_ids': ','.join(re.findall(ID, text))}
    if re.fullmatch(ELEMENT+r'(?:-'+ELEMENT+r')+', text):
        return {'chemsys': text}
    if re.fullmatch(r'[A-Za-z0-9().*]+', text):
        return {'formula': text}
    raise ValueError('Use an mp-ID, a formula such as Fe2O3, or a chemical system such as Li-Fe-O.')


def api_key(request):
    key = str(request.get('api_key') or '').strip()
    if not key:
        from p4vasp.mp_key import load
        key = load()[0]
    if not key:
        raise ValueError('No Materials Project API key. Add it in Settings › General.')
    return key


def get(params, key):
    url = API+'?'+urlencode(params)
    request = urllib.request.Request(url, headers={'X-API-KEY': key, 'Accept': 'application/json',
                                                   'User-Agent': 'p4vasp'})
    try:
        with _open(request, timeout=TIMEOUT) as response:
            payload = json.loads(response.read().decode('utf-8'))
    except urllib.error.HTTPError as error:
        if error.code in (401, 403):
            raise RuntimeError('The Materials Project rejected the API key (HTTP %d). Check Settings › General.' % error.code) from None
        if error.code == 429:
            raise RuntimeError('Materials Project rate limit reached (HTTP 429). Wait a moment and try again.') from None
        raise RuntimeError('Materials Project request failed (HTTP %d).' % error.code) from None
    except urllib.error.URLError as error:
        raise RuntimeError('Cannot reach api.materialsproject.org: %s' % error.reason) from None
    except ValueError:
        raise RuntimeError('The Materials Project returned an unreadable response.') from None
    if not isinstance(payload, dict) or not isinstance(payload.get('data'), list):
        raise RuntimeError('Unexpected Materials Project response.')
    return payload


def _symmetry(doc):
    symmetry = doc.get('symmetry') or {}
    return symmetry.get('symbol') or '', symmetry.get('number'), symmetry.get('crystal_system') or ''


def search(request):
    params = parse_query(request.get('query', ''))
    params.update(deprecated='false', _fields=','.join(SEARCH_FIELDS), _limit=SEARCH_LIMIT)
    payload = get(params, api_key(request))
    rows = []
    for doc in payload['data']:
        symbol, number, system = _symmetry(doc)
        rows.append(dict(material_id=str(doc.get('material_id', '')), formula=doc.get('formula_pretty') or '',
                         spacegroup=symbol, spacegroup_number=number, crystal_system=system,
                         energy_above_hull=doc.get('energy_above_hull'), is_stable=bool(doc.get('is_stable')),
                         nsites=doc.get('nsites'), theoretical=bool(doc.get('theoretical')),
                         band_gap=doc.get('band_gap')))
    hull = lambda row: row['energy_above_hull'] if isinstance(row['energy_above_hull'], (int, float)) else math.inf
    rows.sort(key=lambda row: (hull(row), row['nsites'] or 0, row['material_id']))
    total = (payload.get('meta') or {}).get('total_doc')
    return dict(rows=rows, total=total if isinstance(total, int) else len(rows),
                api_version=(payload.get('meta') or {}).get('api_version'))


def repeats(value):
    from p4vasp.bulk_geometry import MAX_ATOMS
    if not isinstance(value, (list, tuple)) or len(value) != 3:
        raise ValueError('Enter three positive integer supercell repetitions.')
    counts = []
    for item in value:
        if isinstance(item, bool) or str(item).strip() not in tuple(str(i) for i in range(1, 101)):
            raise ValueError('Each repetition must be an integer from 1 to 100.')
        counts.append(int(item))
    if math.prod(counts) > MAX_ATOMS:
        raise ValueError('Supercell exceeds the 10000 atom limit.')
    return counts


def fetch(request):
    material_id = str(request.get('material_id', '')).strip()
    if not re.fullmatch(ID, material_id):
        raise ValueError('Select a Materials Project entry (mp-…) first.')
    cell = request.get('cell', 'as stored')
    if cell not in CELLS:
        raise ValueError('Choose a cell: '+', '.join(CELLS)+'.')
    counts = repeats(request.get('repeat', (1, 1, 1)))
    payload = get(dict(material_ids=material_id, _fields=','.join(FETCH_FIELDS)), api_key(request))
    docs = [doc for doc in payload['data'] if str(doc.get('material_id')) == material_id]
    if not docs:
        raise ValueError(material_id+' was not found (it may be deprecated or not public).')
    return structure_result(docs[0], cell, counts, (payload.get('meta') or {}).get('api_version'))


def pymatgen_version():
    try:
        from importlib.metadata import version
        return version('pymatgen')
    except Exception:
        return ''


def structure_result(doc, cell, counts, api_version=None):
    """Build the Bulk-page result (POSCAR text, cell, provenance) from one summary document."""
    try:
        from pymatgen.core import Structure
        from pymatgen.io.vasp.inputs import Poscar
        from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
    except ImportError as error:
        raise RuntimeError('pymatgen is unavailable. Run bash install/install-science.sh. '+str(error)) from error
    from p4vasp.bulk_geometry import MAX_ATOMS
    structure = Structure.from_dict(doc['structure'])
    if cell != 'as stored':
        analyzer = SpacegroupAnalyzer(structure, symprec=0.1)
        structure = (analyzer.get_primitive_standard_structure() if cell == 'primitive'
                     else analyzer.get_conventional_standard_structure())
    if len(structure)*math.prod(counts) > MAX_ATOMS:
        raise ValueError('Supercell exceeds the 10000 atom limit.')
    if counts != [1, 1, 1]: structure.make_supercell(counts)
    structure = structure.get_sorted_structure()
    material_id = str(doc['material_id'])
    database = (doc.get('builder_meta') or {}).get('database_version') or ''
    symbol, number, system = _symmetry(doc)
    comment = '%s %s from Materials Project %s (%s cell)' % (material_id, doc.get('formula_pretty', ''), database, cell)
    lattice = structure.lattice
    if not math.isfinite(lattice.volume) or lattice.volume <= 1e-10:
        raise ValueError('The imported cell is degenerate.')
    formula = structure.composition.formula.replace(' ', '')
    source = dict(database='Materials Project', material_id=material_id, url='https://next-gen.materialsproject.org/materials/'+material_id,
                  formula_pretty=doc.get('formula_pretty'), spacegroup=symbol, spacegroup_number=number,
                  crystal_system=system, energy_above_hull=doc.get('energy_above_hull'),
                  database_version=database, api_version=api_version, cell=cell, repeat=counts, symprec=0.1 if cell != 'as stored' else None,
                  retrieved=datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
                  pymatgen_version=pymatgen_version(),
                  note='Computed (DFT-relaxed) structure from the Materials Project database; check the functional before reuse.')
    return {'poscar': Poscar(structure, comment=comment).get_str(), 'atoms': len(structure), 'formula': formula,
            'cell': lattice.matrix.tolist(), 'volume': float(lattice.volume), 'source': source,
            'request': {'name': doc.get('formula_pretty') or formula, 'source': 'Materials Project',
                        'material_id': material_id, 'cell': cell, 'repeat': counts}}


def run_request(request):
    action = request.get('action')
    if action == 'search': return search(request)
    if action == 'fetch': return fetch(request)
    raise ValueError('Unknown Materials Project action.')


def worker_command():
    from p4vasp.model_worker import bundled_worker, scientific_python
    if not (os.environ.get('P4VASP_PYMATGEN_PYTHON') or os.environ.get('P4VASP_SCIENCE_PYTHON')):
        bundled = bundled_worker()
        if bundled is not None: return [str(bundled), '--mp']
    python = scientific_python('pymatgen')
    if python is None:
        raise RuntimeError('pymatgen is unavailable. Run bash install/install-science.sh.')
    script = Path(__file__).resolve()
    if not script.is_file(): raise RuntimeError('This build lacks the Materials Project worker source.')
    return [python, str(script)]


if __name__ == '__main__':
    try:
        result = run_request(json.load(sys.stdin))
        print(json.dumps({'ok': True, 'result': result}))
    except Exception as error:
        print(json.dumps({'ok': False, 'error': str(error)}))
        sys.exit(1)
