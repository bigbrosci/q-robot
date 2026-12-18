"""Materials Project worker with canned HTTP responses (no network), for GUI tests.

Runs the real p4vasp.mp_import request handling under the science Python.
"""
import io
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from p4vasp import mp_import  # noqa: E402

SI = {'@module': 'pymatgen.core.structure', '@class': 'Structure', 'charge': 0,
      'lattice': {'matrix': [[0, 2.7155, 2.7155], [2.7155, 0, 2.7155], [2.7155, 2.7155, 0]]},
      'sites': [{'species': [{'element': 'Si', 'occu': 1}], 'abc': [0, 0, 0], 'label': 'Si', 'properties': {}},
                {'species': [{'element': 'Si', 'occu': 1}], 'abc': [.25, .25, .25], 'label': 'Si', 'properties': {}}]}
DOCS = [dict(material_id='mp-149', formula_pretty='Si', structure=SI, energy_above_hull=0, is_stable=True, nsites=2,
             theoretical=False, band_gap=.6, symmetry=dict(symbol='Fd-3m', number=227, crystal_system='Cubic'),
             builder_meta=dict(database_version='2026.01.01')),
        dict(material_id='mp-165', formula_pretty='Si', energy_above_hull=.012, is_stable=False, nsites=4,
             theoretical=True, symmetry=dict(symbol='P6_3/mmc', number=194, crystal_system='Hexagonal'))]


class Response(io.BytesIO):
    def __enter__(self): return self
    def __exit__(self, *_): self.close()


def opener(request, timeout=None):
    assert request.get_header('X-api-key'), 'missing API key header'
    ids = [doc for doc in DOCS if 'material_ids=mp-149' in request.full_url]
    data = ids if 'material_ids=' in request.full_url else DOCS
    return Response(json.dumps(dict(data=data, meta=dict(total_doc=len(data), api_version='test'))).encode())


mp_import._open = opener
try:
    print(json.dumps({'ok': True, 'result': mp_import.run_request(json.load(sys.stdin))}))
except Exception as error:
    print(json.dumps({'ok': False, 'error': str(error)}))
    sys.exit(1)
