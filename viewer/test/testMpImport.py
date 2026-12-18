"""Offline Materials Project import: mocked HTTP, real pymatgen; no key or network needed.
Run with .venv-science/bin/python (or P4VASP_PYMATGEN_PYTHON); skipped without pymatgen.
"""
import io
import json
import os
from pathlib import Path
import stat
import tempfile
import unittest
from unittest.mock import patch
import urllib.error
from urllib.parse import parse_qs, urlsplit

from p4vasp import mp_import, mp_key

try:
    from pymatgen.core import Lattice, Structure
except ImportError:
    Structure = None

KEY = 'TESTKEY_not_real_0123456789'


class Response(io.BytesIO):
    def __enter__(self): return self
    def __exit__(self, *_): self.close()


def silicon():
    # Primitive diamond Si (2 atoms); conventional standard has 8.
    return Structure(Lattice([[0, 2.7155, 2.7155], [2.7155, 0, 2.7155], [2.7155, 2.7155, 0]]),
                     ['Si', 'Si'], [[0, 0, 0], [.25, .25, .25]]).as_dict()


class Opener:
    def __init__(self, payload=None, error=None):
        self.payload, self.error, self.requests = payload, error, []

    def __call__(self, request, timeout=None):
        self.requests.append(request)
        if self.error: raise self.error
        return Response(json.dumps(self.payload).encode())

    def query(self, index=-1):
        return {k: v[0] for k, v in parse_qs(urlsplit(self.requests[index].full_url).query).items()}


class MpKeyTest(unittest.TestCase):
    def setUp(self):
        self.home = tempfile.TemporaryDirectory(); self.addCleanup(self.home.cleanup)
        patcher = patch.object(Path, 'home', return_value=Path(self.home.name)); patcher.start(); self.addCleanup(patcher.stop)
        env = patch.dict(os.environ, {}, clear=False); env.start(); self.addCleanup(env.stop)
        for name in mp_key.ENVIRONMENT: os.environ.pop(name, None)

    def test_save_owner_only_load_order_and_clear(self):
        self.assertEqual(mp_key.load(), ('', ''))
        os.environ['MP_API_KEY'] = 'ENVKEY_12345678'
        self.assertEqual(mp_key.load(), ('ENVKEY_12345678', 'MP_API_KEY'))
        path = mp_key.save('  '+KEY+'\n')
        self.assertEqual(stat.S_IMODE(path.stat().st_mode) & 0o077, 0)
        self.assertEqual(mp_key.load(), (KEY, 'settings'))
        self.assertEqual(mp_key.masked(KEY), '…6789')
        for bad in ('short', 'has space inside', 'x'*200, 'semi;colon12'):
            with self.assertRaises(ValueError): mp_key.save(bad)
        self.assertEqual(mp_key.load(), (KEY, 'settings'))
        mp_key.save('')
        self.assertFalse(path.exists())
        self.assertEqual(mp_key.load()[1], 'MP_API_KEY')


@unittest.skipIf(Structure is None, 'pymatgen missing: run with .venv-science/bin/python')
class MpImportTest(unittest.TestCase):
    def test_parse_query(self):
        self.assertEqual(mp_import.parse_query('mp-149'), {'material_ids': 'mp-149'})
        self.assertEqual(mp_import.parse_query(' mp-149, mp-30 mp-2 '), {'material_ids': 'mp-149,mp-30,mp-2'})
        self.assertEqual(mp_import.parse_query('Li-Fe-O'), {'chemsys': 'Li-Fe-O'})
        self.assertEqual(mp_import.parse_query('Fe2O3'), {'formula': 'Fe2O3'})
        self.assertEqual(mp_import.parse_query('Si'), {'formula': 'Si'})
        for bad in ('', 'Fe2O3; drop', 'mp-', 'a'*300, 'Li-Fe-'):
            with self.assertRaises(ValueError): mp_import.parse_query(bad)

    def test_search_request_sorting_and_no_key_in_result(self):
        docs = [dict(material_id='mp-2', formula_pretty='Si', symmetry=dict(symbol='P6_3/mmc', number=194, crystal_system='Hexagonal'),
                     energy_above_hull=.01, is_stable=False, nsites=4, theoretical=True, band_gap=.5),
                dict(material_id='mp-149', formula_pretty='Si', symmetry=dict(symbol='Fd-3m', number=227, crystal_system='Cubic'),
                     energy_above_hull=0, is_stable=True, nsites=2, theoretical=False, band_gap=.6),
                dict(material_id='mp-9', formula_pretty='Si', symmetry=None, energy_above_hull=None, nsites=8)]
        opener = Opener(dict(data=docs, meta=dict(total_doc=3, api_version='0.88.3')))
        with patch.object(mp_import, '_open', opener):
            result = mp_import.search(dict(query='Si', api_key=KEY))
        request = opener.requests[0]
        self.assertTrue(request.full_url.startswith('https://api.materialsproject.org/materials/summary/?'))
        self.assertEqual(request.get_header('X-api-key'), KEY)
        query = opener.query()
        self.assertEqual((query['formula'], query['deprecated'], query['_limit']), ('Si', 'false', '50'))
        self.assertNotIn('structure', query['_fields'].split(','))
        self.assertNotIn(KEY, request.full_url)
        self.assertEqual([row['material_id'] for row in result['rows']], ['mp-149', 'mp-2', 'mp-9'])
        self.assertEqual(result['rows'][0]['spacegroup'], 'Fd-3m')
        self.assertEqual(result['total'], 3)
        self.assertNotIn(KEY, json.dumps(result))

    def fetch(self, **request):
        doc = dict(material_id='mp-149', formula_pretty='Si', structure=silicon(), energy_above_hull=0,
                   symmetry=dict(symbol='Fd-3m', number=227, crystal_system='Cubic'),
                   builder_meta=dict(database_version='2026.01.01'))
        opener = Opener(dict(data=[doc], meta=dict(api_version='0.88.3')))
        with patch.object(mp_import, '_open', opener):
            result = mp_import.fetch(dict(dict(material_id='mp-149', api_key=KEY), **request))
        return result, opener

    def test_fetch_cells_supercell_and_provenance(self):
        stored, opener = self.fetch()
        self.assertEqual(opener.query()['material_ids'], 'mp-149')
        self.assertIn('structure', opener.query()['_fields'].split(','))
        self.assertEqual(stored['atoms'], 2)
        self.assertEqual(stored['formula'], 'Si2')
        self.assertIn('mp-149 Si from Materials Project 2026.01.01 (as stored cell)', stored['poscar'].splitlines()[0])
        self.assertAlmostEqual(stored['volume'], 2*2.7155**3, places=6)
        conventional = self.fetch(cell='conventional')[0]
        self.assertEqual(conventional['atoms'], 8)
        self.assertAlmostEqual(conventional['volume'], 4*stored['volume'], places=4)
        primitive = self.fetch(cell='primitive', repeat=['2', 1, '1'])[0]
        self.assertEqual(primitive['atoms'], 4)
        source = primitive['source']
        self.assertEqual((source['material_id'], source['database_version'], source['cell'], source['repeat']),
                         ('mp-149', '2026.01.01', 'primitive', [2, 1, 1]))
        self.assertEqual(primitive['request']['source'], 'Materials Project')
        for result in (stored, conventional, primitive):
            self.assertNotIn(KEY, json.dumps(result))
        from pymatgen.io.vasp.inputs import Poscar
        self.assertEqual(len(Poscar.from_str(conventional['poscar']).structure), 8)

    def test_fetch_validation(self):
        for request in (dict(material_id='Si'), dict(material_id='mp-149', cell='weird'),
                        dict(material_id='mp-149', repeat=[0, 1, 1]), dict(material_id='mp-149', repeat=[101, 1, 1])):
            with self.assertRaises(ValueError):
                mp_import.fetch(dict(request, api_key=KEY))
        with patch.object(mp_import, '_open', Opener(dict(data=[], meta={}))):
            with self.assertRaisesRegex(ValueError, 'not found'):
                mp_import.fetch(dict(material_id='mp-999999', api_key=KEY))

    def test_errors_hide_key(self):
        for code, text in ((401, 'rejected the API key'), (429, 'rate limit'), (500, 'HTTP 500')):
            error = urllib.error.HTTPError('https://api.materialsproject.org/', code, 'x', {}, io.BytesIO(b''))
            with patch.object(mp_import, '_open', Opener(error=error)):
                with self.assertRaisesRegex(RuntimeError, text) as raised:
                    mp_import.search(dict(query='Si', api_key=KEY))
            self.assertNotIn(KEY, str(raised.exception))
        with patch.object(mp_import, '_open', Opener(error=urllib.error.URLError('offline'))):
            with self.assertRaisesRegex(RuntimeError, 'Cannot reach'): mp_import.search(dict(query='Si', api_key=KEY))
        with tempfile.TemporaryDirectory() as home, patch.object(Path, 'home', return_value=Path(home)), \
                patch.dict(os.environ, {name: '' for name in mp_key.ENVIRONMENT}):
            with self.assertRaisesRegex(ValueError, 'No Materials Project API key'):
                mp_import.search(dict(query='Si'))

    def test_worker_protocol(self):
        import subprocess, sys
        command = mp_import.worker_command()
        self.assertTrue(command[-1].endswith('mp_import.py'))
        run = subprocess.run([sys.executable, command[-1]], input=json.dumps(dict(action='nope')),
                             capture_output=True, text=True, timeout=60)
        response = json.loads(run.stdout)
        self.assertFalse(response['ok']); self.assertIn('Unknown', response['error'])


if __name__ == '__main__':
    unittest.main()
