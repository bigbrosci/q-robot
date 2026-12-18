"""Synthetic PAW headers only; no licensed potential data in fixtures or output."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from p4vasp.potcar import (settings, choose_library, libraries, potentials, plan,
                           write_potcar, poscar_species, read_potential, save_preferences)
from p4vasp.resource_data import ResourceStore

ROOT = Path(__file__).resolve().parents[1]
POSCAR = 'Test\n1\n5 0 0\n0 5 0\n0 0 5\nCu O Cu\n1 1 1\nDirect\n0 0 0\n.5 .5 .5\n.2 .2 .2\n'


def fake(folder, name, zval=6, functional='PE'):
    path = folder/name/'POTCAR'; path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(('SYNTHETIC TEST ONLY\r\n TITEL = PAW_TEST '+name+' 01Jan2000\r\n'
                      ' LEXCH = '+functional+'\r\n ZVAL = %g; ENMAX = 400.0;\r\n End of Dataset\r\n'%zval).encode())
    return path


class Potcar(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(); self.addCleanup(self.temp.cleanup)
        # potcar resolves library paths; macOS temp dirs sit behind /var -> /private/var.
        self.root = Path(self.temp.name).resolve()
        target = self.root/'data/resources/potcar.json'; target.parent.mkdir(parents=True)
        shutil.copyfile(ROOT/'data/resources/potcar.json', target)
        self.store = ResourceStore(self.root, self.root/'backups', self.root/'profile')
        self.config = settings(self.store); self.library = self.root/'potcars'/'PBE.64'
        for name in ('Cu', 'Cu_pv', 'O', 'H', 'H.5'): fake(self.library, name)

    def test_library_discovery_requires_choice_if_multiple(self):
        self.assertEqual(choose_library(self.config, root=self.root/'potcars'), self.library)
        fake(self.root/'potcars'/'PBE.54', 'O')
        with self.assertRaisesRegex(ValueError, 'Several'): choose_library(self.config, root=self.root/'potcars')
        self.assertEqual(choose_library(self.config, 'PBE.64', self.root/'potcars'), self.library)

    def test_version_directory_and_legacy_saved_preferences(self):
        base = self.root/'database'; new = base/'potpaw_PBE.64'
        fake(new,'Cu');fake(new,'Cu_pv')
        from p4vasp.potcar import preferred
        with patch('p4vasp.potcar.library_root',return_value=base):
            for name in ('potcars','6.4'):
                with self.subTest(old=name):
                    old = base/name
                    self.config['library'] = str(old)
                    self.config['preferences'] = {str(old):{'Cu':'Cu'}}
                    self.assertEqual(choose_library(self.config),new)
                    self.assertEqual(preferred(self.config,new,'Cu'),'Cu')
            self.assertEqual(choose_library(self.config,'potpaw_PBE.64'),new)

    def test_order_duplicates_and_exact_concatenation(self):
        source = self.root/'POSCAR'; source.write_text(POSCAR)
        species = poscar_species(source); self.assertEqual(species, ['Cu','O','Cu'])
        records = plan(species, self.library, self.config)
        self.assertEqual([r['name'] for r in records], ['Cu_pv','O','Cu_pv'])
        out = self.root/'POTCAR'; write_potcar(records, out)
        self.assertEqual(out.read_bytes(), b''.join((self.library/n/'POTCAR').read_bytes() for n in ('Cu_pv','O','Cu_pv')))
        with self.assertRaises(FileExistsError): write_potcar(records, out)
        write_potcar(records[:1], out, overwrite=True)
        self.assertEqual(out.read_bytes(), records[0]['data'])

    def test_missing_default_never_silently_falls_back(self):
        (self.library/'Cu_pv/POTCAR').unlink()
        with self.assertRaisesRegex(ValueError, 'Missing Cu_pv'): plan(['Cu'], self.library, self.config)
        records = plan(['Cu'], self.library, self.config, {0:'Cu'})
        self.assertEqual(records[0]['name'], 'Cu')

    def test_personal_override_survives_default_update_and_restart(self):
        defaults = (self.root/'data/resources/potcar.json').read_bytes()
        save_preferences(self.store, self.library, {'Cu':'Cu'})
        self.assertEqual((self.root/'data/resources/potcar.json').read_bytes(), defaults)
        new = ResourceStore(self.root, self.root/'backups', self.root/'profile')
        self.assertEqual(plan(['Cu'], choose_library(settings(new)), settings(new))[0]['name'], 'Cu')
        changed = json.loads(defaults); changed['recommendation']['standard']['Cu']='Cu_sv'
        (self.root/'data/resources/potcar.json').write_text(json.dumps(changed))
        self.assertEqual(plan(['Cu'], self.library, settings(new))[0]['name'], 'Cu')
        self.assertEqual(plan(['H.5'], self.library, settings(new))[0]['name'], 'H.5')

    def test_metadata_mismatch_mixed_families_and_incomplete_files(self):
        fake(self.library, 'O', functional='CA')
        with self.assertRaisesRegex(ValueError, 'mix'): plan(['Cu','O'], self.library, self.config)
        path = self.library/'O/POTCAR'; path.write_bytes(path.read_bytes().replace(b'PAW_TEST O ', b'PAW_TEST H '))
        with self.assertRaisesRegex(ValueError, 'mismatch'): read_potential(path,'O')
        path.write_text('TITEL = PAW_TEST O\n')
        with self.assertRaisesRegex(ValueError, 'complete'): read_potential(path,'O')

    def test_output_failure_keeps_existing_data_and_no_partial_file(self):
        records = plan(['O'], self.library, self.config); output = self.root/'POTCAR'
        output.write_bytes(b'old')
        with patch('p4vasp.potcar.os.replace', side_effect=OSError('test failure')):
            with self.assertRaises(OSError): write_potcar(records, output, True)
        self.assertEqual(output.read_bytes(), b'old')
        self.assertFalse(list(self.root.glob('.p4vasp-potcar-*')))
        with self.assertRaisesRegex(ValueError, 'source'): write_potcar(records, self.library/'O/POTCAR', True)

    def test_invalid_poscar_and_path_tokens(self):
        source = self.root/'POSCAR'; source.write_text(POSCAR.replace('Cu O Cu\n','3\n'))
        with self.assertRaisesRegex(ValueError, 'no explicit'): poscar_species(source)
        for names in (['../O'], ['Cu/../../O'], ['Xx']):
            with self.assertRaises(ValueError): plan(names,self.library,self.config)

    def test_headless_cli_defaults_and_explicit_species(self):
        (self.root/'POSCAR').write_text(POSCAR)
        save_preferences(self.store, self.library, {'Cu':'Cu'})
        # Subprocess uses its own HOME so no real user profile is modified.
        home = self.root/'home'; profile = home/'.p4vasp/resources'
        profile.mkdir(parents=True); shutil.copyfile(self.store.path('potcar'), profile/'potcar.json')
        env = dict(os.environ, HOME=str(home), P4VASP_HOME=str(self.root), PYTHONPATH=str(ROOT/'lib'), DISPLAY='')
        def run(*args): return subprocess.run([sys.executable,str(ROOT/'p4v.py'),'potcar',*args],cwd=self.root,env=env,capture_output=True,text=True)
        result = run(); self.assertEqual(result.returncode,0,result.stderr)
        self.assertIn('Cu → O → Cu', result.stdout)
        result = run(); self.assertEqual(result.returncode,1)
        result = run('Cu_pv','H.5','--force'); self.assertEqual(result.returncode,0,result.stderr)
        self.assertIn('Cu_pv → H.5',result.stdout)
        result = run('Cu=Cu','--force');self.assertEqual(result.returncode,0,result.stderr)
        self.assertIn('Order: Cu\n',result.stdout)
        result = run('O','--output',str(self.library/'O/POTCAR'),'--force')
        self.assertNotEqual(result.returncode,0)
        result = subprocess.run([sys.executable,str(ROOT/'p4v.py'),'pp','O','--force'],cwd=self.root,env=env,capture_output=True,text=True)
        self.assertEqual(result.returncode,0,result.stderr)
        self.assertIn('Order: O',result.stdout)

    def test_structure_toolbar_plan_uses_source_and_full_initial_counts(self):
        from types import SimpleNamespace
        from p4vasp.potcar import prepare_for_system
        class Geometry:
            def __len__(self): return 3
            info = SimpleNamespace(atomspertype=[1,1,1], getRecord=lambda i:SimpleNamespace(element=['Cu','O','Cu'][i]))
        path=self.root/'source folder'/'POSCAR';path.parent.mkdir();path.write_text(POSCAR)
        system=SimpleNamespace(URL=path.as_uri(), INITIAL_STRUCTURE=Geometry())
        with patch('p4vasp.potcar.library_root',return_value=self.root/'potcars'):
            result=prepare_for_system(system,self.store)
        self.assertEqual(result['output'],path.parent/'POTCAR')
        self.assertEqual(result['electrons'],18)
        self.assertEqual([r['count'] for r in result['records']],[1,1,1])
        self.assertEqual(path.read_text(),POSCAR)
        self.assertFalse(result['output'].exists())

    def test_poscar_text_plan_for_neb_images(self):
        from p4vasp.potcar import prepare_for_poscar_text, poscar_text_species
        self.assertEqual(poscar_text_species(POSCAR), (['Cu', 'O', 'Cu'], [1, 1, 1]))
        with patch('p4vasp.potcar.library_root', return_value=self.root/'potcars'):
            result = prepare_for_poscar_text(POSCAR, self.store)
        self.assertEqual([r['count'] for r in result['records']], [1, 1, 1])
        self.assertEqual(result['electrons'], 18)
        self.assertEqual(result['payload'], b''.join(r['data'] for r in result['records']))
        self.assertEqual(result['payload'], b''.join((self.library/r['name']/'POTCAR').read_bytes() for r in result['records']))
        with self.assertRaisesRegex(ValueError, 'species'):
            prepare_for_poscar_text('VASP4\n1\n5 0 0\n0 5 0\n0 0 5\n1 1\nDirect\n', self.store)

    def test_structure_toolbar_rejects_unsaved_and_remote_sources(self):
        from types import SimpleNamespace
        from p4vasp.potcar import prepare_for_system
        for system in (None,SimpleNamespace(URL=''),SimpleNamespace(URL='https://example.org/POSCAR'),
                       SimpleNamespace(URL=str(self.root/'missing-POSCAR'))):
            with self.assertRaises(ValueError):prepare_for_system(system,self.store)


if __name__ == '__main__': unittest.main()
