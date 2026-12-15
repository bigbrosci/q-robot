"""Settings › General: validation, personal overrides, sphere default use, and the tab (never shown).

Uses a temporary personal store and a synthetic POTCAR library, never ~/.p4vasp or real potentials.
"""
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'test'))
from testPotcar import fake  # noqa: E402

from p4vasp import general_settings  # noqa: E402
from p4vasp.resource_data import ResourceStore, validate  # noqa: E402

for good in (2.0, 0.5, 5, 3.3):
    validate('general', json.dumps(dict(version=1, sphere_size=good)))
for bad in (0.1, 6, True, '2', None):
    try: validate('general', json.dumps(dict(version=1, sphere_size=bad)))
    except ValueError: pass
    else: raise AssertionError('accepted sphere_size %r' % (bad,))

# Cell line width (Settings › General, 1.14.0): 0.5–6 px, default 2 px.
for good in (.5, 2, 6):
    validate('general', json.dumps(dict(version=1, sphere_size=2., cell_line_width=good)))
for bad in (.2, 7, True, '2'):
    try: validate('general', json.dumps(dict(version=1, sphere_size=2., cell_line_width=bad)))
    except ValueError: pass
    else: raise AssertionError('accepted cell_line_width %r' % (bad,))
assert general_settings.cell_line_width({}) == 2. and general_settings.cell_line_width({'cell_line_width': 3.5}) == 3.5

with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    (tmp/'data/resources').mkdir(parents=True)
    for name in ('general.json', 'potcar.json'):
        shutil.copyfile(ROOT/'data/resources'/name, tmp/'data/resources'/name)
    store = ResourceStore(tmp, tmp/'backups', tmp/'profile')
    assert general_settings.load(store)['sphere_size'] == 2.0
    general_settings.save(store, dict(sphere_size=3.0))
    saved = json.loads((tmp/'profile/general.json').read_text())
    assert saved['changes'] == [dict(path=['sphere_size'], value=3.0)], saved
    assert json.loads((tmp/'data/resources/general.json').read_text())['sphere_size'] == 2.0  # shipped file untouched
    reopened = ResourceStore(tmp, tmp/'backups', tmp/'profile')
    assert general_settings.load(reopened)['sphere_size'] == 3.0

    # Structure views opened afterwards use the saved size.
    with patch('p4vasp.resource_data.ResourceStore', return_value=reopened):
        general_settings.load(refresh=True)
        from p4vasp.viewer_style import structure_radius_factor, structure_sphere_size
        assert structure_sphere_size() == 3.0 and structure_radius_factor() == 1.5
        from p4vasp.gtk3 import Gtk
        assert Gtk.init_check()[0]
        from p4vasp.gtk3.structure_view import StructureView
        from p4vasp.gtk3.structure_window import PreviewViewControls
        view = StructureView(None)
        assert view.radius_factor == 1.5
        tools = PreviewViewControls(view).createTools()
        assert tools.sphere_scale.get_value() == 3.0
        assert any(isinstance(w, Gtk.Label) and w.get_text() == '3.0×' for w in tools.sphere_scale.get_parent().get_children())

        # The General tab in a never-shown window.
        from p4vasp.gtk3.general_settings import GeneralSettings
        library = tmp/'potcars/PBE.64'
        for name in ('Cu', 'O', 'H'): fake(library, name)
        window = Gtk.Window()
        page = GeneralSettings(reopened, lambda: window); window.add(page)
        assert page.library.get_text() == '' and page.sphere.get_value() == 3.0
        with patch('p4vasp.potcar.library_root', return_value=tmp/'potcars'):
            page.describe_library()
            assert 'PBE.64' in page.library_info.get_text() and '3 potentials' in page.library_info.get_text()
            page.library.set_text(str(tmp/'nothing-here'))
            assert 'Not usable' in page.library_info.get_text()
            assert page.save() is False and 'Not saved' in page.status.get_text()
            assert not (tmp/'profile/potcar.json').exists()
            page.library.set_text(str(library)); page.sphere.set_value(2.5)
            assert page.save() is True, page.status.get_text()
            assert 'POTCAR library' in page.status.get_text() and '2.5' in page.status.get_text()
            config = json.loads(ResourceStore(tmp, tmp/'backups', tmp/'profile').read('potcar')[0])
            assert config['library'] == str(library.resolve())
            assert general_settings.load(ResourceStore(tmp, tmp/'backups', tmp/'profile'))['sphere_size'] == 2.5
            from p4vasp.potcar import choose_library, settings
            assert choose_library(settings(ResourceStore(tmp, tmp/'backups', tmp/'profile'))) == library.resolve()
            assert page.save() is True and page.status.get_text() == 'No changes to save.'
            page.library.set_text('')  # Auto again
            assert page.save() is True
            assert json.loads(ResourceStore(tmp, tmp/'backups', tmp/'profile').read('potcar')[0])['library'] == ''
        window.destroy()
    general_settings.load(refresh=True)
print('general settings: OK', flush=True)
os._exit(0)
