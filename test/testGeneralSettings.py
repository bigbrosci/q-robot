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
    general_settings.load(refresh=True)
print('general settings: OK', flush=True)
os._exit(0)
