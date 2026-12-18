"""V2 (GTK4) phase 2, modelling group batch 2: 体相 (ASE + Materials Project) and 表面.

The science workers are replaced by a stand-in script (no ASE, pymatgen or network
needed); with P4VASP_TEST_REAL_ASE=1 the real ASE workers build bulk and surface
(P4VASP_ASE_PYTHON / P4VASP_SCIENCE_PYTHON must name a Python with ASE).
Checks: requests from the fields, busy state and cancel, results in new tabs,
install hint on a missing dependency, MP search / import / key note, surface
sources (preset, current tab snapshot, file), save folders with replay files.

Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
import json
import os
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 modelling: bulk and surface')
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp import ase_bulk, ase_surface, mp_import, mp_key  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
REAL = os.environ.get('P4VASP_TEST_REAL_ASE') == '1'
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-crystal-'))
CU = 'Cu\n1.0\n0 1.8075 1.8075\n1.8075 0 1.8075\n1.8075 1.8075 0\nCu\n1\nDirect\n0 0 0\n'
SLAB = ('Cu4\n1.0\n2.556 0 0\n1.278 2.2136 0\n0 0 26.26\nCu\n4\nSelective dynamics\nDirect\n'
        '0 0 0.3809 F F F\n0.3333 0.3333 0.4603 F F F\n0.6667 0.6667 0.5397 T T T\n0 0 0.6191 T T T\n')
fake = work/'fake_worker.py'
fake.write_text('''import json, sys
kind = sys.argv[1]
request = json.load(sys.stdin)
def done(result):
    print(json.dumps({"ok": True, "result": result}))
if kind == "bulk":
    if request["name"] == "Xx":
        print(json.dumps({"ok": False, "error": "ASE is unavailable. Run bash install/install-science.sh in the p4vasp checkout."}))
        sys.exit(1)
    done({"poscar": %r, "atoms": 1, "formula": request["name"], "cell": [[0, 1.8075, 1.8075], [1.8075, 0, 1.8075],
          [1.8075, 1.8075, 0]], "volume": 11.81, "ase_version": "test", "request": request})
elif kind == "surface":
    portable = dict(request)
    if portable["source"] == "file":
        portable.update(source="poscar", poscar=open(portable.pop("path")).read())
    done({"poscar": %r, "atoms": 4, "formula": "Cu4", "cell": [[2.556, 0, 0], [1.278, 2.2136, 0], [0, 0, 26.26]],
          "ase_version": "test", "source_label": "Cu fcc111" if request["source"] == "preset" else "Bulk result",
          "request": portable, "geometric_layers": 4, "layer_numbers": [1, 2, 3, 4], "fixed_atoms": 2,
          "placement": request["placement"], "vacuum_bottom": 10.0, "vacuum_top": 10.0, "vacuum_each_side": 10.0,
          "layer_convention": "test"})
else:
    assert request["api_key"] == "testkey123", "key passed to the worker"
    if request["action"] == "search":
        done({"rows": [{"material_id": "mp-30", "formula": "Cu", "spacegroup": "Fm-3m", "spacegroup_number": 225,
                        "crystal_system": "cubic", "energy_above_hull": 0.0, "is_stable": True, "nsites": 1,
                        "theoretical": False, "band_gap": 0.0},
                       {"material_id": "mp-989782", "formula": "Cu", "spacegroup": "P6_3/mmc", "spacegroup_number": 194,
                        "crystal_system": "hexagonal", "energy_above_hull": 0.007, "is_stable": False, "nsites": 2,
                        "theoretical": True, "band_gap": 0.0}], "total": 2, "api_version": "test"})
    else:
        source = {"database": "Materials Project", "material_id": request["material_id"], "formula_pretty": "Cu",
                  "spacegroup": "Fm-3m", "spacegroup_number": 225, "energy_above_hull": 0.0, "database_version": "2025.test",
                  "cell": request["cell"], "repeat": [int(x) for x in request["repeat"]]}
        done({"poscar": %r, "atoms": 1, "formula": "Cu1", "cell": [[0, 1.8075, 1.8075], [1.8075, 0, 1.8075],
              [1.8075, 1.8075, 0]], "volume": 11.81, "source": source,
              "request": {"name": "Cu", "source": "Materials Project", "material_id": request["material_id"]}})
''' % (CU, SLAB, CU))
if not REAL:
    ase_bulk.worker_command = lambda: [sys.executable, str(fake), 'bulk']
    ase_surface.worker_command = lambda: [sys.executable, str(fake), 'surface']
mp_import.worker_command = lambda: [sys.executable, str(fake), 'mp']
mp_key.load = lambda: (os.environ.get('P4VASP_TEST_MP_KEY', 'testkey123'), 'MP_API_KEY')


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def finish(page, seconds=60):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if page.task is None:
            pump(.2)
            return True
    raise AssertionError('worker did not finish: %s' % page.status.get_text())


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 900)
window.select_section('model')
panel = window.model_panel
panel.show('bulk'); pump(.4)
bulk, surface = panel.bulk_page, panel.surface_page

# ---- 体相 · ASE ------------------------------------------------------------------------------
visible = lambda: sorted(k for k, row in bulk.field_rows.items() if row.get_visible())
assert visible() == ['a'] and not bulk.save_button.get_sensitive() and not bulk.open_button.get_sensitive()
bulk.crystal.set_selected(bulk.crystals.index('wurtzite')); pump(.1)
assert visible() == ['a', 'c', 'u']
bulk.crystal.set_selected(bulk.crystals.index('fcc'))
bulk.repeat[0].set_text('0')
assert bulk.build() is None and bulk.status.has_css_class('error')
bulk.repeat[0].set_text('1')
pages = window.tabs.get_n_pages()
task = bulk.build()
assert task is not None and bulk.cancel_button.get_sensitive() and not bulk.build_button.get_sensitive()
finish(bulk)
assert window.tabs.get_n_pages() == pages+1, bulk.status.get_text()
document = window.current_document()
assert document['path'] is None and document['modified'] and document['title'] == 'Cu fcc 体相', document['title']
assert window.current_view().zoom == 1. and window.current_view().default_zoom == 1.  # small cells fit the view
assert len(document['structure']) == 1
assert bulk.save_button.get_sensitive() and 'Cu' in bulk.summary.get_text()
bulk.fields['a'].set_text('3.6'); pump(.1)
assert bulk.result is None and not bulk.save_button.get_sensitive() and '作废' in bulk.summary.get_text()
bulk.fields['a'].set_text('3.615')
bulk.build(); finish(bulk)
dialog = bulk.save(); pump(.2)
assert dialog.name.get_text() == 'Cu_bulk'
dialog.folder.set_text(str(work))
target = dialog.create(); pump(.2)
assert sorted(p.name for p in target.iterdir()) == ['POSCAR', 'rebuild_bulk.py', 'rebuild_bulk.sh']
print('PASS bulk (ASE): fields per crystal, request check, busy / cancel buttons, new tab, settings void the result, '
      'save folder with replay scripts')

if not REAL:
    bulk.name.set_text('Xx')
    bulk.build(); finish(bulk)
    assert bulk.hint_visible() and bulk.status.has_css_class('error')
    bulk.name.set_text('Cu')
    print('PASS bulk: missing ASE shows the install command')

# ---- 体相 · Materials Project ---------------------------------------------------------------
assert '已设置' in bulk.key_note.get_text()
bulk.mp_query.set_text('Cu')
bulk.mp_search(); finish(bulk)
rows = [bulk.mp_list.get_row_at_index(i) for i in range(2)]
assert [r.material_id for r in rows] == ['mp-30', 'mp-989782'] and bulk.mp_selected() == 'mp-30'
assert '稳定' in rows[0].get_subtitle() and '理论' in rows[1].get_subtitle()
assert bulk.mp_import_button.get_sensitive()
bulk.mp_cell.set_selected(2)
bulk.mp_import(); finish(bulk)
document = window.current_document()
assert document['title'] == 'mp-30 Cu1' and bulk.result['source']['cell'] == 'conventional', document['title']
assert 'Materials Project mp-30' in bulk.summary.get_text()
dialog = bulk.save(); pump(.2)
dialog.folder.set_text(str(work))
target = dialog.create(); pump(.2)
saved = json.loads((target/'mp_source.json').read_text())
assert saved['material_id'] == 'mp-30' and 'testkey123' not in (target/'mp_source.json').read_text()
bulk.mp_query.set_text('???')
assert bulk.mp_search() is None and bulk.status.has_css_class('error')
mp_key.load = lambda: ('', '')
bulk.mp_query.set_text('Cu')
assert bulk.mp_search() is None and '没有' in bulk.key_note.get_text()
shot(window, 'v2-model-bulk.png')
print('PASS bulk (Materials Project): search rows, import with the chosen cell, mp_source.json without key, '
      'bad query and missing key refused')

# ---- 表面 ------------------------------------------------------------------------------------
panel.show('surface'); pump(.3)
assert surface.source == 'preset' and surface.preset_row.get_visible()
assert [w.get_text() for w in surface.indices] == ['1', '1', '1'] and not surface.indices[0].get_sensitive()
surface.preset.set_selected(surface.presets.index('hcp0001')); pump(.1)
assert [w.get_text() for w in surface.indices] == ['0', '0', '1'] and surface.c.get_sensitive()
surface.preset.set_selected(0)
surface.bottom_button.set_active(True); pump(.1)
assert surface.vacuum_row.get_title() == '总真空的一半 (Å)'
surface.center_button.set_active(True)
pages = window.tabs.get_n_pages()
surface.build(); finish(surface)
assert window.tabs.get_n_pages() == pages+1, surface.status.get_text()
document = window.current_document()
assert document['title'] == 'Cu fcc111 (111) 表面', document['title']
fixed = surface.result['fixed_atoms']
assert fixed and len(document['data'].get('constrained') or []) == fixed, 'fixed bottom layers kept as F F F'
assert '%d 个原子固定' % fixed in surface.summary.get_text()

# Current tab as the bulk source: the tab's structure goes to the worker as POSCAR text.
window.tabs.set_selected_page(window.tabs.get_nth_page(0)); pump(.2)
title = window.current_document()['title']
surface.source_buttons['poscar'].emit('clicked'); pump(.1)
assert surface.source == 'poscar' and title in surface.source_label.get_text()
assert surface.indices[0].get_sensitive() and not surface.preset_row.get_visible()
assert surface.layers_row.get_title() == 'ASE 等效层数'
surface.indices[2].set_text('0')
assert surface.request()['poscar'].split()[0] and surface.request()['indices'] == [1, 1, 0]
surface.build(); finish(surface)
assert window.current_document()['title'].endswith('(110) 表面'), window.current_document()['title']
dialog = surface.save(); pump(.2)
dialog.folder.set_text(str(work))
target = dialog.create(); pump(.2)
assert sorted(p.name for p in target.iterdir()) == ['POSCAR', 'rebuild_surface.py', 'rebuild_surface.sh', 'surface.json']

bulk_file = work/'CuBulk.vasp'
bulk_file.write_text(CU)
surface.use_file(str(bulk_file)); pump(.1)
assert surface.source == 'file' and str(bulk_file) in surface.source_label.get_text()
surface.build(); finish(surface)
assert surface.result is not None
surface.source_buttons['preset'].emit('clicked'); pump(.1)
assert surface.source == 'preset' and surface.result is None
shot(window, 'v2-model-surface.png')
print('PASS surface: presets fix the Miller indices, placement wording, fixed layers, current-tab snapshot, file, '
      'save folder with surface.json and replay scripts')

assert any(c.label == 'Materials Project 导入' for c in window.search.commands)
print('V2 modelling bulk and surface: OK')
