"""V2 (GTK4) phase 2, 输入文件 group: INCAR, POTCAR (batch 1), KPOINTS and 生成计算文件夹 (batch 2).

INCAR: presets with the 1.x exclusive groups, standard sections, custom tags
(errors in Chinese), MAGMOM / DFT+U from the current tab's species, save,
reset, no tab. POTCAR: library, per-species choice (saved default, else the
official recommendation), totals, 设为默认, 写到结构旁 (identical file left
alone, a different one asks), refusal inside the library, save, unsaved tab.
KPOINTS: VASP KSPACING rule, slab, manual mesh, always Gamma-centred. Folder: POSCAR of
the current frame plus the ticked files, no DESCRIPTION, never overwrites.

Settings and the POTCAR library are synthetic (temporary folder), never the
user's. Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]:
screenshot folder.
"""
from pathlib import Path
import shutil
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 input files: INCAR and POTCAR')
from p4vasp import potcar, structure_ops  # noqa: E402
from p4vasp.gtk4 import Adw, GLib, documents, input_panel  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.resource_data import ResourceStore  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
ROOT = Path(__file__).resolve().parents[1]
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-input-')).resolve()
(work/'data/resources').mkdir(parents=True)
shutil.copyfile(ROOT/'data/resources/potcar.json', work/'data/resources/potcar.json')
store = ResourceStore(work, work/'backups', work/'profile')
library = work/'potcars'/'PBE.64'


def fake(name, zval, enmax):
    path = library/name/'POTCAR'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(('SYNTHETIC TEST ONLY\n TITEL = PAW_TEST %s 01Jan2000\n LEXCH = PE\n ZVAL = %g; ENMAX = %g;\n'
                      ' End of Dataset\n' % (name, zval, enmax)).encode())


for item in (('Cu', 11, 295), ('Cu_pv', 17, 369), ('O', 6, 400)):
    fake(*item)
input_panel.resource_store = lambda: store
potcar.library_root = lambda: work/'potcars'
source = work/'cuo'/'POSCAR'
source.parent.mkdir()
source.write_text('Cu2O test\n1.0\n4.27 0 0\n0 4.27 0\n0 0 4.27\nCu O\n2 1\nDirect\n0 0 0\n0.5 0.5 0\n0.25 0.25 0.25\n')


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def wait_loaded(window):
    for _ in range(200):
        pump(.05)
        if window.loading == 0:
            break
    pump(.3)


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 900)
window.open_paths([str(source)]); wait_loaded(window)
view = window.current_view()
window.struct_prepare.emit('clicked'); pump(.4)
panel = window.input_panel
models = panel.models_page
assert models.get_mapped() and 'Cu2O test' in input_panel.text_of(models.preview)
shot(window, 'v2-input-models.png')
panel.show('incar'); pump(.35)
incar = panel.incar_page
text = lambda: input_panel.text_of(incar.preview)  # noqa: E731
assert text().startswith('SYSTEM = Cu2O test'), text()
assert 'Cu2 O1' in incar.source.get_text() and incar.save_button.get_sensitive()

# ---- INCAR -----------------------------------------------------------------------------------
assert [incar.sections[k].get_active() for k in ('d_start', 'd_elec', 'd_ionic', 'd_ismear')] == [False, True, False, True]  # 1.14.2
assert 'ALGO = F' in text() and 'ISMEAR = 0' in text() and 'PREC' not in text(), text()
b = incar.buttons
b['PBE'].set_active(True); b['RPBE'].set_active(True)
assert not b['PBE'].get_active() and b['RPBE'].get_active()  # one functional
b['Opt'].set_active(True); b['Frequency'].set_active(True)
assert not b['Opt'].get_active()
b['NCORE'].set_active(True)
assert not b['Frequency'].get_active()  # Q-robot: Frequency and NCORE exclude each other
b['MAGMOM'].set_active(True); b['DFT+U'].set_active(True)
assert 'MAGMOM = 2*0  1*0' in text() and 'LDAUL = ' in text(), text()
assert '# Cu (2), O (1)' in text()
incar.sections['d_elec'].set_active(True)
assert 'ENCUT = 450' in text()
assert 'ALGO = F' in text() and 'NELM = 100' in text()  # user feedback 2026-12-15
row = incar.sections['d_elec'].get_ancestor(Adw.ActionRow)
assert 'ALGO' in row.get_title() and 'NELM' in row.get_title(), row.get_title()
incar.custom.get_buffer().set_text('ENCUT = 520\nSYSTEM = mine')
assert 'ENCUT = 520' in text() and 'ENCUT = 450' not in text() and text().startswith('SYSTEM = mine')
incar.custom.get_buffer().set_text('ENCUT 520')
assert text() == '' and incar.status.has_css_class('error') and '第 1 行' in incar.status.get_text()
assert not incar.save_button.get_sensitive()
incar.custom.get_buffer().set_text('ENCUT = 520')
assert incar.save_to(str(work/'cuo'/'INCAR'))
assert (work/'cuo'/'INCAR').read_text() == text()
shot(window, 'v2-input-incar.png')
incar.reset()
assert not any(x.get_active() for x in b.values()) and input_panel.text_of(incar.custom) == ''
print('PASS INCAR: exclusive presets, MAGMOM / DFT+U from the tab, sections, custom tags and errors, save, reset')

# ---- POTCAR ----------------------------------------------------------------------------------
panel.show('potcar'); pump(.4)
page = panel.potcar_page
assert page.library() == library and str(library) in page.library_note.get_text()
assert not hasattr(page, 'library_choice')
assert page.species == ['Cu', 'O'] and len(page.combos) == 2
assert page.choices() == {0: 'Cu_pv', 1: 'O'}  # official recommendation
assert 'Cu_pv → O' in page.totals.get_text() and '40 个价电子' in page.totals.get_text(), page.totals.get_text()
page.combos[0].set_selected(page.names[0][0].index('Cu')); pump(.1)
assert 'Cu → O' in page.totals.get_text() and 'ENMAX 400.0' in page.totals.get_text()
assert page.save_defaults()
assert potcar.settings(store)['library'] == ''
assert potcar.settings(store)['preferences'][str(library)]['Cu'] == 'Cu'
page.refresh()
assert page.choices() == {0: 'Cu', 1: 'O'}  # the saved default
assert page.beside_button.get_sensitive()
assert page.write_beside() is True
written = (work/'cuo'/'POTCAR').read_bytes()
assert written == (library/'Cu'/'POTCAR').read_bytes()+(library/'O'/'POTCAR').read_bytes()
assert page.write_beside() is True and '没有改动' in page.status.get_text()
page.combos[0].set_selected(page.names[0][0].index('Cu_pv')); pump(.1)
dialog = page.write_beside()
assert dialog is not None and dialog is not True and (work/'cuo'/'POTCAR').read_bytes() == written  # asks first
dialog.emit('response', 'replace'); pump(.2)
assert (work/'cuo'/'POTCAR').read_bytes().startswith((library/'Cu_pv'/'POTCAR').read_bytes())
dialog.force_close(); pump(.2)
assert not page.save_to(str(library/'POTCAR')) and '赝势库' in page.status.get_text()
(work/'out').mkdir()
assert page.save_to(str(work/'out'/'POTCAR')) and 'Cu_pv → O' in page.report.get_text()
shot(window, 'v2-input-potcar.png')
print('PASS POTCAR: recommendation, choice per species, totals, saved default, write beside (same / replace asks), '
      'refused inside the library, save')

# ---- KPOINTS (new in V2) ------------------------------------------------------------------------
from p4vasp import kpoints_mesh  # noqa: E402
assert kpoints_mesh.mesh_from_spacing([[4.27, 0, 0], [0, 4.27, 0], [0, 0, 4.27]], 0.25) == [6, 6, 6]
assert kpoints_mesh.mesh_from_spacing([[3, 0, 0], [0, 3, 0], [0, 0, 30]], 0.25, slab=True) == [9, 9, 1]
panel.show('kpoints'); pump(.4)
kp = panel.kpoints_page
kt = lambda: input_panel.text_of(kp.preview)  # noqa: E731
assert kt().splitlines()[2:4] == ['Gamma', '  6 6 6'], kt()  # |b| = 2π/4.27 = 1.471, / 0.25 → 6
assert '216 个 k 点' in kp.info.get_text()
kp.spacing.set_text('0.5')
assert '  3 3 3' in kt()
kp.slab.set_active(True)
assert '  3 3 1' in kt()
kp.spacing.set_text('0')
assert kt() == '' and kp.status.has_css_class('error') and not kp.save_button.get_sensitive()
kp.spacing.set_text('0.5')
kp.by_spacing['manual'].set_active(True); pump(.1)
assert [e.get_text() for e in kp.mesh] == ['3', '3', '1'] and kp.mesh_row.get_visible() and not kp.spacing_row.get_visible()
kp.mesh[0].set_text('5'); kp.mesh[2].set_text('4')
assert '  5 3 1' in kt()  # slab keeps N3 = 1
kp.slab.set_active(False)
assert kt().splitlines()[2:5] == ['Gamma', '  5 3 4', '  0 0 0'], kt()  # always Gamma-centred
assert not hasattr(kp, 'gamma') and 'Monkhorst' not in kt()
kp.mesh[1].set_text('x')
assert kp.status.has_css_class('error')
kp.mesh[1].set_text('3')
assert kp.save_to(str(work/'cuo'/'KPOINTS')) and (work/'cuo'/'KPOINTS').read_text() == kt()
shot(window, 'v2-input-kpoints.png')
print('PASS KPOINTS: spacing rule (VASP KSPACING), slab N3 = 1, manual mesh prefilled, always Gamma, errors, save')

# ---- 生成计算文件夹 ------------------------------------------------------------------------------
(work/'runs').mkdir()
dialog = panel.generate(); pump(.2)
assert dialog.name.get_text() == 'cuo_vasp' and Path(dialog.folder.get_text()) == source.parent
dialog.folder.set_text(str(library))
assert dialog.create() is None and dialog.error.get_visible()  # never inside the POTCAR library
dialog.folder.set_text(str(work/'runs'))
target = dialog.create(); pump(.2)
run = window.run_panel
window.activate_action('win.section', GLib.Variant('s', 'run')); pump(.4)
assert run.vasp.folder == target and run.vasp.start.get_sensitive()
shot(window, 'v2-prepared.png')
run.show('uff'); pump(.3)
uff = run.pages['uff']
assert uff.request()[1] == (target/'POSCAR').read_text()
uff.source.set_selected(uff.views.index(view))
run.show('vasp'); pump(.3)
run.vasp.select_folder(source.parent)
window.select_section('input'); pump(.3)
assert sorted(p.name for p in target.iterdir()) == ['INCAR', 'KPOINTS', 'POSCAR', 'POTCAR']
assert (target/'KPOINTS').read_text() == kt() and (target/'POTCAR').read_bytes().startswith(
    (library/'Cu_pv'/'POTCAR').read_bytes())  # the choice made on the POTCAR page
assert (target/'INCAR').read_text().startswith('SYSTEM = Cu2O test')
assert structure_ops.parse_poscar((target/'POSCAR').read_text()).info.atomspertype == [2, 1]
panel.include['POTCAR'].set_active(False); panel.include['INCAR'].set_active(False)
dialog = panel.generate(); pump(.2)
dialog.folder.set_text(str(work/'runs'))
assert dialog.create() is None and dialog.error.get_visible()  # cuo_vasp exists: never overwritten
assert panel.prepared_folder == target
dialog.name.set_text('cuo_k')
target = dialog.create(); pump(.2)
window.select_section('run'); pump(.3)
assert run.vasp.folder == source.parent and run.vasp.use_prepared.get_visible()
run.vasp.use_prepared.emit('clicked')
assert run.vasp.folder == target and not run.vasp.start.get_sensitive()
run.show('uff'); pump(.3)
assert uff.chosen_view() is view
window.select_section('input'); pump(.3)
assert sorted(p.name for p in target.iterdir()) == ['KPOINTS', 'POSCAR'] and 'DESCRIPTION' not in str(list(target.iterdir()))
panel.include['POTCAR'].set_active(True); panel.include['INCAR'].set_active(True)
print('PASS generate folder: POSCAR of the current frame + INCAR / KPOINTS / POTCAR as on the pages, no DESCRIPTION, '
      'never overwrites, refused inside the library')

# Unsaved structure: no folder to write beside; following the current tab.
window.open_structure(structure_ops.parse_poscar('O2\n1.0\n10 0 0\n0 10 0\n0 0 10\nO\n2\nCartesian\n5 5 5\n5 5 6.2\n'),
                      'O2 气相')
window.select_section('model'); pump(.2)
window.model_prepare.emit('clicked'); pump(.4)
assert models.get_mapped() and 'O2' in input_panel.text_of(models.preview)
panel.show('potcar'); pump(.4)
assert page.species == ['O'] and not page.beside_button.get_sensitive() and page.save_button.get_sensitive()
panel.show('models'); pump(.3)
assert 'O2' in input_panel.text_of(models.preview)
models.selector.set_selected(models.views.index(view)); pump(.3)
assert window.current_view() is view
assert panel.contents()['POSCAR'] == input_panel.text_of(models.preview)
panel.show('potcar'); pump(.3)
assert page.species == ['Cu', 'O']
panel.show('incar'); pump(.3)
for index in reversed(range(window.tabs.get_n_pages())):
    child = window.tabs.get_nth_page(index).get_child()
    if getattr(child, 'document', None) is not None:
        window.tabs.get_nth_page(index).get_child().document['modified'] = False
        window.tabs.close_page(window.tabs.get_nth_page(index))
pump(.3)
incar.refresh()
assert '没有打开结构' in incar.source.get_text()
b['DFT+U'].set_active(True)
assert incar.status.has_css_class('error') and 'LDAUL' in incar.status.get_text(), incar.status.get_text()
assert any(c.label == 'POTCAR 生成' for c in window.search.commands)
print('PASS input pages follow the current tab; unsaved tab cannot write beside; no tab explains DFT+U')
print('V2 input files INCAR, POTCAR, KPOINTS and folder: OK')
