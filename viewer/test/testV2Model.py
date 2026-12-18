"""V2 (GTK4) phase 2, modelling group batch 1: 单原子 and 分子.

单原子 (1.x single atom): element by symbol or periodic table, NIST reference,
charge / ISPIN / MAGMOM / NUPDOWN / ZVAL / box, INCAR preview, new tab, input folder.
分子 (1.x gas phase): XYZ library, SMILES worker (a stand-in script here, so RDKit
is not needed), charge / multiplicity / box, new tab, input folder, install hint.
A built structure opens as an unsaved tab (●) that 另存为 turns into a file tab.

Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
import json
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 modelling: single atom and molecule')
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.model_panel import InputFolderDialog  # noqa: E402
from p4vasp import smiles_builder  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-model-'))
library = work/'library'
library.mkdir()
(library/'co.xyz').write_text('2\nname="carbon monoxide" charge=0 multiplicity=1\nC 0 0 0\nO 0 0 1.128\n')
(library/'oh.xyz').write_text('2\nhydroxyl\nO 0 0 0\nH 0 0 0.97\n')  # no charge / multiplicity
(library/'bad.xyz').write_text('3\nbroken\nC 0 0 0\n')
fake = work/'fake_smiles.py'
fake.write_text('''import json, sys
request = json.load(sys.stdin)
if request["smiles"] == "fail":
    json.dump({"error": "No module named 'rdkit'"}, sys.stdout); sys.exit(2)
json.dump({"name": "SMILES O", "smiles": "O", "symbols": ["O", "H", "H"],
           "positions": [[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0]], "charge": 0, "multiplicity": None,
           "forcefield": "MMFF94s", "energy": -1.5, "converged": True, "conformers": 3,
           "converged_conformers": 3, "seed": 1, "rdkit_version": "test", "warning": ""}, sys.stdout)
''')
smiles_builder.worker_command = lambda: [sys.executable, str(fake)]


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def wait(condition, seconds=20):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if condition():
            return True
    return False


def text(buffer):
    return buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(), False)


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 900)
window.select_section('model')
pump(.4)
panel = window.model_panel
atom = panel.atom_page
assert panel.stack.get_visible_child_name() == 'atom' and panel.buttons['atom'].get_active()
assert not atom.open_button.get_sensitive() and not atom.generate_button.get_sensitive()

# ---- 单原子 -------------------------------------------------------------------------------
dialog = atom.periodic_table(); pump(.3)
shot(window, 'v2-model-periodic.png')
dialog.buttons['Fe'].emit('clicked'); pump(.3)
assert atom.symbol == 'Fe' and atom.symbol_entry.get_text() == 'Fe'
incar = text(atom.preview.get_buffer())
assert 'ISPIN = 2' in incar.replace('ISPIN=2', 'ISPIN = 2') or 'ISPIN' in incar, incar
assert atom.use_reference.get_sensitive()
atom.apply_reference()
assert atom.magmom.get_text() == '4', atom.magmom.get_text()  # NIST 5D: 2S = 4
assert 'MAGMOM' in text(atom.preview.get_buffer())
atom.charge.set_text('1'); pump(.1)
assert not atom.use_reference.get_sensitive() and 'NELECT' in atom.status.get_text()
atom.charge.set_text('0')
atom.ispin.set_selected(0); pump(.1)
assert not atom.magmom.get_sensitive() and not atom.constrain.get_sensitive()
atom.ispin.set_selected(1)
atom.constrain.set_active(True); pump(.1)
assert atom.nupdown.get_text() == '4' and atom.nupdown.get_sensitive()
atom.cell[0].set_text('abc'); pump(.1)
assert not atom.generate_button.get_sensitive() and atom.status.has_css_class('error')
atom.cell[0].set_text('12')
assert atom.generate_button.get_sensitive()
atom.symbol_entry.set_text('cu'); pump(.1)
assert atom.symbol == 'Cu' and atom.magmom.get_text() == '' and atom.cell[0].get_text() == '13'
atom.symbol_entry.set_text('Fe'); pump(.1)
assert not atom.constrain.get_active()  # nothing generated for Fe yet: defaults again
atom.constrain.set_active(True); pump(.1)
assert atom.nupdown.get_text() == '4'
scroller = atom.get_first_child()
scroller.get_vadjustment().set_value(scroller.get_vadjustment().get_upper()); pump(.2)
atom.expander.set_expanded(True)
shot(window, 'v2-model-atom.png')
atom.expander.set_expanded(False)

pages = window.tabs.get_n_pages()
view = atom.open_tab(); pump(.3)
assert window.tabs.get_n_pages() == pages+1 and window.current_view() is view
document = view.document
assert document['path'] is None and document['modified'] and len(document['structure']) == 1
assert window.tabs.get_page(view).get_title() == '● Fe 单原子'
cell = document['data']['cell']
assert [round(cell[i][i], 6) for i in range(3)] == [13., 14., 15.], cell
print('PASS single atom: periodic table, reference 2S, charge / ISPIN / NUPDOWN rules, new unsaved tab')

dialog = atom.generate(); pump(.3)
assert isinstance(dialog, InputFolderDialog) and dialog.name.get_text() == 'Fe_single_atom'
dialog.folder.set_text(str(work)); dialog.name.set_text('a/b')
assert dialog.create() is None and dialog.error.get_visible()  # bad folder name keeps the dialog open
dialog.name.set_text('Fe_single_atom')
target = dialog.create(); pump(.3)
assert target == work/'Fe_single_atom' and sorted(p.name for p in target.iterdir()) == ['INCAR', 'KPOINTS', 'POSCAR']
assert 'NUPDOWN' in (target/'INCAR').read_text() and atom.saved['Fe']['nupdown'] == 4 and atom.directory == work
atom.symbol_entry.set_text('Cu'); pump(.1)
atom.symbol_entry.set_text('Fe'); pump(.1)
assert atom.constrain.get_active() and atom.nupdown.get_text() == '4'  # settings of the generated folder
again = atom.generate(); pump(.2)
again.name.set_text('Fe_single_atom')
assert again.create() is None and 'exist' in again.error.get_text().lower()  # never overwrites
again.close(); pump(.2)
print('PASS single atom: input folder (INCAR, KPOINTS, POSCAR), bad name and existing folder refused')

# Saving the new tab gives it a file; closing a new unsaved tab asks first.
window.tabs.set_selected_page(window.tabs.get_page(view)); pump(.1)
assert window.save_to(str(work/'Fe_POSCAR')); pump(.2)
assert document['path'] == str(work/'Fe_POSCAR') and not document['modified']
assert window.tabs.get_page(view).get_title() == documents.title_for(work/'Fe_POSCAR')
view2 = atom.open_tab(); pump(.2)
window.tabs.close_page(window.tabs.get_page(view2)); pump(.3)
assert '新建的结构' in window.close_dialog.get_body()
window.close_dialog.emit('response', 'discard')
window.close_dialog.force_close(); pump(.3)
print('PASS new tab: 另存为 adopts the file, closing an unsaved new structure asks')

# ---- 分子 ---------------------------------------------------------------------------------
from p4vasp.gtk4.model_panel import MoleculePage  # noqa: E402
molecule = MoleculePage(window, library)
panel.stack.remove(panel.molecule_page)
panel.molecule_page = molecule
panel.stack.add_named(molecule, 'molecule')
panel.show('molecule'); pump(.3)
rows = molecule.rows()
assert [r.get_title() for r in rows] == ['bad.xyz', 'carbon monoxide', 'hydroxyl'], [r.get_title() for r in rows]
assert not rows[0].get_sensitive() and '读不了' in rows[0].get_subtitle()
assert '请确认' in rows[2].get_subtitle() and '可用' in rows[1].get_subtitle()
molecule.library.select_row(rows[1]); pump(.1)
assert molecule.molecule.name == 'carbon monoxide'
assert [f.get_text() for f in molecule.cell] == ['13', '14', '15'] and molecule.charge.get_text() == '0'
assert 'NUPDOWN = 0' in text(molecule.preview.get_buffer()).replace('NUPDOWN=0', 'NUPDOWN = 0')
molecule.library.select_row(rows[2]); pump(.1)
assert molecule.charge.get_text() == '' and not molecule.generate_button.get_sensitive()
molecule.charge.set_text('-1'); molecule.multiplicity.set_text('1'); pump(.1)
assert molecule.generate_button.get_sensitive() and 'NELECT' in molecule.status.get_text()
molecule.cell[2].set_text('0.5'); pump(.1)
assert not molecule.open_button.get_sensitive()  # box smaller than the molecule
molecule.cell[2].set_text('15')
view = molecule.open_tab(); pump(.3)
assert view.document['title'] == 'hydroxyl 分子' and len(view.document['structure']) == 2
dialog = molecule.generate(); pump(.2)
assert dialog.name.get_text() == 'oh_gas_phase'
dialog.folder.set_text(str(work))
target = dialog.create(); pump(.2)
assert (target/'POSCAR').is_file() and 'NELECT' in (target/'INCAR').read_text()
print('PASS molecule library: unreadable file listed, charge / multiplicity required, box check, tab, folder')

window.select_section('model'); molecule.smiles_entry.set_text('fail')
molecule.build_smiles()
assert not molecule.build_button.get_sensitive() and molecule.cancel_button.get_sensitive()
assert wait(lambda: molecule.task is None)
assert molecule.install_hint.get_visible() and 'SMILES 生成失败' in molecule.status.get_text()
pages = window.tabs.get_n_pages()
molecule.smiles_entry.set_text('O')
molecule.build_smiles()
assert wait(lambda: molecule.task is None)
pump(.3)
assert not molecule.install_hint.get_visible() and molecule.build_button.get_sensitive()
assert window.tabs.get_n_pages() == pages+1 and window.current_document()['title'] == 'SMILES O 分子'
assert molecule.molecule is molecule.generated and molecule.rows()[-1].molecule is molecule.generated
assert molecule.charge.get_text() == '0' and molecule.multiplicity.get_text() == '1'
assert 'MMFF94s' in molecule.status.get_text()
molecule.refresh(); pump(.1)
assert molecule.molecule is molecule.generated  # refresh keeps the generated molecule selected
window.select_section('model')
shot(window, 'v2-model-molecule.png')
print('PASS SMILES: worker failure shows the install hint; result listed, selected and opened in a tab')

assert any(c.label == '单原子' for c in window.search.commands), 'Ctrl+K entry'
window.search.set_text('分子'); pump(.2)
window.search.run(0); pump(.2)
assert panel.stack.get_visible_child_name() == 'molecule'
print('V2 modelling single atom and molecule: OK')
