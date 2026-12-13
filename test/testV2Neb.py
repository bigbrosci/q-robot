"""V2 (GTK4) phase 2, modelling group batch 4: NEB.

End states from an open tab or a file (a calculation folder means its CONTCAR),
images and method, request checks, busy / cancel, the images as a trajectory tab
(initial / final / sequence frames on the 显示 page), settings void the result,
Chinese worker errors, missing ASE, save 00 … NN/POSCAR with or without INCAR
(from beside the end state) and POTCAR.

The ASE worker is replaced by a stand-in script (linear interpolation); with
P4VASP_TEST_REAL_ASE=1 the real worker runs (P4VASP_ASE_PYTHON /
P4VASP_SCIENCE_PYTHON must name a Python with ASE).
Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
import os
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 modelling: NEB')
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.neb_page import chinese, state_file  # noqa: E402
from p4vasp import ase_neb  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
REAL = os.environ.get('P4VASP_TEST_REAL_ASE') == '1'
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-neb-'))
CELL = '1.0\n8 0 0\n0 8 0\n0 0 8\n'
initial_file = work/'is'/'POSCAR'
initial_file.parent.mkdir()
initial_file.write_text('H2 initial\n' + CELL + 'H\n2\nDirect\n0.40 0.5 0.5\n0.50 0.5 0.5\n')
(initial_file.parent/'INCAR').write_text('SYSTEM = H2\nENCUT = 400\nIBRION = 2 ; NSW = 50\n')
final_folder = work/'fs'
final_folder.mkdir()
(final_folder/'POSCAR').write_text('H2 unrelaxed\n' + CELL + 'H\n2\nDirect\n0.40 0.5 0.5\n0.60 0.5 0.5\n')
(final_folder/'CONTCAR').write_text('H2 final\n' + CELL + 'H\n2\nDirect\n0.40 0.5 0.5\n0.70 0.5 0.5\n')
three = work/'three.vasp'
three.write_text('H3\n' + CELL + 'H\n3\nDirect\n0.1 0.5 0.5\n0.3 0.5 0.5\n0.5 0.5 0.5\n')
fake = work/'fake_worker.py'
fake.write_text('''import json, sys, time
request = json.load(sys.stdin)
if request["images"] == 16:
    time.sleep(30)  # cancelled by the test
def parse(text):
    lines = text.splitlines()
    cell = [float(lines[2+i].split()[i]) for i in range(3)]
    n = sum(int(x) for x in lines[6].split())
    k = 7 + (lines[7].strip()[:1] in "Ss")
    cartesian = lines[k].strip()[:1] in "CcKk"
    rows = [[float(x) for x in line.split()[:3]] for line in lines[k+1:k+1+n]]
    if cartesian:
        rows = [[v/c for v, c in zip(row, cell)] for row in rows]
    return lines[:7], rows
head, a = parse(request["initial"])
_, b = parse(request["final"])
if len(a) != len(b):
    print(json.dumps({"ok": False, "error": "End states have %d and %d atoms; they must match." % (len(a), len(b))}))
    sys.exit(1)
if head[5].strip() == "Xx":
    print(json.dumps({"ok": False, "error": "ASE is unavailable. Run bash install/install-science.sh."}))
    sys.exit(1)
n = request["images"]
images = []
for i in range(1, n+1):
    t = i/(n+1)
    rows = [[p+(q-p)*t for p, q in zip(r, s)] for r, s in zip(a, b)]
    images.append("\\n".join(head + ["Direct"] + ["%.6f %.6f %.6f" % tuple(r) for r in rows]) + "\\n")
folders = ["%02d" % i for i in range(n+2)]
idpp = {"converged": True, "steps": 12, "residual": 0.05, "fmax": 0.1} if request["method"] == "idpp" else None
print(json.dumps({"ok": True, "result": {"images": images, "folders": folders, "method": request["method"],
    "idpp": idpp, "atoms": len(a), "formula": "H2", "contacts": [[] for _ in folders], "moved_fixed": [],
    "ase_version": "test", "max_displacement": 1.6, "moving_atoms": 1}}))
''')
if not REAL:
    ase_neb.worker_command = lambda: [sys.executable, str(fake)]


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


def finish(page, seconds=60):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if page.task is None:
            pump(.2)
            return True
    raise AssertionError('worker did not finish: %s' % page.status.get_text())


assert state_file(final_folder) == final_folder/'CONTCAR' and state_file(initial_file) == initial_file
assert chinese('End states have 2 and 3 atoms; they must match.') == '初态和终态分别有 2 和 3 个原子，必须相同。'
assert chinese('Cannot read the final state as POSCAR: bad').startswith('读不了终态')

app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 900)
window.open_paths([str(initial_file)]); wait_loaded(window)
initial_view = window.current_view()
window.select_section('model')
panel = window.model_panel
panel.show('neb'); pump(.4)
neb = panel.neb_page
assert not neb.save_button.get_sensitive() and not neb.open_button.get_sensitive()
assert neb.initial.views == [initial_view] and neb.initial.selected() is None

# ---- request checks --------------------------------------------------------------------------
assert neb.build() is None and '初态' in neb.status.get_text() and neb.status.has_css_class('error')
neb.initial.choice.set_selected(0)
neb.final.choice.set_selected(0)
assert neb.build() is None and '同一个' in neb.status.get_text()
neb.final.use_file(str(final_folder)); pump(.1)
assert neb.final.selected() == str(final_folder) and '文件：' in neb.final.choice.get_selected_item().get_string()
print('PASS NEB inputs: open tabs and files (folder → CONTCAR), missing or identical end states refused')

# ---- interpolate -----------------------------------------------------------------------------
neb.images.set_value(3)
pages = window.tabs.get_n_pages()
task = neb.build()
assert task is not None and neb.cancel_button.get_sensitive() and not neb.build_button.get_sensitive()
finish(neb)
assert window.tabs.get_n_pages() == pages+1, neb.status.get_text()
view = window.current_view()
document = view.document
assert document['path'] is None and document['modified'] and document['title'] == 'NEB H2（3 像）', document['title']
keys = [(key, count) for key, _, count in document['frames']]
assert keys == [('initial', 1), ('final', 1), ('sequence', 5)], keys
assert view.frame == ('sequence', 0) and window.frame_box.get_visible() and window.sequence_count(document) == 5
xs = []
for step in range(5):
    window.show_frame('sequence', step)
    xs.append(view.data['positions'][1][0])
assert all(b > a for a, b in zip(xs, xs[1:])), xs  # the moving atom goes from 4.0 to 5.6 Å
assert abs(xs[0]-4.0) < 1e-3 and abs(xs[-1]-5.6) < 1e-3, xs  # final state = CONTCAR
assert 'IDPP' in neb.summary.get_text() and 'IMAGES = 3' in neb.summary.get_text()
assert neb.save_button.get_sensitive() and neb.open_button.get_sensitive()
shot(window, 'v2-model-neb.png')
print('PASS NEB interpolate: busy / cancel buttons, trajectory tab with initial / final / 5 frames, summary')

# ---- save ------------------------------------------------------------------------------------
neb.write_potcar.set_active(False)
dialog = neb.save(); pump(.2)
assert dialog.name.get_text() == 'neb' and Path(dialog.folder.get_text()) == work  # beside the end states
target = dialog.create(); pump(.2)
assert sorted(p.name for p in target.iterdir()) == ['00', '01', '02', '03', '04', 'INCAR']
assert (target/'04'/'POSCAR').read_text() == (final_folder/'CONTCAR').read_text()  # end state copied as is
incar = (target/'INCAR').read_text()
assert 'IMAGES = 3' in incar and 'ENCUT = 400' in incar, incar  # from the INCAR beside the initial state
assert 'INCAR 来自' in neb.status.get_text() and 'KPOINTS' in neb.status.get_text()
neb.write_incar.set_active(False)
dialog = neb.save(); pump(.2)
assert dialog.create() is None and dialog.error.get_visible()  # never overwrites the first folder
dialog.name.set_text('neb_no_incar')
target = dialog.create(); pump(.2)
assert sorted(p.name for p in target.iterdir()) == ['00', '01', '02', '03', '04']
assert 'IMAGES = 3' in neb.status.get_text() and 'INCAR' in neb.status.get_text()
neb.write_potcar.set_active(True)
dialog = neb.save(); pump(.2)
if dialog is None:  # no POTCAR library on this computer: explained, nothing written
    assert 'POTCAR' in neb.status.get_text() and neb.status.has_css_class('error')
else:
    dialog.close(); pump(.2)
neb.write_potcar.set_active(False)
print('PASS NEB save: 00 … NN/POSCAR beside the end states, INCAR from the end-state folder, without INCAR, POTCAR check')

# ---- settings void the result, errors, cancel --------------------------------------------------
neb.images.set_value(2); pump(.1)
assert neb.result is None and not neb.save_button.get_sensitive() and '作废' in neb.summary.get_text()
neb.final.use_file(str(three)); pump(.1)
neb.build(); finish(neb)
assert neb.status.has_css_class('error') and '2 和 3 个原子' in neb.status.get_text(), neb.status.get_text()
if not REAL:
    neb.final.use_file(str(final_folder))
    neb.images.set_value(16)
    neb.build(); pump(.3)
    neb.cancel(); finish(neb, 20)
    assert '已取消' in neb.status.get_text(), neb.status.get_text()
    neb.images.set_value(3)
    unknown = work/'xx.vasp'
    unknown.write_text('Xx\n' + CELL + 'Xx\n2\nDirect\n0 0 0\n0.5 0.5 0.5\n')
    neb.initial.use_file(str(unknown))
    neb.build(); finish(neb)
    assert neb.hint_visible() and neb.status.has_css_class('error')
    print('PASS NEB: worker errors in Chinese, cancel, missing ASE shows the install command')

# Closing the end-state tab drops it from the choice.
neb.initial.choice.set_selected(0)
assert neb.initial.selected() is initial_view
window.tabs.set_selected_page(window.tabs.get_page(initial_view)); pump(.1)
window.tabs.close_page(window.tabs.get_page(initial_view)); pump(.3)
assert initial_view not in neb.initial.views and neb.initial.selected() is None
assert any(c.label == 'NEB（插值中间像）' for c in window.search.commands)
print('V2 modelling NEB: OK')
