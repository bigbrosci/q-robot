"""V2 (GTK4) phase 2, Run: AI 预优化 (p4v relax in the background).

Source tab (current tab by default), model / task / device, fmax / steps /
optimizer / cell / single point checks, busy / elapsed time / cancel, steps as a
trajectory tab (优化前 / 优化后 / 优化步), single point without a tab, missing
model environment shows install-mlip.sh, save folder, scratch folder removed.

The relax script and the trajectory reader are replaced by stand-ins (no ASE /
MACE needed); with P4VASP_TEST_REAL_ASE=1 the real bin/mlip_relax.py runs the ASE
EMT test potential (P4VASP_SCIENCE_PYTHON must name a Python with ASE).
Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
import os
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 modelling: AI pre-relaxation')
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp import mlip_launcher, mlip_task  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
REAL = os.environ.get('P4VASP_TEST_REAL_ASE') == '1'
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-relax-'))
source = work/'cu'/'POSCAR'
source.parent.mkdir()
source.write_text('Cu dimer\n1.0\n10 0 0\n0 10 0\n0 0 10\nCu\n2\nCartesian\n4 5 5\n5.9 5 5\n')
assert mlip_task.thin(5) == [0, 1, 2, 3, 4] and mlip_task.thin(1000, 4) == [0, 333, 666, 999]

relax = work/'fake_relax.py'
relax.write_text('''import json, sys, time
args = sys.argv[1:]
def value(name):
    return args[args.index(name)+1]
model = value("--model")
def emit(**data):
    print(json.dumps(dict(schema="p4vasp-cli/1", command="relax", **data)))
if model == "mace-mp-small":
    emit(ok=False, error="This Python has no mace installation. Run: bash install/install-mlip.sh mace", warnings=[])
    sys.exit(1)
if value("--steps") == "999":
    time.sleep(30)  # cancelled by the test
text = open(args[0]).read()
base = dict(input=args[0], formula="Cu2", natoms=2, fixed_atoms=0, model=model, task=None, backend="fake",
            backend_version="1", device="cpu", ase_version="test", e_initial_eV=-1.0, fmax_initial_eV_per_A=2.0)
if "--single" in args:
    emit(ok=True, result=dict(base, mode="single point", e_eV=-1.0, fmax_eV_per_A=2.0, seconds=0.1), warnings=[])
    sys.exit(0)
lines = text.splitlines()
frames = []
for x in (5.9, 5.5, 5.2, 5.0):
    lines[-1] = "%.3f 5 5" % x
    frames.append("\\n".join(lines) + "\\n")
output = value("-o")
open(output, "w").write(frames[-1])
folder = output.rsplit("/", 1)[0]
open(folder + "/relax_mlip.traj", "w").write(json.dumps(frames))
open(folder + "/relax_mlip.json", "w").write("{}\\n")
emit(ok=True, result=dict(base, mode="relax", output=output, trajectory=folder + "/relax_mlip.traj",
     optimizer=value("--optimizer"), cell_relaxed=False, fmax_target_eV_per_A=float(value("--fmax")), max_steps=500,
     steps=3, converged=True, e_final_eV=-2.0, fmax_final_eV_per_A=0.01, volume_A3=1000.0, seconds=0.2,
     metadata=folder + "/relax_mlip.json"), warnings=["model energies"])
''')
frames_script = work/'fake_frames.py'
frames_script.write_text('''import json, sys
frames = json.load(open(sys.argv[1]))
print(json.dumps(dict(ok=True, frames=frames, steps=list(range(len(frames))))))
''')
if not REAL:
    mlip_task.relax_script = lambda: relax
    mlip_task.FRAMES_SCRIPT = frames_script
    mlip_launcher.find_python = lambda backend: sys.executable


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


def finish(page, seconds=120):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if page.task is None:
            pump(.2)
            return True
    raise AssertionError('worker did not finish: %s' % page.status.get_text())


def model(name):
    global page
    backend = mlip_launcher.backend_of(name)
    panel.show(backend); pump(.2)
    page = panel.pages[backend]
    page.model.set_selected([key for key, _ in page.models].index(name))


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 900)
window.open_paths([str(source)]); wait_loaded(window)
source_view = window.current_view()
panel = window.run_panel
assert 'relax' not in window.model_panel.buttons
model('uff')
assert page.request()[0]['model'] == 'uff'
assert page.cell.get_parent() is None and page.device.get_parent() is None
shot(window, 'v2-run-uff.png')
model('mace-mp-medium')
assert page.chosen_view() is source_view  # the current tab by default
assert not page.save_button.get_sensitive() and not (page.task_choice.get_parent() is not None)

# ---- request checks --------------------------------------------------------------------------
page.fmax.set_text('x')
assert page.build() is None and 'fmax' in page.status.get_text() and page.status.has_css_class('error')
page.fmax.set_text('0.05')
page.cell.set_active(True); page.single.set_active(True)
assert page.build() is None and '单点' in page.status.get_text()
page.cell.set_active(False); page.single.set_active(False)
model('uma-s-1p1'); pump(.1)
assert (page.task_choice.get_parent() is not None)
shot(window, 'v2-run-uma.png')
request = page.request()[0]
assert request['args'][:4] == ['--model', 'uma-s-1p1', '--task', 'oc20'], request
print('PASS relax inputs: current tab, fmax / single + cell checks, UMA needs a task')

# ---- relax -----------------------------------------------------------------------------------
model('emt'); pump(.1)
assert not (page.task_choice.get_parent() is not None)
pages = window.tabs.get_n_pages()
task = page.build()
assert task is not None and page.cancel_button.get_sensitive() and not page.build_button.get_sensitive()
finish(page)
assert window.tabs.get_n_pages() == pages+1, page.status.get_text()
view = window.current_view()
document = view.document
assert document['path'] is None and document['title'] == 'cu/POSCAR 预优化（emt）', document['title']
keys = [key for key, _, _ in document['frames']]
assert keys == ['initial', 'final', 'sequence'] and window.sequence_count(document) >= 2
assert view.frame == ('sequence', 0)
import math  # noqa: E402
window.show_frame('initial'); a = view.data['positions']
window.show_frame('final'); b = view.data['positions']
assert abs(math.dist(a[0], a[1])-1.9) < 1e-3 and abs(math.dist(b[0], b[1])-1.9) > .05, (a, b)  # the dimer moved
assert '已收敛' in page.summary.get_text() and '不是 VASP' in page.summary.get_text()
assert page.save_button.get_sensitive()
scratch = Path(page.result['folder'])
assert scratch.is_dir()
shot(window, 'v2-run-relax.png')
print('PASS relax: busy / cancel buttons, trajectory tab (优化前 / 优化后 / 优化步), dimer moved, summary')

dialog = page.save(); pump(.2)
assert dialog.name.get_text() == 'cu_mlip' and Path(dialog.folder.get_text()) == source.parent
dialog.folder.set_text(str(work))
target = dialog.create(); pump(.2)
assert sorted(p.name for p in target.iterdir()) == ['POSCAR', 'POSCAR_initial', 'relax_mlip.json', 'relax_mlip.traj']
assert (target/'POSCAR').read_text() == page.result['output_text']
print('PASS relax save: POSCAR (relaxed), POSCAR_initial, trajectory and record in a new folder')

# ---- settings void the result; single point; missing environment; cancel --------------------------
page.optimizer.set_selected(2); pump(.1)
assert page.result is None and not scratch.exists() and not page.save_button.get_sensitive()
page.single.set_active(True)
pages = window.tabs.get_n_pages()
window.tabs.set_selected_page(window.tabs.get_page(source_view)); pump(.2)
page.build(); finish(page)
assert window.tabs.get_n_pages() == pages and '单点' in page.summary.get_text(), page.status.get_text()
assert not page.save_button.get_sensitive() and not page.open_button.get_sensitive()
page.single.set_active(False)
model('mace-mp-small')
page.build(); finish(page)
assert page.hint_visible() and page.status.has_css_class('error'), page.status.get_text()
hint = page.hints[page.dependency]
assert hint.command.endswith('install-mlip.sh mace --cpu'), hint.command
print('PASS relax: settings void the result (scratch removed), single point without a tab, missing MACE install command')
if not REAL:
    model('emt')
    page.steps.set_text('999')
    page.build(); pump(.5)
    page.cancel(); finish(page, 20)
    assert '已取消' in page.status.get_text() and page.result is None, page.status.get_text()
    page.steps.set_text('500')
    print('PASS relax: cancel')

assert any(c.label == 'AI 预优化（机器学习力场）' for c in window.search.commands)
next(c for c in window.search.commands if c.label.startswith('UMA ·')).run(); pump(.2)
assert panel.stack.get_visible_child_name() == 'fairchem'
print('V2 Run pre-relaxation: OK')
