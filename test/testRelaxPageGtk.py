"""Models › AI pre-relax (from V2, 1.3.0): real run with ASE's EMT test potential.

Needs a display and a Python with ASE named by P4VASP_SCIENCE_PYTHON (or
P4VASP_ASE_PYTHON); without ASE the test checks the page and the missing-environment
hint only.
"""
import os, sys, time, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT/'src')]
folder = Path(tempfile.mkdtemp(prefix='p4v-relax-'))
# two Cu atoms too close along x in a 6 Å box: EMT pushes them apart
(folder/'POSCAR').write_text('Cu2 too close\n1.0\n6 0 0\n0 6 0\n0 0 6\nCu\n2\nCartesian\n0 0 0\n2.0 0 0\n')
os.chdir(folder)
sys.argv = ['p4v.py', str(folder/'POSCAR')]

from p4vasp.gtk3 import Gtk
from p4vasp import scheduler
from p4vasp.applet import getAppletFrame, applets
assert Gtk.init_check()[0], 'no display'
ns = {'__name__': 'relax_test', '__file__': str(ROOT/'p4v.py')}
exec(compile((ROOT/'p4v.py').read_text().split('\nschedule(init())')[0], str(ROOT/'p4v.py'), 'exec'), ns)
ns['schedule'](ns['init']())


def pump(t=1.5, until=None):
    end = time.monotonic()+t
    while time.monotonic() < end:
        for _ in range(40):
            next(scheduler())
            if Gtk.events_pending():
                Gtk.main_iteration()
        if until is not None and until():
            return True
        time.sleep(.01)
    return False


pump(5)
frame = getAppletFrame()
frame.xml.get_widget('astart p4vasp.applet.ModelsApplet.ModelsApplet').emit('clicked')
pump(2)
models = frame.embedded_applet
assert models.notebook.get_tab_label_text(models.notebook.get_nth_page(6)) == 'AI pre-relax'
models.notebook.set_current_page(6)
pump(2)
page = models.relax_page
assert page.source.get_active_text() == 'POSCAR' or page.chosen_system() is not None, page.source.get_active_text()
assert page.frame.get_active_id() == 'shown' and page.model.get_active_id() == 'mace-mp-medium'
assert not page.task_choice.get_visible()
page.model.set_active_id('uma-s-1p1')
assert page.task_choice.get_visible(), 'UMA needs a task'
page.model.set_active_id('emt')
assert not page.save_button.get_sensitive() and not page.open_button.get_sensitive()
page.fmax.set_text('abc')
page.build()
assert 'fmax must be a number' in page.status.get_text(), page.status.get_text()
page.fmax.set_text('0.05')
print('PASS AI pre-relax tab: systems, frame, models (task only for UMA), input check')

from p4vasp.mlip_launcher import find_python
if find_python('emt') is None:
    print('SKIP real EMT run: no Python with ASE (set P4VASP_SCIENCE_PYTHON)')
    os._exit(0)
page.build()
assert page.task is not None and page.cancel_button.get_sensitive() and not page.build_button.get_sensitive()
assert pump(120, until=lambda: page.task is None), 'relaxation did not finish'
assert page.result is not None, page.status.get_text()
result = page.result
assert result['model'] == 'emt' and result['natoms'] == 2 and result['converged'], result
frames = page.viewer.frames
assert len(frames) == len(result['frames']) >= 2 and page.viewer.index == len(frames)-1
assert frames[0][0] == 'Before relaxation' and frames[-1][0].startswith('After relaxation')
import numpy as np
first, last = (np.array(frames[i][1]['positions']) for i in (0, -1))
assert np.linalg.norm(last[1]-last[0]) > np.linalg.norm(first[1]-first[0])+0.1, 'atoms should move apart'
assert 'Converged' in page.summary.get_text() and 'not VASP energies' in page.summary.get_text()
assert page.save_button.get_sensitive()
print('PASS real EMT pre-relax: steps in the viewer, summary, save enabled')

# Save: the folder dialog writes through its writer; take the dialog out of the loop
import p4vasp.gtk3.single_atom as single_atom
target = Path(tempfile.mkdtemp(prefix='p4v-relax-out-'))


class Dialog:
    def __init__(self, parent, symbol, directory=None, **options):
        self.options = options

    def run(self):
        return self.options['writer'](str(target), self.options['folder_name'])


real = single_atom.InputFolderDialog
single_atom.InputFolderDialog = Dialog
try:
    output = page.save()
finally:
    single_atom.InputFolderDialog = real
out = Path(output)
assert out.name == 'Cu2_too_close_mlip', out
assert {p.name for p in out.iterdir()} >= {'POSCAR', 'POSCAR_initial', 'relax_mlip.traj', 'relax_mlip.json'}
assert (out/'POSCAR_initial').read_text().startswith('Cu2 too close')
assert page.open_button.get_sensitive()
before = len(list(applets())) and len(__import__('p4vasp.SystemPM', fromlist=['x']).systemlist())
page.open_saved()
pump(3)
from p4vasp.SystemPM import systemlist
assert len(systemlist()) == before+1, (before, len(systemlist()))
print('PASS save to a new folder (POSCAR, POSCAR_initial, trajectory, record) and open in p4vasp')
page.changed()
assert page.result is None and not Path(result['folder']).exists(), 'scratch folder removed'
os._exit(0)
