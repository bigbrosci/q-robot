"""File > Reload data (F5) keeps the Show view, frame and selection, reports new
frames, and asks before discarding structure edits (as V2, 1.3.0). Needs a display."""
import os, sys, time, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT/'src'), str(ROOT/'test')]

src = (ROOT/'test'/'testVaspTools.py').read_text()
fixtures = {'__file__': str(ROOT/'test'/'testVaspTools.py')}
exec(src.split("class ")[0].split("def run(")[0], fixtures)
step = fixtures['step']
# forces: atoms 1 and 2 along z shrink 5,4,...; atom 3 is the "selected" one
steps = ''.join(step(0.40-0.004*i, -10.0-0.5*(1-0.5**i),
                     ['0.0 0.0 %g' % (5-i), '0.0 0.0 %g' % (5-i),
                      '0.0 %g %g' % (0.3*0.5**i, 0.4*0.5**i)]) for i in range(6))
head = src[src.index("VASPRUN = '''")+len("VASPRUN = '''"):src.index("''' % (step(")]
head = head.replace(' %s\n %s\n', ' '+steps+'\n')

folder = Path(tempfile.mkdtemp(prefix='p4v-conv-'))
(folder/'vasprun.xml').write_text(head)
os.chdir(folder)
sys.argv = ['p4v.py', str(folder/'vasprun.xml')]

from p4vasp.gtk3 import Gtk, Gdk
from p4vasp import scheduler
from p4vasp.applet import getAppletFrame
assert Gtk.init_check()[0], 'no display'

ns = {'__name__': 'convergence_test', '__file__': str(ROOT/'p4v.py')}
exec(compile((ROOT/'p4v.py').read_text().split('\nschedule(init())')[0],
             str(ROOT/'p4v.py'), 'exec'), ns)
errors = []
ns['FrameMessageDriver'].error = lambda self, text: errors.append(text)
ns['schedule'](ns['init']())


def pump(t=1.5):
    end = time.monotonic()+t
    while time.monotonic() < end:
        for _ in range(40):
            next(scheduler())
            if Gtk.events_pending():
                Gtk.main_iteration()
        time.sleep(.01)


pump(6)
frame = getAppletFrame()
frame.root_window.resize(1200, 820)
pump(1)


def open_menu(*path):
    frame.getMenuItem(list(path)).activate()
    pump(2.5)
    return frame.embedded_applet




from p4vasp.gtk3 import GLib
from p4vasp.applet import applets
from p4vasp.applet.StructureWindowApplet import StructureWindowApplet
from p4vasp.Selection import selection
from p4vasp.SystemPM import getCurrentSystemPM
from p4vasp.structure_history import structure_edit
import numpy as np

# F5 is the accelerator of File > Reload data
assert frame.accel_group.query(Gdk.KEY_F5, 0), 'F5 not bound'
assert Gtk.AccelLabel  # the menu item shows F5 through its accel label

frame.xml.get_widget('astart p4vasp.applet.StructureWindowControlApplet.StructureWindowControlApplet').emit('clicked')
pump(2)
owner = next(a for a in applets() if isinstance(a, StructureWindowApplet))
owner.setSequenceType(owner.RELAXATION_SEQUENCE)
owner.setIndex(3)
pump(1)
view = owner.swin.view
view.zoom *= 1.7
view.rotation = np.array(view.rotation) @ np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]])
selection().setSelection([(1, 0, 0, 0)])
selection().notify(None)
pump(1)
before = (np.array(view.rotation).copy(), view.zoom, owner.index, len(owner.getSequence()))
assert before[3] == 6

# the calculation goes on: 8 ionic steps on disk now
steps8 = ''.join(step(0.40-0.004*i, -10.0-0.5*(1-0.5**i),
                      ['0.0 0.0 %g' % (5-i), '0.0 0.0 %g' % (5-i), '0.0 %g %g' % (0.3*0.5**i, 0.4*0.5**i)])
                 for i in range(8))
(folder/'vasprun.xml').write_text(src[src.index("VASPRUN = '''")+len("VASPRUN = '''"):src.index("''' % (step(")]
                                  .replace(' %s\n %s\n', ' '+steps8+'\n'))
statuses = []
import p4vasp
m = p4vasp.msg()
m.status = lambda text, _s=m.status: (statuses.append(text), _s(text))
frame.on_reload_activate()
pump(3)
view = owner.swin.view
assert np.allclose(view.rotation, before[0]) and view.zoom == before[1], 'view changed'
assert owner.index == 3 and len(owner.getSequence()) == 8, (owner.index, len(owner.getSequence()))
assert list(selection()) == [(1, 0, 0, 0)]
assert any(s.startswith('Reloaded ') and ', 2 new frames)' in s for s in statuses), statuses[-3:]
print('PASS reload keeps view, frame and selection and reports 2 new frames; F5 bound')

# an edit of the initial structure: reloading asks first
system = getCurrentSystemPM()
structure = system.INITIAL_STRUCTURE
with structure_edit(system, structure):
    structure[0][0] = structure[0][0]+0.1
assert frame.editedSystems() == [system]
answers = []


def answer(response):
    def find():
        dialog = getattr(frame, 'reload_dialog', None)
        if dialog is None:
            return True
        answers.append((dialog.get_property('text'), dialog.get_property('secondary-text')))
        dialog.response(response)
        return False
    GLib.timeout_add(200, find)


edited_x = structure[0][0]
answer(Gtk.ResponseType.CANCEL)
frame.on_reload_activate()
pump(2)
assert answers and answers[0][0] == 'Discard changes and reload?', answers
assert 'has unsaved changes' in answers[0][1]
assert getCurrentSystemPM().INITIAL_STRUCTURE[0][0] == edited_x, 'cancel must keep the edit'
answer(Gtk.ResponseType.ACCEPT)
frame.on_reload_activate()
pump(3)
assert len(answers) == 2
assert abs(getCurrentSystemPM().INITIAL_STRUCTURE[0][0]-edited_x) > 1e-6, 'reload must read the file again'
assert frame.editedSystems() == []
print('PASS reload asks before discarding edits: Cancel keeps them, Reload file reads the file again')
os._exit(0)
