"""V2 (GTK4) phase 2, 其他 group batch 3: 重新读取 (F5) and 复制给 AI 的结构摘要.

重新读取: a growing XDATCAR keeps the tab, frame and camera and reports the new
frames; edited structures ask first (cancel keeps the edit); an open
convergence plot follows a longer vasprun.xml (also when the plot tab is
current); an unreadable file keeps the old tab; a new structure has no file.
AI 摘要: 1.x text (format_context) of the shown frame, full POSCAR, INCAR from
vasprun.xml, copy, the button on the AI 助手 page. Under Broadway or Xvfb only
(see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 reload and AI summary')
Adw, Gdk = gtk4.Adw, gtk4.Gdk
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.chat_dialog import ChatContextDialog  # noqa: E402
from p4vasp.gtk4.plot_view import PlotTab  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
ROOT = Path(__file__).resolve().parents[1]
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-reload-')).resolve()
CELL = 'Cu CO\n1.0\n3.615 0 0\n0 3.615 0\n0 0 10.845\nCu C O\n4 1 1\n'
FRAMES = [[(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0), (x, 0, .40+x/5), (x, 0, .44+x/5)]
          for x in (0., .05, .1, .15, .2, .25)]


def xdatcar_text(count):
    return CELL+''.join('Direct configuration=%6d\n' % (n+1)+''.join('%g %g %g\n' % p for p in frame)
                        for n, frame in enumerate(FRAMES[:count]))


xdatcar = work/'md'/'XDATCAR'
xdatcar.parent.mkdir()
xdatcar.write_text(xdatcar_text(4))
poscar = work/'relax'/'POSCAR'
poscar.parent.mkdir()
poscar.write_text(CELL+'Direct\n'+''.join('%g %g %g\n' % p for p in FRAMES[0]))

src = (ROOT/'test'/'testVaspTools.py').read_text()
fixtures = {'__file__': str(ROOT/'test'/'testVaspTools.py')}
exec(src.split("class ")[0].split("def run(")[0], fixtures)
step = fixtures['step']
head = src[src.index("VASPRUN = '''")+len("VASPRUN = '''"):src.index("''' % (step(")]


def vasprun_text(count):
    steps = ''.join(step(0.40-0.004*i, -10.0-0.5*(1-0.5**i),
                         ['0.0 0.0 %g' % (5-i), '0.0 0.0 %g' % (5-i), '0.0 %g %g' % (0.3*0.5**i, 0.4*0.5**i)])
                    for i in range(count))
    return head.replace(' %s\n %s\n', ' '+steps+'\n')


vasprun = work/'calc'/'vasprun.xml'
vasprun.parent.mkdir()
vasprun.write_text(vasprun_text(4))


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def wait(condition, seconds=10.):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if condition():
            return True
    return condition()


def clipboard_text(widget):
    result = []
    widget.get_clipboard().read_text_async(None, lambda c, r: result.append(c.read_text_finish(r)))
    wait(lambda: result, 2.)
    return result[0] if result else None


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 900)
assert app.get_accels_for_action('win.reload') == ['F5']
window.activate_action('win.reload', None); pump(.2)  # no tab: nothing to reread
assert window.loading == 0

# ---- growing XDATCAR -------------------------------------------------------------------------
window.open_paths([str(xdatcar)])
assert wait(lambda: window.loading == 0 and window.current_view() is not None)
view = window.current_view()
document = view.document
assert dict((k, c) for k, _, c in document['frames'])['sequence'] == 4
window.show_frame('sequence', 2); pump(.2)
view.rotation = ((1, 0, 0), (0, 0, -1), (0, 1, 0))
view.zoom = 1.6
view.set_selection([4])
xdatcar.write_text(xdatcar_text(6))
window.activate_action('win.reload', None)
assert wait(lambda: window.loading == 0)
assert window.current_view() is view and view.document is document
assert dict((k, c) for k, _, c in document['frames'])['sequence'] == 6
assert view.frame == ('sequence', 2) and view.rotation == ((1, 0, 0), (0, 0, -1), (0, 1, 0)) and view.zoom == 1.6
assert view.selected_atoms() == [4]
assert '多了 2 帧' in window.status.get_text(), window.status.get_text()
window.show_frame('sequence', 5); pump(.2)
assert abs(view.positions[4][0]-.25*3.615) < 1e-6
print('PASS reload XDATCAR: same tab, frame, camera and selection; new frames readable')

# ---- AI summary of the shown frame ------------------------------------------------------------
window.show_frame('sequence', 2); pump(.2)
window.activate_action('win.ai-summary', None); pump(.4)
dialog = window.ai_summary_dialog
assert isinstance(dialog, ChatContextDialog)
text = dialog.text
assert text.startswith('Please help me with this VASP/p4vasp model.'), text
assert 'Structure source: Trajectory frame 3 (1-based) of md/XDATCAR' in text, text
assert 'Atoms: 6' in text and 'Composition: Cu: 4, C: 1, O: 1' in text and 'POSCAR' not in text
dialog.full.set_active(True)
assert 'POSCAR (all source atoms; no visual replicas):' in dialog.text and '+0.1000000000  +0.0000000000  +0.4200000000' in dialog.text, dialog.text
dialog.with_incar.set_active(True)
assert '没有找到 INCAR' in dialog.status.get_text() or 'INCAR:' in dialog.text
assert dialog.copy() and clipboard_text(window) == dialog.text
shot(window, 'v2_ai_summary.png')
dialog.close(); pump(.3)
print('PASS AI summary: 1.x text of the shown frame, full POSCAR, copy')

# ---- edited structure asks first; broken file keeps the tab ------------------------------------
window.open_paths([str(poscar)])
assert wait(lambda: window.loading == 0 and window.current_view() is not view)
pview = window.current_view()
pdoc = pview.document
pview.set_selection([5])
window.view_edit(pview, 'delete', None); pump(.2)
assert pdoc.get('modified') and len(pdoc['data']['symbols']) == 5
poscar.write_text(CELL.replace('4 1 1', '4 1 1')+'Direct\n'+''.join('%g %g %g\n' % p for p in FRAMES[3]))
window.activate_action('win.reload', None); pump(.3)
alert = window.reload_dialog
assert isinstance(alert, Adw.AlertDialog)
alert.emit('response', 'cancel'); pump(.3)
assert pdoc.get('modified') and len(pdoc['data']['symbols']) == 5
window.reload_document(); pump(.2)
window.reload_dialog.emit('response', 'reload')
assert wait(lambda: window.loading == 0)
assert not pdoc.get('modified') and len(pdoc['data']['symbols']) == 6 and pdoc.get('history') is None
assert window.tabs.get_page(pview).get_title() == 'relax/POSCAR', window.tabs.get_page(pview).get_title()
assert abs(pview.positions[4][0]-.15*3.615) < 1e-6
poscar.write_text('not a structure\n')
before = dict(pdoc)
window.reload_document()
assert wait(lambda: window.loading == 0)
assert dict(pdoc) == before and pview.document is pdoc
print('PASS reload edited POSCAR: asks first, cancel keeps edits, reload drops them; unreadable file keeps the tab')

# ---- open convergence plot follows a longer vasprun.xml ---------------------------------------
window.open_paths([str(vasprun)])
assert wait(lambda: window.loading == 0 and window.current_document() is not None
            and window.current_document()['path'] == str(vasprun))
cdoc = window.current_document()
window.select_section('analysis'); pump(.2)
panel = window.analysis_panel
panel.open_entry('convergence') if hasattr(panel, 'open_entry') else panel.show('convergence')
pump(.2)
page = panel.convergence_page
page.load()
assert wait(lambda: page.data is not None), page.source.get_text()
page.draw_button.emit('clicked'); pump(.3)
tab = window.tabs.get_selected_page().get_child()
assert isinstance(tab, PlotTab) and len(tab.view.plot.series[0].y) == 4
vasprun.write_text(vasprun_text(6))
window.activate_action('win.reload', None)  # plot tab current: rereads its calculation
assert wait(lambda: window.loading == 0 and page.data is not None and len(tab.view.plot.series[0].y) == 6), \
    len(tab.view.plot.series[0].y)
assert window.tabs.get_selected_page().get_child() is tab and window.analysis_document() is cdoc
assert '6 个离子步' in page.summary.get_text()
shot(window, 'v2_reload_plot.png')
print('PASS reload vasprun.xml: open convergence plot redrawn with the new steps')

# ---- a new structure has no file; the AI 助手 page has the summary button ----------------------
from p4vasp.Structure import Structure  # noqa: E402
window.open_structure(Structure(str(work/'md'/'XDATCAR')) if False else pdoc['structure'], 'new.vasp')
window.reload_document(); pump(.2)
assert window.loading == 0
window.select_section('ai'); pump(.2)
assert window.ai_summary_button.get_mapped()
window.ai_summary_button.emit('clicked'); pump(.3)
assert window.ai_summary_dialog.source.startswith('Initial structure of new.vasp')
print('V2 reload and AI summary: PASS')
