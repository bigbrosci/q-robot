"""AI assistant tools in the 1.x window (1.4.0): every menu-bar item, the window state and
p4v functions with a Run / Ignore card.

No network: the page's provider is an OllamaProvider with a scripted post(), as in
testAiAssistantGtk.  The command tool really runs p4v supercell, so it needs the science
Python (P4VASP_SCIENCE_PYTHON); without it that part is skipped.  English labels only.
"""
import json, os, sys, time, tempfile, threading
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT/'src')]
from gi.repository import GLib
os.environ.setdefault('XDG_RUNTIME_DIR', GLib.get_user_runtime_dir())
os.environ['HOME'] = tempfile.mkdtemp(prefix='p4v-ai-home-')
POSCAR = 'Cu\n3.6\n0 .5 .5\n.5 0 .5\n.5 .5 0\nCu\n1\nDirect\n0 0 0\n'
root = Path(tempfile.mkdtemp(prefix='p4v-ai-')).resolve()
first, second = root/'relax', root/'other'
for folder in (first, second):
    folder.mkdir()
    (folder/'POSCAR').write_text(POSCAR)
(first/'INCAR').write_text('ENCUT = 400\nISIF = 3   ! full relaxation\n')
os.chdir(root)
sys.argv = ['p4v.py', str(first/'POSCAR')]

from p4vasp.gtk3 import Gtk
from p4vasp import scheduler
from p4vasp.applet import getAppletFrame
assert Gtk.init_check()[0], 'no display'
ns = {'__name__': 'ai_test', '__file__': str(ROOT/'p4v.py')}
exec(compile((ROOT/'p4v.py').read_text().split('\nschedule(init())')[0], str(ROOT/'p4v.py'), 'exec'), ns)
ns['schedule'](ns['init']())
from p4vasp.ai import settings as ai_settings
from p4vasp.ai.providers import OllamaProvider
from p4vasp.gtk3.ai_assistant import AssistantPage, anthropic_missing


def pump(t=1.0, until=None):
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


def check(condition, message):
    if not condition:
        print('FAIL:', message, flush=True)
        os._exit(1)


script, seen, lock = [], [], threading.Lock()


def post(url, payload):
    with lock:
        seen.append(json.loads(json.dumps(payload)))
        return {'message': script.pop(0)}


def calls(*items):
    return {'role': 'assistant', 'content': '', 'tool_calls': [{'function': {'name': n, 'arguments': a}} for n, a in items]}


def text(value):
    return {'role': 'assistant', 'content': value}


AssistantPage.provider_factory = staticmethod(lambda settings: OllamaProvider(settings, post=post))
pump(5)
frame = getAppletFrame()
frame.xml.get_widget('astart p4vasp.applet.ChatContextApplet.ChatContextApplet').emit('clicked')
pump(2)
page = frame.embedded_applet.assistant
from p4vasp.model_worker import scientific_python

# The adapter answers from a worker thread while the main loop runs.
box = {}
worker = threading.Thread(target=lambda: box.update(commands=page.window.commands(), state=page.window.state()))
worker.start()
pump(5, until=lambda: not worker.is_alive())
ids = [c['id'] for c in box.get('commands', [])]
check(len(ids) > 40, 'menu items: %d' % len(ids))
check('Settings › General' in ids and any(i.startswith('Analysis › ') for i in ids), ids[:20])
check(not any('Gtk' in i for i in ids), 'GTK class names leaked: %s' % [i for i in ids if 'Gtk' in i])
state = box['state']
check(state['current_system']['folder'] == str(first) and state['atoms'] == 1, state)
check('Sidebar › Models › surface' in ids and 'Sidebar › Analysis' in ids, [i for i in ids if i.startswith('Sidebar')])
from p4vasp.ai.interface import find
found = [r['id'] for r in find(box['commands'], 'cleave slab')['functions']]
check(found == ['Sidebar › Models › surface'], found)
print('PASS menu items (%d), sidebar pages and Models tabs, window state from a worker thread' % len(ids))

page.enabled.set_active(True)
page.provider.set_active_id('ollama')
pump(.3)


def ask(question, steps=6.0):
    page.entry.set_text(question)
    page.send_button.clicked()
    pump(steps, until=lambda: not page.conversation.busy or page.conversation.pending is not None)


script[:] = [calls(('find_interface_functions', {'query': 'general'})),
             calls(('open_interface_function', {'id': 'Settings › General'})),
             calls(('get_window_state', {})), text('Settings are open.')]
ask('Open the general settings')
check(not page.conversation.busy and page.conversation.pending is None, 'opening needs no card')
results = [m['content'] for m in seen[-1]['messages'] if m['role'] == 'tool']
check(any('Settings › General' in r for r in results[:1]), results[:1])
check(results[1] == 'Opened Settings › General.', results[1])
check('"atoms": 1' in results[2], results[2])
dialog = getattr(frame, '_settings_dialog', None)
check(dialog is not None, 'settings window not opened by the tool')
check(any('Opened Settings › General' in t for _, t in page.conversation.entries), page.conversation.entries)
print('PASS find, open (Settings › General) and state through the model, no card')
dialog.hide()
pump(.5)

# Batch 3 (1.8.0): a number from the files without a card, then a plot after Run on the card.
sys.path.insert(0, str(ROOT/'test'))
import analysis_fixtures
analysis_fixtures.write_vasprun(first/'run')
script[:] = [calls(('band_gap', {'source': 'run'})),
             calls(('export_plot_png', {'plot': 'bands', 'source': 'run', 'output': 'bands.png'})),
             text('Indirect gap 1.0 eV; plot saved as bands.png.')]
ask('What is the band gap? Save the band structure plot.', 20)
check(page.conversation.pending is not None and page.card.get_visible(), 'plot card not shown %s' % page.conversation.entries[-3:])
check(page.card_body.get_text().startswith('p4v analyze plot bands run -o p4vasp_ai/bands.png'), page.card_body.get_text())
check(any('"gap_eV": 1.0' in m['content'] for m in seen[-1]['messages'] if m['role'] == 'tool'), 'band gap result')
check(not (first/'p4vasp_ai'/'bands.png').exists(), 'plot written before confirming')
if os.environ.get('P4VASP_TEST_SHOT'):
    pump(.5)
    from p4vasp.gtk3 import Gdk
    win = frame.root_window
    Gdk.pixbuf_get_from_window(win.get_window(), 0, 0, win.get_allocated_width(), win.get_allocated_height()).savev(
        os.environ['P4VASP_TEST_SHOT'].replace('.png', '-plot.png'), 'png', [], [])
page.confirm_button.clicked()
pump(60, until=lambda: not page.conversation.busy)
check((first/'p4vasp_ai'/'bands.png').is_file(), 'plot not written')
check(page.conversation.entries[-1][1] == 'Indirect gap 1.0 eV; plot saved as bands.png.', page.conversation.entries[-1])
print('PASS band gap without a card, band-structure PNG after Run on the card')

if scientific_python('ase') is None:
    print('SKIP p4v supercell (no science Python)')
    os._exit(0)
script[:] = [calls(('make_supercell', {'input': 'POSCAR', 'nx': 2, 'ny': 2, 'nz': 2, 'output': 'POSCAR_222'})),
             text('Done: POSCAR_222.')]
ask('Make a 2x2x2 supercell')
check(page.conversation.pending is not None and page.card.get_visible(), 'card not shown %s %s' % (page.conversation.busy, page.conversation.entries[-3:]))
# 1.18.3: the supercell gets its own folder, p4vasp_ai/<formula>_222/POSCAR
check(page.card_body.get_text().startswith('p4v supercell POSCAR 2 2 2 -o p4vasp_ai/') and '_222/POSCAR' in page.card_body.get_text(), page.card_body.get_text())
check(page.confirm_button.get_label() == 'Run', page.confirm_button.get_label())
check(not list((first/'p4vasp_ai').glob('*_222')), 'ran before confirming')
if os.environ.get('P4VASP_TEST_SHOT'):
    pump(.5)
    from p4vasp.gtk3 import Gdk
    win = frame.root_window
    Gdk.pixbuf_get_from_window(win.get_window(), 0, 0, win.get_allocated_width(), win.get_allocated_height()).savev(
        os.environ['P4VASP_TEST_SHOT'], 'png', [], [])
page.confirm_button.clicked()
pump(60, until=lambda: not page.conversation.busy)
cell = next((first/'p4vasp_ai').glob('*_222/POSCAR'), None)
check(cell is not None and cell.is_file(), 'supercell not written')
check('8' in cell.read_text().splitlines()[6], cell.read_text())
result = [m['content'] for m in seen[-1]['messages'] if m['role'] == 'tool'][-1]
check('"ok": true' in result, result)
check(any(k == 'note' and 'You applied: p4v supercell' in t for k, t in page.conversation.entries), page.conversation.entries)
print('PASS p4v supercell after Run on the card')

# Generate input files: one card shows INCAR, KPOINTS and the POTCAR order before writing.
script[:] = [calls(('analyze_structure', {})),
             calls(('write_vasp_inputs', {'presets': ['PBE', 'Bulk', 'Opt'], 'kpoints': [12, 12, 12],
                                          'directory': 'inputs'})), text('Inputs written to inputs/.')]
ask('Generate the input files')
check(page.conversation.pending is not None and page.card.get_visible(), 'inputs card not shown')
body = page.card_body.get_text()
check('--- INCAR ---' in body and 'ISIF = 3' in body and '12 12 12' in body and 'POTCAR: Cu' in body, body)
check(any('"kind": "bulk"' in m['content'] for m in seen[-1]['messages'] if m['role'] == 'tool'), 'analysis result')
if os.environ.get('P4VASP_TEST_SHOT'):
    pump(.5)
    win = frame.root_window
    Gdk.pixbuf_get_from_window(win.get_window(), 0, 0, win.get_allocated_width(), win.get_allocated_height()).savev(
        os.environ['P4VASP_TEST_SHOT'].replace('.png', '-inputs.png'), 'png', [], [])
page.confirm_button.clicked()
pump(60, until=lambda: not page.conversation.busy)
check((first/'p4vasp_ai'/'inputs'/'INCAR').is_file() and (first/'p4vasp_ai'/'inputs'/'KPOINTS').is_file() and (first/'p4vasp_ai'/'inputs'/'POSCAR').is_file(),
      'inputs not written')
print('PASS generate input files after Run on the card')
script[:] = [calls(('open_interface_function', {'id': 'Sidebar › Models › surface'})), text('Surface page open.')]
ask('Open the surface page')
pump(2, until=lambda: getattr(__import__('p4vasp.gtk3.ai_window', fromlist=['x']).models_applet(), 'surface_page', None) is not None)
from p4vasp.gtk3.ai_window import models_applet
models = models_applet()
check(models is not None and models.notebook.get_current_page() == 3 and getattr(models, 'surface_page', None) is not None,
      'Models › surface not shown')
print('PASS sidebar Models › surface opened through the model')
os._exit(0)
