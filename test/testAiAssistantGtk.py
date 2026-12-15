"""AI chat › AI assistant (from V2, 1.3.0): the page, the pending-change card and the settings.

No network: the page's provider is an OllamaProvider with a scripted post()
(p4vasp.ai is tested on its own in testAIAssistant). HOME is a temporary folder, so
~/.p4vasp/ai_settings.json is the test's own. Checks as testV2Ai: off by default,
the switch and model choice save the settings, a question with a file read, an INCAR
change applied (file changed, backup kept) and one ignored, shutdown while a change
waits, a new conversation, one conversation per calculation folder, the settings,
an unreachable local server and the cloud choice without the anthropic package.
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
frame.root_window.resize(1200, 820)
frame.xml.get_widget('astart p4vasp.applet.ChatContextApplet.ChatContextApplet').emit('clicked')
pump(2)
applet = frame.embedded_applet
check(type(applet).__name__ == 'ChatContextApplet', type(applet).__name__)
check([applet.notebook.get_tab_label_text(applet.notebook.get_nth_page(i)) for i in range(2)] == ['AI assistant', 'Copy summary'], 'tabs')
page = applet.assistant
check(page.get_mapped(), 'assistant tab not shown first')
check(not ai_settings.load().enabled and not page.enabled.get_active(), 'off by default')
check(not page.entry.get_sensitive() and 'Off' in page.state.get_text(), page.state.get_text())
check(str(first) in page.state.get_text(), 'folder in state %r' % page.state.get_text())

page.enabled.set_active(True)
page.provider.set_active_id('ollama')
pump(.3)
saved = ai_settings.load()
check(saved.enabled and saved.provider == 'ollama', 'switch and model choice saved: %s' % saved)
check(page.entry.get_sensitive() and not page.send_button.get_sensitive(), 'empty question cannot be sent')
check('Ollama' in page.state.get_text(), page.state.get_text())


def ask(question, steps=4.0):
    page.entry.set_text(question)
    check(page.send_button.get_sensitive(), 'send off before %r' % question)
    page.send_button.clicked()
    pump(steps, until=lambda: not page.conversation.busy or page.conversation.pending is not None)


def kinds():
    return [kind for kind, _ in page.conversation.entries]


script[:] = [calls(('read_vasp_file', {'name': 'INCAR'})), text('ENCUT is 400 eV and ISIF = 3 relaxes the cell.')]
ask('What does my INCAR do?')
check(kinds() == ['user', 'tool', 'assistant'], 'entries %s' % page.conversation.entries)
check('ENCUT = 400' in seen[1]['messages'][-1]['content'], 'the file content went to the model')
check(len(page.transcript.get_children()) == 3, 'transcript labels')
print('PASS question with a file read')

script[:] = [calls(('set_incar_tag', {'tag': 'isif', 'value': '2', 'reason': 'slab: keep the cell'})), text('ISIF is now 2.')]
ask('Make it a fixed-cell slab')
check(page.conversation.pending is not None and page.card.get_visible(), 'card not shown')
check(not page.entry.get_sensitive(), 'question box must wait for the card')
check('ISIF = 2' in page.card_title.get_text(), page.card_title.get_text())
body = page.card_body.get_text()
check('3' in body and 'slab: keep the cell' in body and 'INCAR.before-ai' in body, body)
check('ISIF = 3' in (first/'INCAR').read_text(), 'INCAR changed before confirming')
if len(sys.argv) > 1 or os.environ.get('P4VASP_TEST_SHOT'):
    from p4vasp.gtk3 import Gdk
    win = frame.root_window
    Gdk.pixbuf_get_from_window(win.get_window(), 0, 0, win.get_allocated_width(), win.get_allocated_height()).savev(
        os.environ.get('P4VASP_TEST_SHOT', '/tmp/p4vasp-ai-card.png'), 'png', [], [])
page.confirm_button.clicked()
pump(4, until=lambda: not page.conversation.busy)
check('ISIF = 2' in (first/'INCAR').read_text() and 'ISIF = 3' in (first/'INCAR.before-ai').read_text(), 'confirmed change')
check(not page.card.get_visible() and kinds()[-3:] == ['note', 'tool', 'assistant'], 'entries %s' % kinds())

script[:] = [calls(('set_incar_tag', {'tag': 'ENCUT', 'value': '', 'reason': 'default'})), text('Kept ENCUT.')]
ask('Remove ENCUT?')
check(page.card.get_visible() and 'ENCUT' in page.card_title.get_text(), page.card_title.get_text())
page.ignore_button.clicked()
pump(4, until=lambda: not page.conversation.busy)
check('ENCUT = 400' in (first/'INCAR').read_text(), 'ignored change applied')
check('declined' in seen[-1]['messages'][-1]['content'], 'the model was not told about the refusal')
print('PASS INCAR change applied (backup kept) and one ignored')

script[:] = [calls(('set_incar_tag', {'tag': 'NSW', 'value': '0', 'reason': 'single point'})), text('ok')]
ask('Single point please')
check(page.conversation.pending is not None, 'second card not shown')
worker = page.conversation
page.new_conversation()
pump(.5)
check('NSW' not in (first/'INCAR').read_text() and worker.assistant is None, 'change applied after a new conversation')
check(page.conversation.entries == [] and page.transcript.get_children() == [], 'new conversation not empty')
print('PASS a new conversation while a change waits ignores it')

# One conversation per folder: switch the current system to the second calculation.
script[:] = [text('first folder answer')]
ask('hello')
opened = frame.openDroppedPaths([str(second/'POSCAR')])
pump(3)
from p4vasp.SystemPM import systemlist
other = [s for s in systemlist() if str(s.PATH) == str(second)]
check(other, 'second system not opened')
applet.setSystem(other[0])
pump(1)
check(page.conversation.folder == str(second) and page.conversation.entries == [], 'second folder conversation')
mine = [s for s in systemlist() if str(s.PATH) == str(first)][0]
applet.setSystem(mine)
pump(1)
check(page.conversation.entries[-1][1] == 'first folder answer', 'first folder conversation lost')
print('PASS one conversation per calculation folder')

# Settings: effort, Claude model, server address (a bad address is not saved).
page.expander.set_expanded(True)
page.effort.set_active_id('high')
page.claude_model.set_active_id('claude-haiku-5-5')
page.url.set_text('http://127.0.0.1:9')
check(page.apply_local(), 'local settings not saved')
saved = ai_settings.load()
check((saved.effort, saved.anthropic_model, saved.ollama_url) == ('high', 'claude-haiku-5-5', 'http://127.0.0.1:9'), 'settings %s' % saved)
check('ant auth login' in page.key_info.get_text() or 'ANTHROPIC_API_KEY' in page.key_info.get_text(), page.key_info.get_text())
page.url.set_text('localhost:11434')
check(not page.apply_local() and ai_settings.load().ollama_url == 'http://127.0.0.1:9', 'bad address saved')
check('Not saved' in page.state.get_text(), page.state.get_text())
print('PASS settings: effort, Claude model, local server (bad address refused)')

AssistantPage.provider_factory = None
ask('Are you there?', steps=10)
check(kinds()[-3:] == ['note', 'user', 'error'] and 'Ollama' in page.conversation.entries[-1][1], 'entries %s' % page.conversation.entries[-3:])
page.provider.set_active_id('anthropic')
pump(.3)
if anthropic_missing():
    check('bash install/install-ai.sh' in page.state.get_text() and not page.entry.get_sensitive(), page.state.get_text())
check('Anthropic' in page.state.get_text() and 'POTCAR' in page.state.get_text(), page.state.get_text())
page.enabled.set_active(False)
pump(.2)
check(not ai_settings.load().enabled and not page.entry.get_sensitive(), 'turned off')
print('PASS unreachable local server, cloud choice without anthropic, off again')
os._exit(0)
