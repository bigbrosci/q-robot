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
check(page.suggestion_mark is not None and page.suggestion_mark.get_mapped() and '万里云-激发态' in page.suggestion_mark.get_tooltip_text(), 'ⓘ next to the question box')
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

# Who says what: the user's bubble on the right, the AI's on the left; Copy all and Save the conversation.
bubbles = page.transcript.get_children()
check([b.kind for b in bubbles] == ['user', 'tool', 'assistant'], [b.kind for b in bubbles])
check(bubbles[0].get_halign() == Gtk.Align.END and bubbles[2].get_halign() == Gtk.Align.START, 'bubble sides')
check(bubbles[0].get_style_context().has_class('p4v-chat-user') and bubbles[2].get_style_context().has_class('p4v-chat-ai'),
      'bubble colours')
if os.environ.get('P4VASP_TEST_SHOT'):
    from p4vasp.gtk3 import Gdk
    pump(.5)
    top = page.get_toplevel()
    Gdk.pixbuf_get_from_window(top.get_window(), 0, 0, top.get_allocated_width(), top.get_allocated_height()).savev(
        os.environ['P4VASP_TEST_SHOT'].replace('.png', '-bubbles.png'), 'png', [], [])
check(page.copy_button.get_sensitive() and page.save_button.get_sensitive(), 'copy/save off')
copied = page.copy_all()
check('What does my INCAR do?' in copied and 'ENCUT is 400 eV' in copied and copied.index('What does') < copied.index('ENCUT is'), copied)
from p4vasp.gtk3 import Gdk
check(Gtk.Clipboard.get(Gdk.SELECTION_CLIPBOARD).wait_for_text() == copied, 'clipboard')
saved = page.save_conversation()
check(saved is not None and saved.parent == first/'p4vasp_ai'/'chats' and saved.suffix == '.md', saved)
check(saved.read_text(encoding='utf-8') .count('ENCUT is 400 eV') == 1 and str(saved) in page.state.get_text(), page.state.get_text())
again = page.save_conversation()
check(again != saved and again.is_file(), 'second save overwrote the first')
print('PASS bubbles on both sides, Copy all, Save conversation (p4vasp_ai/chats/chat-*.md)')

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
    pump(.5)
    win = frame.root_window
    Gdk.pixbuf_get_from_window(win.get_window(), 0, 0, win.get_allocated_width(), win.get_allocated_height()).savev(
        os.environ.get('P4VASP_TEST_SHOT', '/tmp/p4vasp-ai-card.png'), 'png', [], [])
page.confirm_button.clicked()
pump(4, until=lambda: not page.conversation.busy)
check('ISIF = 2' in (first/'INCAR').read_text() and 'ISIF = 3' in (first/'INCAR.before-ai').read_text(), 'confirmed change')
check(not page.card.get_visible() and kinds()[-4:] == ['note', 'tool', 'note', 'assistant'], 'entries %s' % kinds())
check(page.conversation.entries[-2][1].startswith('Saved in %s: INCAR' % first), page.conversation.entries[-2])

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
page.delete_conversation()
pump(.5)
check('NSW' not in (first/'INCAR').read_text() and worker.assistant is None, 'change applied after deleting the conversation')
check(page.conversation.entries == [] and page.transcript.get_children() == [], 'conversation after deleting not empty')
check(page.chooser.get_model().iter_n_children(None) == 1, 'deleted conversation still listed')
print('PASS deleting a conversation while a change waits ignores it')

# Several conversations: + keeps the earlier one in the list; choosing it shows it again.
script[:] = [text('answer one')]
ask('first topic')
one = page.conversation
page.new_button.clicked()
pump(.3)
check(page.conversation is not one and page.conversation.entries == [], 'new conversation')
script[:] = [text('answer two')]
ask('second topic')
titles = [row[0] for row in page.chooser.get_model()]
check(len(titles) == 2 and 'first topic' in titles[0] and 'second topic' in titles[1], 'titles %s' % titles)
page.chooser.set_active(0)
pump(.3)
check(page.conversation is one and page.transcript.get_children()[-1].get_text() == 'answer one', 'earlier conversation')
print('PASS several conversations, switch between them')

# Files a tool wrote are named under the answer.
script[:] = [calls(('set_incar_tag', {'tag': 'NELM', 'value': '80', 'reason': 'more steps'})), text('Done.')]
ask('More electronic steps')
page.confirm_button.clicked()
pump(4, until=lambda: not page.conversation.busy)
saved_note = [t for k, t in page.conversation.entries if k == 'note' and t.startswith('Saved in')]
check(saved_note and str(first) in saved_note[-1] and 'INCAR, INCAR.before-ai' in saved_note[-1], 'saved note %s' % page.conversation.entries[-4:])
check('Files written in' in seen[-1]['messages'][-1]['content'], 'the model was not told where')
print('PASS written files named under the answer')

# Another sidebar page and back: the page is rebuilt, the conversations stay (and an answer that
# arrives while another page is shown lands in it).
script[:] = [text('late answer')]
release = threading.Event()
slow_post = post


def held(url, payload):
    release.wait(5)
    return slow_post(url, payload)
AssistantPage.provider_factory = staticmethod(lambda settings: OllamaProvider(settings, post=held))
page.conversation.assistant = None  # the next question builds an assistant with the held post
page.entry.set_text('answer later')
page.send_button.clicked()
pump(.3)
current = page.conversation
frame.xml.get_widget('astart p4vasp.applet.ModelsApplet.ModelsApplet').emit('clicked')
pump(1)
check(not page.alive, 'assistant page not closed by another sidebar page')
release.set()
pump(2, until=lambda: not current.busy)
frame.xml.get_widget('astart p4vasp.applet.ChatContextApplet.ChatContextApplet').emit('clicked')
pump(2)
applet = frame.embedded_applet
page = applet.assistant
check(page.conversation is current and current.entries[-1][1] == 'late answer', 'conversation lost: %s' % current.entries[-2:])
check(page.transcript.get_children()[-1].get_text() == 'late answer' and len(page.chooser.get_model()) == 2, 'page shows it')
AssistantPage.provider_factory = staticmethod(lambda settings: OllamaProvider(settings, post=post))
print('PASS conversations kept after another sidebar page')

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
check(len(page.chooser.get_model()) == 1, 'second folder lists its own conversations')
mine = [s for s in systemlist() if str(s.PATH) == str(first)][0]
applet.setSystem(mine)
pump(1)
check(page.conversation.entries[-1][1] == 'first folder answer', 'first folder conversation lost')
print('PASS one conversation per calculation folder')

# Settings: effort, Claude model, server address (a bad address is not saved).
check(page.settings_grid.get_parent() is None, 'settings take room on the page')
dialog = page.open_settings()
pump(.5)
check(dialog.get_visible() and page.settings_grid.get_mapped(), 'settings window not shown')
if os.environ.get('P4VASP_TEST_SHOT'):
    from p4vasp.gtk3 import Gdk
    Gdk.pixbuf_get_from_window(dialog.get_window(), 0, 0, dialog.get_allocated_width(), dialog.get_allocated_height()).savev(
        os.environ['P4VASP_TEST_SHOT'].replace('.png', '-settings.png'), 'png', [], [])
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
# DeepSeek / Qwen: a preset fills address and model; the key goes to an owner-only file, never shown.
for name in ('DEEPSEEK_API_KEY', 'DASHSCOPE_API_KEY'):
    os.environ.pop(name, None)
check([m for m, _ in page.models] == ['claude-haiku-5-5'], 'Claude models %s' % page.models)
check(page.service.get_active_id() == 'deepseek' and 'No key yet' in page.openai_info.get_text(), page.openai_info.get_text())
check(page.openai_key.get_placeholder_text() == 'Paste a new key here, then Apply', page.openai_key.get_placeholder_text())
page.service.set_active_id('qwen')
pump(.2)
saved = ai_settings.load()
check((saved.openai_url, saved.openai_model) == ('https://dashscope.aliyuncs.com/compatible-mode/v1', 'qwen-plus'), 'preset %s' % saved)
check(page.openai_url.get_text() == saved.openai_url, 'address entry not filled')
page.openai_model.set_text('qwen-max')
page.openai_key.set_text('sk-secret-test')
check(page.apply_local(), 'service settings not saved')
check(ai_settings.load().openai_model == 'qwen-max' and page.openai_key.get_text() == '', 'model or key entry')
check(ai_settings.saved_key(saved.openai_url) == 'sk-secret-test', 'key not saved')
check(ai_settings.keys_path().stat().st_mode & 0o777 == 0o600, 'key file not owner-only')
check('sk-secret' not in page.openai_info.get_text() and 'api_keys.json' in page.openai_info.get_text(), page.openai_info.get_text())
# The emptied box says the key is stored (user request 2026-12-16), showing only its last 4 characters.
hint = page.openai_key.get_placeholder_text()
check(hint == '✓ Key saved (…test) — paste a new one to replace it' and 'sk-secret' not in hint, hint)
os.environ['DASHSCOPE_API_KEY'] = 'sk-from-environment'
page.refresh()
check(page.openai_key.get_placeholder_text() == 'Using DASHSCOPE_API_KEY (…ment) — paste a key to save your own', page.openai_key.get_placeholder_text())
del os.environ['DASHSCOPE_API_KEY']
page.refresh()
page.openai_url.set_text('https://my.server/v1')
page.apply_local()
check(page.service.get_active_id() == 'custom', 'custom address not shown as Other')
page.service.set_active_id('deepseek')
pump(.2)
dialog.response(Gtk.ResponseType.CLOSE)
pump(.3)
check(not dialog.get_visible(), 'settings window not closed')
print('PASS settings window: effort, Claude model, DeepSeek/Qwen service and key, local server (bad address refused)')

AssistantPage.provider_factory = None
ask('Are you there?', steps=10)
check(kinds()[-3:] == ['note', 'user', 'error'] and 'Ollama' in page.conversation.entries[-1][1], 'entries %s' % page.conversation.entries[-3:])
page.provider.set_active_id('openai')
pump(.3)
ask('Hello?', steps=10)
check(page.conversation.entries[-1][0] == 'error' and 'DEEPSEEK_API_KEY' in page.conversation.entries[-1][1], 'no-key error %s' % page.conversation.entries[-1:])
check('api.deepseek.com' in page.state.get_text(), page.state.get_text())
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
