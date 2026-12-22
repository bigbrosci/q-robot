"""V2 AI 助手 (stage 4): the panel, the pending-change card and Settings › AI 助手.

No network: the panel's provider is an OllamaProvider with a scripted post()
(p4vasp.ai is tested on its own in testAIAssistant). HOME is a temporary folder,
so ~/.p4vasp/ai_settings.json is the test's own. Checks: off by default, the
switch and the model choice save the settings, a question with a file read, an
INCAR change confirmed in the card (file changed, backup kept), one ignored (file
unchanged, the model told so), the shutdown answer while a change waits, a new
conversation, one conversation per calculation folder, an unreachable local server,
the cloud choice without the anthropic package, the Settings page, and refusal
fallbacks only for models that have them. Screenshots go to the first argument.
"""
import json
import os
from pathlib import Path
import sys
import tempfile
import threading
from unittest.mock import patch

# Keep the display sockets (Broadway puts its socket in the runtime dir, which
# falls back to ~/.cache) before HOME moves to the test's own folder.
from gi.repository import GLib  # noqa: E402
os.environ.setdefault('XDG_RUNTIME_DIR', GLib.get_user_runtime_dir())
os.environ['HOME'] = tempfile.mkdtemp(prefix='p4v-v2-ai-home-')
from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app  # noqa: E402

gtk4_or_skip('testV2Ai')
from p4vasp.ai import settings as ai_settings  # noqa: E402
from p4vasp.ai.providers import AnthropicProvider, OllamaProvider  # noqa: E402
from p4vasp.gtk4 import Gtk, documents  # noqa: E402
from p4vasp.gtk4.ai_panel import AiPanel, anthropic_missing  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix='p4v-v2-ai-shots-'))
SHOTS.mkdir(parents=True, exist_ok=True)
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
POSCAR = 'Cu\n3.6\n0 .5 .5\n.5 0 .5\n.5 .5 0\nCu\n1\nDirect\n0 0 0\n'


def check(condition, message):
    if not condition:
        print('FAIL:', message, flush=True)
        raise SystemExit(1)


# ---- refusal fallbacks only where the model has them --------------------------------------
def fallback(model):
    return AnthropicProvider(ai_settings.AISettings(anthropic_model=model))._fallback()


check(fallback('claude-opus-5-5') == {'betas': ['server-side-fallback-2026-07-01'], 'fallbacks': 'default'}, 'Opus 5.5 fallbacks')
check(fallback('claude-sonnet-5-5')['fallbacks'] == 'default' and fallback('claude-fable-5-2'), 'Sonnet 5.5 / Fable 5.2 fallbacks')
check(fallback('claude-haiku-5-5') == {}, 'Haiku 5.5 has no server-side fallback')

# ---- two calculation folders ---------------------------------------------------------------
root = Path(tempfile.mkdtemp(prefix='p4v-v2-ai-')).resolve()
first, second = root/'relax', root/'other'
for folder in (first, second):
    folder.mkdir()
    (folder/'POSCAR').write_text(POSCAR)
(first/'INCAR').write_text('ENCUT = 400\nISIF = 3   ! full relaxation\n')

# Scripted local model: each question pops replies until one has no tool calls.
script, seen, lock = [], [], threading.Lock()


def post(url, payload):
    with lock:
        seen.append(json.loads(json.dumps(payload)))
        return {'message': script.pop(0)}


def calls(*items):
    return {'role': 'assistant', 'content': '', 'tool_calls': [{'function': {'name': n, 'arguments': a}} for n, a in items]}


def text(value):
    return {'role': 'assistant', 'content': value}


AiPanel.provider_factory = staticmethod(lambda settings: OllamaProvider(settings, post=post))

app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 820)
pump(.4)
window.open_paths([str(first/'POSCAR'), str(second/'POSCAR')])
for _ in range(200):
    pump(.05)
    if window.loading == 0:
        break


def show_tab(folder):
    for index in range(window.tabs.get_n_pages()):
        document = getattr(window.tabs.get_nth_page(index).get_child(), 'document', None)
        if document and document.get('path') == str(folder/'POSCAR'):
            window.tabs.set_selected_page(window.tabs.get_nth_page(index))
            pump(.4)
            return
    check(False, 'no tab for %s' % folder)


show_tab(first)
panel = window.ai_panel
window.select_section('ai')
pump(.4)
check(panel.get_mapped() and window.ai_summary_button.get_mapped(), 'AI page and summary button shown')
check(panel.summary_button.get_next_sibling() is panel.copy_button
      and panel.copy_button.get_next_sibling() is panel.save_button, 'copy controls beside save')
check(panel.summary_button.get_sensitive() and not panel.copy_button.get_sensitive(), 'empty chat with structure')
icons = Gtk.IconTheme.get_for_display(window.get_display())
check(icons.has_icon(panel.summary_button.get_icon_name()), 'structure copy icon missing')
panel.summary_button.emit('clicked')
pump(.3)
summary = window.ai_summary_dialog
with patch.object(summary, 'get_clipboard') as clipboard:
    summary.copy_button.emit('clicked')
    clipboard.return_value.set.assert_called_once_with(summary.text)
    check('Composition: Cu: 1' in summary.text, summary.text)
summary.close()
pump(.4)
check(panel.enabled_row.get_parent() is panel.provider_row.get_parent(), 'switch and model share a row')
check(not ai_settings.load().enabled and not panel.enabled_row.get_active(), 'off by default')
check(not panel.entry.get_sensitive(), 'question box on while off')
check('关闭' in panel.state.get_text() or 'Off' in panel.state.get_text(), 'state %r' % panel.state.get_text())
check(str(first) in panel.state.get_text(), 'folder in state')

panel.enabled_row.set_active(True)
panel.provider_row.set_selected(2)
pump(.2)
saved = ai_settings.load()
check(saved.enabled and saved.provider == 'ollama', 'switch and model choice saved: %s' % saved)
check(panel.entry.get_sensitive() and not panel.send_button.get_sensitive(), 'empty question cannot be sent')
check('Ollama' in panel.state.get_text(), 'state %r' % panel.state.get_text())


def ask(question, steps=80):
    panel.entry.set_text(question)
    check(panel.send_button.get_sensitive(), 'send off before %r' % question)
    panel.send_button.emit('clicked')
    for _ in range(steps):
        pump(.05)
        if not panel.conversation.busy or panel.conversation.pending is not None:
            break


def kinds():
    return [kind for kind, _ in panel.conversation.entries]


# A question with a file read.
script[:] = [calls(('read_vasp_file', {'name': 'INCAR'})), text('ENCUT is 400 eV and ISIF = 3 relaxes the cell.')]
ask('What does my INCAR do?')
check(kinds() == ['user', 'tool', 'assistant'], 'entries %s' % panel.conversation.entries)
check('ENCUT = 400' in seen[1]['messages'][-1]['content'], 'the file content went to the model')
check('INCAR' in panel.conversation.entries[1][1], 'tool note %r' % panel.conversation.entries[1][1])
check(panel.entry.get_sensitive() and not panel.spinner.get_spinning(), 'panel idle after the reply')

# Who says what (user right, AI left), Copy all and Save conversation (p4vasp_ai/chats/chat-*.md).
bubbles = []
child = panel.transcript.get_first_child()
while child is not None:
    bubbles.append(child)
    child = child.get_next_sibling()
check([b.kind for b in bubbles] == ['user', 'tool', 'assistant'], [b.kind for b in bubbles])
check(bubbles[0].get_halign() == Gtk.Align.END and bubbles[2].get_halign() == Gtk.Align.START
      and bubbles[0].has_css_class('p4v-chat-user') and bubbles[2].has_css_class('p4v-chat-ai'), 'bubble sides and colours')
check(panel.copy_button.get_sensitive() and panel.save_button.get_sensitive(), 'copy/save off')
screenshot(window, SHOTS/'ai_bubbles.png')
with patch.object(panel, 'get_clipboard') as clipboard:
    panel.copy_button.emit('clicked')
    clipboard.return_value.set.assert_called_once()
    copied = clipboard.return_value.set.call_args.args[0]
check('What does my INCAR do?' in copied and 'ENCUT is 400 eV' in copied, copied)
saved = panel.save_conversation()
check(saved is not None and saved.parent == first/'p4vasp_ai'/'chats' and 'ENCUT is 400 eV' in saved.read_text(encoding='utf-8'), saved)
check(str(saved) in panel.last_message, panel.last_message)

# An INCAR change, confirmed.
script[:] = [calls(('set_incar_tag', {'tag': 'isif', 'value': '2', 'reason': 'slab: keep the cell'})), text('ISIF is now 2.')]
ask('Make it a fixed-cell slab')
check(panel.conversation.pending is not None and panel.card.get_visible(), 'card not shown')
check(not panel.entry.get_sensitive(), 'question box must wait for the card')
check('ISIF = 2' in panel.card_title.get_text(), 'card title %r' % panel.card_title.get_text())
body = panel.card_body.get_text()
check('3' in body and 'slab: keep the cell' in body and 'INCAR.before-ai' in body, 'card body %r' % body)
screenshot(window, SHOTS/'ai_card.png')
check('ISIF = 3' in (first/'INCAR').read_text(), 'INCAR changed before confirming')
panel.confirm_button.emit('clicked')
for _ in range(80):
    pump(.05)
    if not panel.conversation.busy:
        break
check('ISIF = 2' in (first/'INCAR').read_text() and 'ISIF = 3' in (first/'INCAR.before-ai').read_text(), 'confirmed change')
check(not panel.card.get_visible() and kinds()[-4:] == ['note', 'tool', 'note', 'assistant'], 'entries %s' % kinds())
from p4vasp.i18n import tr as _tr
check(panel.conversation.entries[-2][1] == _tr('Saved in %s: %s') % (first, 'INCAR, INCAR.before-ai'), panel.conversation.entries[-2])

# An INCAR change, ignored.
script[:] = [calls(('set_incar_tag', {'tag': 'ENCUT', 'value': '', 'reason': 'default'})), text('Kept ENCUT.')]
ask('Remove ENCUT?')
check(panel.card.get_visible() and 'ENCUT' in panel.card_title.get_text(), 'removal card %r' % panel.card_title.get_text())
panel.ignore_button.emit('clicked')
for _ in range(80):
    pump(.05)
    if not panel.conversation.busy:
        break
check('ENCUT = 400' in (first/'INCAR').read_text(), 'ignored change applied')
check('declined' in seen[-1]['messages'][-1]['content'], 'the model was not told about the refusal')

# Shutdown while a change waits: the worker gets "ignored" and the file stays.
script[:] = [calls(('set_incar_tag', {'tag': 'NSW', 'value': '0', 'reason': 'single point'})), text('ok')]
ask('Single point please')
check(panel.conversation.pending is not None, 'second card not shown')
worker_conversation = panel.conversation
panel.shutdown()
pump(.5)
check('NSW' not in (first/'INCAR').read_text(), 'change applied after shutdown')
check(worker_conversation.assistant is None, 'assistant kept after shutdown')

earlier = panel.conversation
panel.new_button.emit('clicked')
pump(.2)
check(panel.conversation.entries == [] and panel.transcript.get_first_child() is None, 'new conversation not empty')
check(panel.chooser.get_model().get_n_items() == 2, 'earlier conversation not kept in the list')
check('What does my INCAR do?' in panel.chooser.get_model().get_string(0), panel.chooser.get_model().get_string(0))
panel.chooser.set_selected(0)
pump(.2)
check(panel.conversation is earlier and panel.transcript.get_first_child() is not None, 'earlier conversation not shown')
panel.delete_button.emit('clicked')
pump(.2)
check(panel.chooser.get_model().get_n_items() == 1 and panel.conversation is not earlier, 'conversation not deleted')

# One conversation per folder.
script[:] = [text('first folder answer')]
ask('hello')
show_tab(second)
check(panel.conversation.folder == str(second) and panel.conversation.entries == [], 'second folder conversation')
show_tab(first)
check(panel.conversation.entries[-1][1] == 'first folder answer', 'first folder conversation lost')

# Window tools: every Ctrl+K function and the window state, from the worker thread.
from p4vasp.i18n import tr
from p4vasp.model_worker import scientific_python
box = {}
worker = threading.Thread(target=lambda: box.update(commands=panel.commands.commands(), state=panel.commands.state()))
worker.start()
for _ in range(100):
    pump(.05)
    if not worker.is_alive():
        break
ids = [c['id'] for c in box.get('commands', [])]
check(len(ids) > 40, 'Ctrl+K functions: %d' % len(ids))
state = box['state']
check(state['current_tab']['folder'] == str(first) and state['atoms'] == 1 and state['sidebar'] == 'ai', state)
sidebar = next(c for c in box['commands'] if c['group'] == tr('Sidebar') and c['label'] == tr('Structure'))
script[:] = [calls(('find_interface_functions', {'query': sidebar['label']})),
             calls(('open_interface_function', {'id': sidebar['id']})), calls(('get_window_state', {})), text('Opened.')]
ask('Open %s' % sidebar['label'])
check(not panel.conversation.busy and panel.conversation.pending is None, 'opening needs no card')
results = [m['content'] for m in seen[-1]['messages'] if m['role'] == 'tool']
check(sidebar['id'] in results[0] and results[1] == 'Opened %s.' % sidebar['id'], results[:2])
check(json.loads(results[2])['sidebar'] == window.panel.get_visible_child_name() != 'ai', results[2])
window.select_section('ai')
pump(.3)
# AI tools batch 3 (1.8.0): a number without a card, then a plot after Run on the card.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import analysis_fixtures
analysis_fixtures.write_vasprun(first/'run')
script[:] = [calls(('band_gap', {'source': 'run'})),
             calls(('export_plot_png', {'plot': 'dos', 'source': 'run', 'output': 'dos.png', 'orbitals': 'd'})),
             text('Gap 1.0 eV; DOS saved.')]
ask('带隙多少？把 DOS 图存下来')
check(panel.conversation.pending is not None and panel.card.get_visible(), 'plot card not shown')
check(panel.card_body.get_text().startswith('p4v analyze plot dos run -o p4vasp_ai/dos.png --orbitals d'), panel.card_body.get_text())
check(any('"gap_eV": 1.0' in m['content'] for m in seen[-1]['messages'] if m['role'] == 'tool'), 'band gap result')
check(not (first/'p4vasp_ai'/'dos.png').exists(), 'plot written before confirming')
pump(.3)
screenshot(window, SHOTS/'ai_plot_card.png')
panel.confirm_button.emit('clicked')
for _ in range(1200):
    pump(.05)
    if not panel.conversation.busy:
        break
check((first/'p4vasp_ai'/'dos.png').is_file(), 'plot not written')
print('PASS band gap without a card, DOS PNG after Run on the card', flush=True)
if scientific_python('ase') is not None:
    script[:] = [calls(('make_supercell', {'input': 'POSCAR', 'nx': 2, 'ny': 2, 'nz': 2, 'output': 'POSCAR_222'})),
                 text('Done.')]
    ask('Make a 2x2x2 supercell')
    check(panel.conversation.pending is not None and panel.card.get_visible(), 'card not shown')
    # 1.18.3: the supercell gets its own folder, p4vasp_ai/<formula>_222/POSCAR
    check(panel.card_body.get_text().startswith('p4v supercell POSCAR 2 2 2 -o p4vasp_ai/') and '_222/POSCAR' in panel.card_body.get_text(), panel.card_body.get_text())
    check(panel.confirm_button.get_label() == tr('Run'), panel.confirm_button.get_label())
    check(not list((first/'p4vasp_ai').glob('*_222')), 'ran before confirming')
    pump(.3)
    screenshot(window, SHOTS/'ai_tool_card.png')
    panel.confirm_button.emit('clicked')
    for _ in range(1200):
        pump(.05)
        if not panel.conversation.busy:
            break
    check(next((first/'p4vasp_ai').glob('*_222/POSCAR'), None) is not None, 'supercell not written')
    check(panel.confirm_button.get_label() == tr('Run') or not panel.card.get_visible(), 'card state')
    # Generate input files: one card with INCAR, KPOINTS and the POTCAR order.
    script[:] = [calls(('analyze_structure', {})),
                 calls(('write_vasp_inputs', {'presets': ['PBE', 'Bulk', 'Opt'], 'directory': 'inputs'})), text('Done.')]
    ask('生成输入文件')
    check(panel.conversation.pending is not None and panel.card.get_visible(), 'inputs card not shown')
    body = panel.card_body.get_text()
    check('--- INCAR ---' in body and 'ISIF = 3' in body and 'POTCAR: Cu' in body, body)
    check(panel.confirm_button.get_mapped(), 'Run button pushed out of the window')
    pump(.3)
    screenshot(window, SHOTS/'ai_inputs_card.png')
    panel.confirm_button.emit('clicked')
    for _ in range(600):
        pump(.05)
        if not panel.conversation.busy:
            break
    check((first/'p4vasp_ai'/'inputs'/'INCAR').is_file() and (first/'p4vasp_ai'/'inputs'/'KPOINTS').is_file(), 'inputs not written')
else:
    print('SKIP p4v supercell (no science Python)', flush=True)

# Settings › AI 助手.
dialog = window.show_settings('ai')
pump(.4)
page = dialog.ai
check(dialog.get_visible_page() is page, 'AI settings page not shown')
page.effort_row.set_selected(2)
models = [m for m, _ in page.models]
page.model_row.set_selected(models.index('claude-haiku-5-5'))
page.url_row.set_text('http://127.0.0.1:9')
page.save()
pump(.2)
saved = ai_settings.load()
check((saved.effort, saved.anthropic_model, saved.ollama_url) == ('high', 'claude-haiku-5-5', 'http://127.0.0.1:9'), 'settings %s' % saved)
check('ant auth login' in page.key_info.get_text() or 'ANTHROPIC_API_KEY' in page.key_info.get_text(), 'key info %r' % page.key_info.get_text())
page.url_row.set_text('localhost:11434')
check(not page.save() and ai_settings.load().ollama_url == 'http://127.0.0.1:9', 'bad address saved')
page.url_row.set_text('http://127.0.0.1:9')
# DeepSeek / Qwen: presets fill address and model; the key goes to an owner-only file, never shown.
for name in ('DEEPSEEK_API_KEY', 'DASHSCOPE_API_KEY'):
    os.environ.pop(name, None)
check(models == ['claude-haiku-5-5'], 'Claude models %s' % models)
services = [k for k, _ in page.services]
check(services[page.service_row.get_selected()] == 'deepseek' and 'DEEPSEEK_API_KEY' in page.openai_info.get_text(), page.openai_info.get_text())
page.service_row.set_selected(services.index('qwen'))
pump(.2)
saved = ai_settings.load()
check((saved.openai_url, saved.openai_model) == ('https://dashscope.aliyuncs.com/compatible-mode/v1', 'qwen-plus'), 'preset %s' % saved)
page.openai_model_row.set_text('qwen-max')
page.openai_key_row.set_text('sk-secret-test')
check(page.save_key(), 'key not saved')
check(ai_settings.load().openai_model == 'qwen-max' and page.openai_key_row.get_text() == '', 'model or key row')
check(ai_settings.saved_key(saved.openai_url) == 'sk-secret-test', 'key file')
check(ai_settings.keys_path().stat().st_mode & 0o777 == 0o600, 'key file not owner-only')
check('sk-secret' not in page.openai_info.get_text() and 'api_keys.json' in page.openai_info.get_text(), page.openai_info.get_text())
title = page.openai_key_row.get_title()   # the emptied row says the key is stored (2026-12-16)
check(title == tr('✓ Key saved (%s) — paste a new one to replace it') % '…test' and 'sk-secret' not in title, title)
screenshot(dialog, SHOTS/'ai_settings.png')
page.service_row.set_selected(services.index('deepseek'))
pump(.2)
dialog.close()
pump(.3)

# Settings changed: the next question starts a new conversation; an unreachable server is an error.
AiPanel.provider_factory = None
ask('Are you there?', steps=200)
check(kinds()[-3:] == ['note', 'user', 'error'] and 'Ollama' in panel.conversation.entries[-1][1], 'entries %s' % panel.conversation.entries[-3:])

# DeepSeek without a key: the error names the environment variable and the key file.
panel.provider_row.set_selected(1)
pump(.2)
check('api.deepseek.com' in panel.state.get_text(), 'state %r' % panel.state.get_text())
ask('Hello?', steps=200)
check(panel.conversation.entries[-1][0] == 'error' and 'DEEPSEEK_API_KEY' in panel.conversation.entries[-1][1], 'no-key error %s' % panel.conversation.entries[-1:])

# The cloud choice without the anthropic package.
panel.provider_row.set_selected(0)
pump(.2)
if anthropic_missing():
    check('bash install/install-ai.sh' in panel.state.get_text() and not panel.entry.get_sensitive(), 'install hint %r' % panel.state.get_text())
check('Anthropic' in panel.state.get_text() and 'POTCAR' in panel.state.get_text(), 'privacy note %r' % panel.state.get_text())
screenshot(window, SHOTS/'ai_window.png')
panel.enabled_row.set_active(False)
pump(.2)
check(not ai_settings.load().enabled and not panel.entry.get_sensitive(), 'switch off')
print('V2 AI assistant: OK', flush=True)
app.quit()
