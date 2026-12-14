"""V2 (GTK4) phase 2, 其他 group batch 2: 帮助与快捷键, 资源, 关于 with acknowledgments.

帮助: F1 and the main menu open one window; every V2 accelerator is listed,
every 1.x command-line tool and script is real, the copy buttons copy. 资源:
database cards from websites.json, tool and link cards equal to 1.x, a click
opens the page (browser call replaced) and copies the URL; the list editor
refuses bad JSON, saves with a backup, refreshes the cards and asks before
dropping edits (on a temporary copy, never the program file). 关于: credits and
the 1.x acknowledgment table. Under Broadway or Xvfb only (see gtk4_harness.py).
Optional argv[1]: screenshot folder.
"""
import ast
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 help and resources')
Adw, Gtk, Gdk = gtk4.Adw, gtk4.Gtk, gtk4.Gdk
from p4vasp.gtk4 import app as app_module, community, documents, help_dialog  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.resource_data import ResourceStore  # noqa: E402
from p4vasp.vasp_tools_launcher import COMMANDS  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
ROOT = Path(__file__).resolve().parents[1]
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
opened = []
help_dialog.open_uri = lambda window, url: opened.append(url)


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


BROADWAY = 'Broadway' in type(Gdk.Display.get_default()).__name__


def wait_closed(dialog, done):
    """Wait for 'closed'. Broadway without a connected browser never runs the frame clock, so
    an AdwDialog there stays on screen and never reports it: send the signal for the test."""
    for _ in range(40):
        pump(.05)
        if done():
            return
    if BROADWAY:
        dialog.emit('closed')
        pump(.1)


def clipboard_text(widget):
    result = []
    clipboard = widget.get_clipboard()
    clipboard.read_text_async(None, lambda c, r: result.append(c.read_text_finish(r)))
    for _ in range(100):
        pump(.02)
        if result:
            break
    return result[0] if result else None


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 900)

# ---- 帮助与快捷键 ------------------------------------------------------------------------------
assert app.get_accels_for_action('win.help') == ['F1']
window.activate_action('win.help', None); pump(.5)
help_window = window.help_dialog
assert isinstance(help_window, help_dialog.HelpDialog)
assert window.show_help() is help_window  # one window
sections = {title: rows for title, _, rows in help_dialog.SECTIONS}
def normal(label):
    return tuple(sorted(label.strip().replace('Comma', ',').split('+')))


keys = {normal(part) for k, _ in sections['全局快捷键'] for part in k.split(' / ')}
for action, accels in app_module.ACCELS.items():
    ok, key, mods = Gtk.accelerator_parse(accels[0])
    label = Gtk.accelerator_get_label(key, mods)
    assert normal(label) in keys, (action, label, keys)
tools = [c.split()[1] for c, _ in sections['命令行工具（不开窗口，同 1.x）'] if c.startswith('p4v ')]
known = set(COMMANDS) | {'tools', 'pp', 'relax', 'bulk', 'DOSCAR', 'POSCAR'}
assert set(tools) <= known and set(COMMANDS) <= set(tools), (set(tools) - known, set(COMMANDS) - set(tools))
for script, _ in sections['p4vasp 文件夹里的脚本']:
    assert (ROOT/script).is_file(), script
source = (ROOT/'lib/p4vasp/gtk3/help_page.py').read_text(encoding='utf-8')
for command, _ in sections['命令行工具（不开窗口，同 1.x）']:
    assert repr(command) in source or '"%s"' % command in source, command  # same tools as the 1.x Help page
for command in ('p4v.py --v2', 'p4v.py --v2 --check'):
    assert command in help_window.copy_buttons
help_window.copy_buttons['p4v energy'].emit('clicked')
assert clipboard_text(window) == 'p4v energy'
shot(window, 'v2_help.png')
help_window.close()
wait_closed(help_window, lambda: window.help_dialog is None)
assert window.help_dialog is None
print('PASS help: F1, one window, every accelerator listed, tools and scripts real, copy')

# ---- 资源 -------------------------------------------------------------------------------------
window.activate_action('win.resources', None); pump(.5)
resources = window.resources_dialog
sites = json.loads((ROOT/'data/resources/websites.json').read_text(encoding='utf-8'))
assert all(('databases', site['name']) in resources.cards for site in sites)
applet = ast.parse((ROOT/'lib/p4vasp/applet/ResourceHubApplet.py').read_text(encoding='utf-8'))
constants = {node.targets[0].id: ast.literal_eval(node.value) for node in applet.body
             if isinstance(node, ast.Assign) and getattr(node.targets[0], 'id', '') in ('USEFUL_TOOLS', 'USEFUL_LINKS')}
assert [tuple(x) for x in constants['USEFUL_TOOLS']] == help_dialog.USEFUL_TOOLS
assert [tuple(x) for x in constants['USEFUL_LINKS']] == help_dialog.USEFUL_LINKS
assert len(resources.cards) == len(sites)+len(help_dialog.USEFUL_TOOLS)+len(help_dialog.USEFUL_LINKS)
resources.cards['databases', 'Materials Project'].emit('clicked')
assert opened == ['https://materialsproject.org/'] and resources.url.get_text() == opened[0]
assert clipboard_text(window) == opened[0] and '已用浏览器打开' in resources.status.get_text()
shot(window, 'v2_resources.png')
resources.stack.set_visible_child_name('links'); pump(.2)
resources.cards['links', 'VASPwiki'].emit('clicked')
assert opened[-1] == 'https://vasp.at/wiki/Main_page'
resources.close(); pump(.4)
print('PASS resources: database, tool and link cards (equal to 1.x), open in browser and copy URL')

work = Path(tempfile.mkdtemp(prefix='p4v-v2-resources-')).resolve()
(work/'data/resources').mkdir(parents=True)
shutil.copyfile(ROOT/'data/resources/websites.json', work/'data/resources/websites.json')
store = ResourceStore(work, work/'backups', work/'profile')
resources = help_dialog.ResourcesDialog(window, store)
resources.present(window); pump(.4)
editor = resources.edit_list(); pump(.4)
assert resources.edit_list() is editor and not editor.modified
assert editor.path.get_text() == str(work/'data/resources/websites.json')
editor.buffer.set_text('[{"name": "x"}')
assert editor.modified and editor.get_title().startswith('● ')
assert not editor.save() and '没有保存' in editor.status.get_text()
added = sites+[dict(name='Test DB', url='https://example.org/db', description='synthetic')]
editor.buffer.set_text(json.dumps(added, ensure_ascii=False, indent=2)+'\n')
bad = sites+[dict(name='Bad', url='ftp://example.org/')]
editor.buffer.set_text(json.dumps(bad))
assert not editor.save()
editor.buffer.set_text(json.dumps(added, ensure_ascii=False, indent=2)+'\n')
assert editor.save() and not editor.modified and '备份' in editor.status.get_text()
assert json.loads((work/'data/resources/websites.json').read_text(encoding='utf-8'))[-1]['name'] == 'Test DB'
assert any((work/'backups').rglob('*'))
assert ('databases', 'Test DB') in resources.cards and resources.status.get_text() == '%d 个数据库。' % len(added)
editor.buffer.set_text('changed')
editor.request_close(); pump(.3)
assert isinstance(editor.alert, Adw.AlertDialog) and resources.editor is editor  # asks first
editor.alert.emit('response', 'cancel'); pump(.2)
editor.reload()
assert not editor.modified and 'Test DB' in editor.contents()
editor.request_close()
wait_closed(editor, lambda: resources.editor is None)
assert resources.editor is None
resources.close(); pump(.3)
print('PASS list editor: bad JSON and URL refused, saved with a backup, cards refreshed, asks before dropping edits')

# ---- 关于 -------------------------------------------------------------------------------------
about = community.about_dialog()
rows = json.loads((ROOT/'data/acknowledgments.json').read_text(encoding='utf-8'))
assert len(about.acknowledgments) == len(rows) and about.acknowledgments == sorted(about.acknowledgments, key=lambda t: t[-10:])
assert any('ai-vasp' in line and '捐款 20元' in line for line in about.acknowledgments)
assert any('建议：Windows版本的生成' in line for line in about.acknowledgments)
assert 'Whitehare2023' in about.get_developers() and 'Orest Dubay' in about.get_copyright()
assert str(Path(os.environ['P4VASP_HOME'])) in about.get_debug_info()
about.present(window); pump(.5)
shot(window, 'v2_about.png')
about.close(); pump(.3)
print('PASS about: authors, original copyright, acknowledgments from the 1.x table')
print('V2 help and resources: PASS')
