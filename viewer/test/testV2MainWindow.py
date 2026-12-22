"""V2 (GTK4) phase 1: main window as in the mockup — Welcome sidebar section, open
files and folders (dialog, drop, recent list), structure tabs with the Cairo view,
view buttons, cell/bond switches, structure information, Ctrl+K search, community
dialogs; GTK3 is never loaded.

Under Broadway or Xvfb only (see gtk4_harness.py). The recent-files list goes to a
temporary folder, so the user's list is not touched (HOME itself stays: Broadway finds
its socket through it). Optional argv[1]: folder for screenshots.
"""
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app  # noqa: E402

gtk4 = gtk4_or_skip('V2 main window')
from p4vasp.gtk4 import Gdk, Gio, GLib  # noqa: E402
from p4vasp.gtk4 import community, documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.structure_view import IDENTITY, StructureView  # noqa: E402

RECENT = Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
documents.recent_file = lambda: RECENT
SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
POSCAR = """Cu CO
3.615
1 0 0
0 1 0
0 0 3
Cu C O
4 1 1
Selective dynamics
Direct
0 0 0 F F F
0 .5 .5 F F F
.5 0 .5 T T T
.5 .5 0 T T T
0 0 .40 T T T
0 0 .44 T T T
"""
work = Path(tempfile.mkdtemp(prefix='p4v-v2-files-'))
calc = work/'Cu111_CO'
calc.mkdir()
(calc/'POSCAR').write_text(POSCAR)
(work/'notes.txt').write_text('not a structure\n')


def wait_loaded(window, seconds=20):
    pump(.1)
    for _ in range(int(seconds/.1)):
        if window.loading == 0:
            break
        pump(.1)
    assert window.loading == 0, 'loading did not finish'
    pump(.3)


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 800)
pump(.5)

# Welcome is the first sidebar section. Only documents have tabs.
assert window.tabs.get_n_pages() == 0
sidebar_y = window.sections.translate_coordinates(window, 0, 0)[1]
assert window.sections.get_selected_row() is window.section_rows['welcome']
assert window.welcome.get_mapped() and not window.paned.get_mapped()
assert not window.tab_bar.get_visible()
assert not window.lookup_action('close-tab').get_enabled()
assert window.welcome.logo_box and not hasattr(window.welcome, 'qr_codes')
assert window.welcome.quote[0], 'daily quote missing'
shot(window, 'v2-welcome.png')

labels = [window.sections.get_row_at_index(i).get_child().get_last_child().get_label() for i in range(len(window.section_rows))]
assert labels == ['欢迎', '结构', '建模', '输入准备', '运行', '分析', 'AI 助手', '脚本', '快捷键', '资源', '支持'], labels
for name in ('struct', 'model', 'input', 'run', 'analysis', 'ai'):
    window.sections.select_row(window.section_rows[name])
    pump(.3)
    assert window.panel.get_visible_child_name() == name and window.panel.get_mapped(), name
    assert window.empty.get_mapped() and not window.welcome.get_mapped(), name
    assert not window.tab_bar.get_visible()
    if name == 'model':
        shot(window, 'v2-model-empty.png')
window.select_section('struct')
assert window.info.get_row_at_index(0).get_title() == '未打开结构'
assert not window.view_buttons['top'].get_sensitive()

# Reach Welcome from Ctrl+K.
window.search.search('欢迎')[0].run()
pump(.3)
assert window.welcome.get_mapped() and not window.paned.get_mapped()
# Open a calculation folder (POSCAR folder opens as the folder, like 1.x): new tab, information filled.
window.open_paths([str(calc)])
wait_loaded(window)
assert window.tabs.get_n_pages() == 1
page = window.tabs.get_selected_page()
assert page.get_title() == 'Cu111_CO/', page.get_title()
view = page.get_child()
assert isinstance(view, StructureView) and view.data is not None and len(view.positions) == 6
info = {window.info.get_row_at_index(i).get_title(): window.info.get_row_at_index(i).get_subtitle()
        for i in range(6)}
assert info['文件'] == str(calc) and info['原子数'] == '6' and info['元素'] == 'Cu4 C1 O1', info
assert info['固定原子'] == '2', info
assert window.view_buttons['top'].get_sensitive()
assert documents.recent() == [str(calc)]
assert window.open_button.get_menu_model().get_n_items() == 1
shot(window, 'v2-structure.png')
window.select_section('support'); pump(.5)
assert window.support.get_mapped() and not window.tab_bar.get_mapped()
assert len(window.support.codes) == 4 and all(b.get_mapped() for b in window.support.codes)
shot(window, 'v2-support.png')
window.select_section('struct'); pump(.3)
assert window.current_view() is view and not window.support.get_mapped()

# Run uses saved files and leaves the document intact. No real process.
from unittest.mock import patch
from p4vasp.gtk4.input_panel import text_of
window.select_section('run'); pump(.4)
run = window.run_panel.vasp
assert run.folder == calc and run.get_mapped()
assert not run.start.get_sensitive() and 'POTCAR' in run.check.get_text()
for name, text in [('INCAR', 'ENCUT = 400\nKSPACING = 0.2'), ('POTCAR', 'TITEL = Cu\nprivate')]:
    (calc/name).write_text(text)
run.refresh(); pump(.3)
assert run.start.get_sensitive() and run.start.get_mapped()
assert 'ENCUT' in text_of(run.preview) and window.current_view() is view
shot(window, 'v2-run.png')
run.files.set_selected(3)
assert text_of(run.preview) == 'TITEL = Cu'
run.cores.set_value(1)
with patch('p4vasp.vasp_run.command', return_value=['/mock/vasp_std']), patch.object(run.session, 'start') as start:
    dialog = run.confirm(); pump(.3)
    assert str(calc) in dialog.get_body()
    dialog.emit('response', 'cancel'); dialog.force_close(); pump(.3)
    start.assert_not_called()
    dialog = run.confirm(); pump(.3)
    with patch.object(run, 'poll', return_value=False):
        dialog.emit('response', 'start'); dialog.force_close(); pump(.3)
    start.assert_called_once()
    assert start.call_args.args[0] == calc and start.call_args.args[2] == 1
for name in ('INCAR', 'POTCAR'):
    (calc/name).unlink()
window.select_section('struct'); pump(.3)

# Switching to Welcome preserves the open tab, without showing its controls.
assert window.tabs.get_mapped() and window.tab_bar.get_mapped() and not window.welcome.get_mapped()
window.select_section('welcome'); pump(.3)
assert window.welcome.get_mapped() and not window.tab_bar.get_mapped()
window.activate_action('win.close-tab', None); pump()
assert window.tabs.get_selected_page() is page
window.select_section('model'); pump(.3)
assert window.current_view() is view and view.get_mapped() and not window.welcome.get_mapped()
assert window.sections.translate_coordinates(window, 0, 0)[1] == sidebar_y
shot(window, 'v2-model-loaded.png')
window.select_section('welcome'); pump(.3)
# Opening the same file again selects its tab instead of adding one.
window.open_paths([str(calc)]); wait_loaded(window)
assert window.tabs.get_n_pages() == 1
assert window.sections.get_selected_row() is window.section_rows['struct']
assert window.tabs.get_selected_page() is page and window.tab_bar.get_mapped()
# A file opens under its own name.
window.open_paths([str(calc/'POSCAR')]); wait_loaded(window)
assert window.tabs.get_n_pages() == 2 and window.tabs.get_selected_page().get_title() == 'Cu111_CO/POSCAR'
window.activate_action('win.close-tab', None); pump()
window.tabs.set_selected_page(page); pump()

# View buttons, mouse camera, zoom, cell and bond switches.
window.activate_action('win.view', GLib.Variant('s', 'top')); pump()
assert view.rotation == IDENTITY
assert view.start_drag(100., 100., 1, 0)
view.drag_update(140., 100.); view.drag = None
assert view.rotation != IDENTITY
assert not view.start_drag(100., 100., 1, Gdk.ModifierType.SHIFT_MASK)  # Shift+left is selection in 1.x
before = view.zoom; view.zoom_by(-1.)
assert view.zoom > before
assert not view.show_bonds and not window.bond_switch.get_active()   # bonds hidden by default
window.cell_switch.set_active(False); window.bond_switch.set_active(False); pump()
assert not view.show_cell and not view.show_bonds
window.cell_switch.set_active(True); window.bond_switch.set_active(True); pump()
assert view.show_cell and view.show_bonds
window.activate_action('win.fit', None); pump()
assert view.zoom == view.default_zoom == 2.

# Drop: a file list on the window opens like the file dialog; bad files give a toast.
files = Gdk.FileList.new_from_list([Gio.File.new_for_path(str(work/'notes.txt'))])
window._drop(None, files, 0, 0); wait_loaded(window)
assert window.tabs.get_n_pages() == 1 and '打不开' in window.status.get_text(), window.status.get_text()
window.open_paths([str(work/'missing')]); pump()
assert 'Not found' in window.status.get_text()

# Ctrl+K search: matches by name or keyword, Enter runs the first match.
search = window.search
assert [c.label for c in search.search('俯视')] == ['俯视']
search.set_text('dos'); pump(.3)
assert search.results and search.results[0].label == 'DOS 与能带'
shot(window, 'v2-search.png')
search.emit('activate'); pump()
assert window.panel.get_visible_child_name() == 'analysis' and search.get_text() == ''
search.set_text('ai'); pump()
assert any(c.group == '侧栏' and c.label == 'AI 助手' for c in search.results)
search.clear()
window.select_section('struct')

# Community, tutorial and about dialogs.
dialog = community.community_dialog()
assert [c.get_title() for c in dialog.cards] == ['QQ群 VI', 'QQ群 I', '微信', '微信公众号']
assert sum(c.copy_button is not None for c in dialog.cards) == 2
dialog.present(window); pump(.3); shot(window, 'v2-community.png')
dialog.cards[0].copy_button.emit('clicked'); pump(.2)
clipboard = window.get_clipboard()
copied = []
clipboard.read_text_async(None, lambda cb, result: copied.append(cb.read_text_finish(result)))
pump(.3)
assert copied == ['1140206432'], copied
dialog.close(); pump(.2)
window.activate_action('win.tutorial', None); pump(.4)
tutorial = window.tutorial_dialog
assert tutorial.get_mapped() and tutorial.get_title() == 'Q-Robot 使用教程'
base = 'https://github.com/bigbrosci/q-robot/blob/main/'
assert [link.get_uri() for link in tutorial.links] == [
    base + 'docs/visualization.md', base + 'install/INSTALL.md', base + 'docs/agents.md']
assert 'qr crystal.cif' in tutorial.copy_buttons
assert 'qr molecule.xyz -o molecule.png --no-clobber' in tutorial.copy_buttons
shot(window, 'v2-tutorial.png')
tutorial.close(); pump(.4)
assert community.about_dialog().get_application_name() == 'Q-Robot'

# Closing the last tab leaves the selected work section in place.
window.activate_action('win.close-tab', None); pump()
assert window.tabs.get_n_pages() == 0 and window.tabs.get_selected_page() is None
assert window.empty.get_mapped() and not window.welcome.get_mapped()
assert not window.tab_bar.get_visible()
assert window.info.get_row_at_index(0).get_title() == '未打开结构'

app.activate_action('quit', None); pump()
print('V2 main window: OK', flush=True)
