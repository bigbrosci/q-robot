"""V2 (GTK4) phase 1: main window as in the mockup — welcome tab with QR codes, open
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

# Welcome tab: the start page, not closable, three QR codes under the quote.
assert window.tabs.get_n_pages() == 1 and window.welcome_page.get_title() == '欢迎'
assert [qr['title'] for qr in window.welcome.qr_codes] == ['QQ群', '微信公众号', 'QQ群 VI']
assert window.welcome.qr_codes[1]['label'] == '公众号\n大师兄科研网', window.welcome.qr_codes[1]
boxes = window.welcome.welcome_qr_boxes
assert len(boxes) == 3 and len({round(b[1]) for b in boxes}) == 1, boxes
x, y, w, h, _ = boxes[2]
assert window.welcome.contact_at(x+w/2, y+h/2) == 'QQ群 VI'
assert window.welcome.contact_at(5, 5) is None
assert window.welcome.quote[0], 'daily quote missing'
shot(window, 'v2-welcome.png')
window.tabs.close_page(window.welcome_page); pump()
assert window.tabs.get_n_pages() == 1, 'welcome tab must stay'

# Sections: five, as in the mockup; 结构 selected; empty information.
labels = [window.sections.get_row_at_index(i).get_child().get_last_child().get_label() for i in range(5)]
assert labels == ['结构', '建模', '输入文件', '分析', 'AI 助手'], labels
assert window.panel.get_visible_child_name() == 'struct'
assert window.info.get_row_at_index(0).get_title() == '未打开结构'
assert not window.view_buttons['top'].get_sensitive()

# QR dialog from the welcome page: large image, copy the group number.
dialog = window.open_contact('QQ群 VI'); pump(.3)
dialog.card.copy_button.emit('clicked'); pump(.2)
clipboard = window.get_clipboard()
copied = []
clipboard.read_text_async(None, lambda cb, result: copied.append(cb.read_text_finish(result)))
pump(.3)
assert copied == ['1140206432'], copied
dialog.close(); pump(.2)

# Open a calculation folder (POSCAR folder opens as the folder, like 1.x): new tab, information filled.
window.open_paths([str(calc)])
wait_loaded(window)
assert window.tabs.get_n_pages() == 2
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

# Opening the same file again selects its tab instead of adding one.
window.open_paths([str(calc)]); wait_loaded(window)
assert window.tabs.get_n_pages() == 2
# A file opens under its own name.
window.open_paths([str(calc/'POSCAR')]); wait_loaded(window)
assert window.tabs.get_n_pages() == 3 and window.tabs.get_selected_page().get_title() == 'Cu111_CO/POSCAR'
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
assert window.tabs.get_n_pages() == 2 and '打不开' in window.status.get_text(), window.status.get_text()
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
assert [c.title for c in dialog.cards] == ['QQ群', 'QQ群 VI', 'QQ群 I', '微信', '微信公众号']
assert sum(c.copy_button is not None for c in dialog.cards) == 3
dialog.present(window); pump(.3); shot(window, 'v2-community.png'); dialog.close(); pump()
assert [l.get_uri() for l in community.tutorial_dialog().links] == ['https://www.bigbrosci.com', 'https://www.bigbrosci.cn']
assert community.about_dialog().get_application_name() == 'Q-Robot'

# Closing a structure tab returns to the welcome page.
window.activate_action('win.close-tab', None); pump()
assert window.tabs.get_n_pages() == 1 and window.tabs.get_selected_page() is window.welcome_page
assert window.info.get_row_at_index(0).get_title() == '未打开结构'

app.activate_action('quit', None); pump()
print('V2 main window: OK', flush=True)
