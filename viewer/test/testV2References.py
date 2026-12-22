"""Review sidebar layouts and exercise the two reference pages with synthetic data."""
import os
from pathlib import Path
import sys
import tempfile

tmp = tempfile.TemporaryDirectory()
folder = Path(tmp.name)
os.environ.setdefault('XDG_RUNTIME_DIR', str(Path.home()/'.cache'))
os.environ['HOME'] = tmp.name
from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4_or_skip('Reference pages')
from p4vasp.gtk4.app import P4vaspApp
from p4vasp.gtk4 import Gtk, documents

os.environ['QROBOT_PILOT_CLIENT'] = str(folder / 'client')
os.environ.pop('QROBOT_PILOT_PUBLIC_KEY', None)
documents.recent_file = lambda: folder / 'recent.json'
shots = Path(sys.argv[1]) if len(sys.argv) > 1 else None
if shots:
    shots.mkdir(parents=True, exist_ok=True)
app = start_app(P4vaspApp(), legacy_panels='--professional' in sys.argv)
window = app.window


def shot(name):
    if shots:
        window.queue_draw()
        pump(.12)
        screenshot(window, shots / (name + '.png'))


icons = Gtk.IconTheme.get_for_display(window.get_display())
for _, _, icon in window.sidebar_items:
    assert icons.has_icon(icon), icon
shot('welcome')
model = folder / 'POSCAR'
model.write_text('Cu\n1\n3 0 0\n0 3 0\n0 0 3\nCu\n1\nDirect\n0 0 0\n')
window.open_paths([str(model)])
for _ in range(100):
    pump(.05)
    if not window.loading and window.current_view():
        break
view = window.current_view()
assert view is not None
for section in window.section_rows:
    if section == 'welcome':
        continue
    window.select_section(section)
    pump(.4)
    assert window.active_section == section, (section, window.active_section)
    shot(section)
    if section in ('shortcuts', 'resources'):
        assert window.workspace.get_visible_child_name() == section
        assert not window.preview_bar.get_visible()

keys = window.workspace.get_child_by_name('shortcuts')
assert any(key == 'Ctrl+O' for _, _, rows in keys.groups for key, _ in rows)
window.select_section('resources')
pump(.3)
page = window.workspace.get_child_by_name('resources')
assert len(page.library) == 8 and len(page.entries) >= 380
assert all(url.startswith(('https://', 'http://')) for url in page.by_url)
for query, title in [('ENCUT', 'ENCUT'), ('吸附能', 'Adsorption energy'), ('XDATCAR', 'XDATCAR'),
                     ('pymatgen', 'pymatgen'), ('no-such-topic', None)]:
    page.search.set_text(query)
    pump(.35)
    assert (page.current[-1] if page.current else None) == title, (query, page.current)
    if title in ('ENCUT', 'Adsorption energy'):
        shot(title)
page.back.emit('clicked')
pump(.35)
assert page.current[-1] == 'pymatgen' and page.search.get_text() == 'pymatgen', page.history
page.forward.emit('clicked')
pump(.35)
assert not page.current
page.visit(('INCAR tags',))
page.visit(('Lessons', 'First calculation'))
pump(.3)
window.select_section('struct')
pump(.3)
assert window.current_view() is view and view.get_mapped()
if shots and not window.community:
    from p4vasp.gtk4.model_panel import PeriodicDialog
    from p4vasp.gtk4.update_ui import UpdateDialog
    from p4vasp.update_check import Found
    for name, show in [('general', window.show_settings), ('help', window.show_help),
                       ('tutorial', window.show_tutorial), ('links', window.show_resources)]:
        dialog = show()
        pump(.4)
        shot(name)
        if name == 'general':
            dialog.show_page('elements')
            pump(.4)
            shot('elements')
        dialog.close()
        pump(.4)
    dialog = PeriodicDialog(lambda *_: None, 'Cu')
    dialog.present(window)
    pump(.4)
    shot('picker')
    dialog.close()
    pump(.4)
    dialog = UpdateDialog(window.updates)
    dialog.show_found(Found('', 'github'))
    dialog.present(window)
    pump(.4)
    shot('updates')
    dialog.close()
    pump(.4)
app.activate_action('quit', None)
pump()
print('Reference pages: OK')
