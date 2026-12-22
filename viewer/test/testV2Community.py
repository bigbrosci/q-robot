"""Check Community navigation without a license server or customer data."""
import gc
import os
import sys
import tempfile
from unittest.mock import Mock, patch
from pathlib import Path

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4_or_skip('Community')
from p4vasp.gtk4.app import P4vaspApp
from p4vasp.gtk4 import community, documents

tmp = tempfile.TemporaryDirectory()
folder = Path(tmp.name)
documents.recent_file = lambda: folder / 'recent.json'
(folder / 'POSCAR').write_text('Cu\n1\n3 0 0\n0 3 0\n0 0 3\nCu\n1\nDirect\n0 0 0\n')

os.environ.pop('QROBOT_PILOT_PUBLIC_KEY', None)
os.environ['QROBOT_PILOT_CLIENT'] = str(folder / 'test-client')
app = start_app(P4vaspApp(), legacy_panels=False)
window = app.window
assert window.workspace.get_visible_child_name() == 'welcome'
pump(.4)
assert window.open_button.get_mapped() and not window.structure_open.get_mapped()
assert window.open_button.get_action_name() == 'win.open'
assert app.get_accels_for_action('win.open')
if len(sys.argv) > 1:
    Path(sys.argv[1]).mkdir(parents=True, exist_ok=True)
    screenshot(window, Path(sys.argv[1]) / 'v2-welcome.png')
window.select_section('struct')
pump(.3)
assert window.empty_open.get_mapped() and not window.open_button.get_mapped()
assert not window.structure_open.get_mapped()
if len(sys.argv) > 1:
    screenshot(window, Path(sys.argv[1]) / 'v2-empty.png')
with patch('p4vasp.gtk4.window.Gtk.FileDialog') as dialog:
    window.empty_open.emit('clicked')
    dialog.return_value.open_multiple.assert_called_once()
assert community.about_dialog().get_version() == '1.0.0'
window.select_section('welcome')
window.open_paths([str(folder / 'POSCAR')])
for _ in range(100):
    pump(.1)
    if window.current_view() is not None and not window.loading:
        break
structure = window.current_view()
assert structure is not None and window.struct_prepare.get_sensitive()
assert window.panel.get_visible_child_name() == 'struct'
assert window.structure_open.get_mapped() and not window.empty_open.get_mapped()
assert window.structure_open.get_action_name() == 'win.open'
assert window.open_button.get_menu_model().get_n_items() == 1
if len(sys.argv) > 1:
    screenshot(window, Path(sys.argv[1]) / 'v2-structure.png')
window.search.search('scripts')[0].run()
pump(.4)
assert not window.structure_open.get_mapped()
page = window.scripts
assert page.get_mapped() and not window.tab_bar.get_visible()
from actions.catalog import catalog
assert set(page.rows) == set(catalog())
assert page.current == 'reformat'
if len(sys.argv) > 1:
    Path(sys.argv[1]).mkdir(parents=True, exist_ok=True)
    screenshot(window, Path(sys.argv[1]) / 'v2-scripts.png')
page.group.set_selected(page.groups.index('structure'))
page.search.set_text('reformat.py')
pump(.5)
assert page.current == 'reformat' and page.usage == 'qr reformat FILE [c|d]'
page.search.set_text('autocheck.sh')
pump(.4)
assert page.current is None
page.group.set_selected(0)
pump(.4)
assert page.current == 'autocheck.sh' and '--confirm' in page.usage
page.search.set_text('check_converge')
pump(.4)
assert page.usage == 'qr check_converge DIR [--skip-slurm] [--automation]'
if len(sys.argv) > 1:
    screenshot(window, Path(sys.argv[1]) / 'v2-check-converge.png')
window.select_section('struct')
pump(.3)
assert window.current_view() is structure
for section in ('model', 'input', 'run', 'analysis', 'ai'):
    window.sections.select_row(window.section_rows[section])
    pump(.4)
    assert not getattr(window, 'upgrade_dialog', None)
    assert window.sections.get_selected_row().section == section, (section, window.active_section)
    assert window.panel.get_visible_child_name() == section
    panel = window.panel.get_child_by_name(section)
    assert panel.get_mapped() and not panel.is_sensitive()
    assert not window.input_panel.folder_button.is_sensitive()
    assert not window.run_panel.vasp.start.is_sensitive() and not window.run_panel.vasp.session.running()
    assert not window.ai_panel.send_button.is_sensitive() and window.ai_panel.chats is None
    assert window.preview_activate.get_mapped() and window.preview_activate.is_sensitive()
    assert not window.lookup_action('undo').get_enabled()
    assert window.current_view() is structure
    if len(sys.argv) > 1:
        screenshot(window, Path(sys.argv[1]) / f'v2-preview-{section}.png')
    window.preview_activate.emit('clicked')
    pump(.3)
    assert window.activation.get_mapped() and not window.preview_bar.get_visible()
    assert window.current_view() is structure
for callback, section in ((window.search.search(community.PREVIEWS['model'][0])[0].run, 'model'),
                          (lambda: window.struct_prepare.emit('clicked'), 'input'),
                          (window.show_ai_summary, 'ai'), (lambda: window.show_settings('ai'), 'ai')):
    callback()
    pump(.3)
    assert window.panel.get_visible_child_name() == section and not window.paned.is_sensitive()
window.select_section('struct')
pump(.3)
assert window.paned.is_sensitive() and not window.preview_bar.get_visible()
assert window.current_view() is structure
assert list(window.section_rows) == ['welcome', 'struct', 'scripts', 'shortcuts', 'resources', 'support', 'activate',
                                     'model', 'input', 'run', 'analysis', 'ai']
assert len(window.locks) == 5
window.select_section('activate')
pump(.5)
page = window.activation
assert page.get_mapped() and page.code.is_sensitive() and page.code.get_editable()
assert page.paste.is_sensitive() and not page.submit.is_sensitive()
page.code.set_text('  ')
assert not page.submit.is_sensitive()
page.code.set_text('QR1-typed')
assert page.submit.is_sensitive() and not page.error.get_visible()
page.submit.emit('clicked')
assert page.error.get_visible() and page.code.get_text() == 'QR1-typed' and window.community
clipboard = Mock()
clipboard.read_text_finish.return_value = '  QR1-pasted  '
clipboard.read_text_async.side_effect = lambda _, callback: callback(clipboard, None)
with patch.object(page.paste, 'get_clipboard', return_value=clipboard):
    page.paste.emit('clicked')
assert page.code.get_text() == 'QR1-pasted' and not page.error.get_visible()
assert page.submit.is_sensitive() and window.community
assert window.activation.copy_id.get_sensitive()
from p4vasp.pilot import Client
client = Client(folder / 'example.pub', folder / 'test-client')
assert window.activation.registration.get_text() == client.registration_id()
window.pilot = client  # Configured verification path with no public key file.
page.code.emit('activate')
assert page.error.get_visible() and page.code.get_text() == 'QR1-pasted' and window.community
window.pilot = None
page.code.set_text('')
assert not page.submit.is_sensitive() and not page.error.get_visible()
if len(sys.argv) > 1:
    screenshot(window, Path(sys.argv[1]) / 'v2-activate-guide.png')
window.activation.support.emit('clicked')
pump(.4)
assert window.support.get_mapped() and window.current_view() is structure
settings = window.show_settings()
pump(.4)
assert settings.get_mapped() and settings.ai is None
settings.close()
pump(.4)
window.select_section('struct')
pump(.3)
assert window.current_view() is structure
window.activate_action('win.close-tab', None)
pump(.5)
assert window.tabs.get_n_pages() == 0
del structure, callback, settings, panel
app.close_all()
pump(.3)
del window, app
gc.collect()
tmp.cleanup()
print('Community navigation: OK')
