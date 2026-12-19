"""Check Community navigation without a license server or customer data."""
import gc
import os
import sys
import tempfile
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
assert community.about_dialog().get_version() == '1.0.0'
window.open_paths([str(folder / 'POSCAR')])
for _ in range(100):
    pump(.1)
    if window.current_view() is not None and not window.loading:
        break
structure = window.current_view()
assert structure is not None and window.struct_prepare.get_sensitive()
assert window.panel.get_visible_child_name() == 'struct'
window.search.search('scripts')[0].run()
pump(.4)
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
    assert window.panel.get_child_by_name(section) is None
    window.sections.select_row(window.section_rows[section])
    pump(.4)
    dialog = window.upgrade_dialog
    assert dialog.get_mapped() and community.PREVIEWS[section][0] in dialog.get_body()
    assert not dialog.key.get_sensitive() and not dialog.get_response_enabled('activate')
    assert window.sections.get_selected_row().section == 'struct'
    if section == 'model' and len(sys.argv) > 1:
        Path(sys.argv[1]).mkdir(parents=True, exist_ok=True)
        screenshot(window, Path(sys.argv[1]) / 'v2-upgrade.png')
    dialog.close()
    pump(.5)
    assert window.upgrade_dialog is None
    assert window.workspace.get_visible_child_name() == 'work'
    assert window.current_view() is structure
for callback in (window.search.search(community.PREVIEWS['model'][0])[0].run,
                 lambda: window.struct_prepare.emit('clicked'), window.show_ai_summary, lambda: window.show_settings('ai')):
    callback()
    pump(.4)
    assert window.upgrade_dialog.get_mapped()
    window.upgrade_dialog.close()
    pump(.5)
window.select_section('run')
pump(.4)
window.upgrade_dialog.emit('response', 'support')
window.upgrade_dialog.close()
pump(.5)
assert window.workspace.get_visible_child_name() == 'support'
assert list(window.section_rows) == ['welcome', 'struct', 'scripts', 'support', 'activate',
                                     'model', 'input', 'run', 'analysis', 'ai']
assert len(window.locks) == 5
window.select_section('activate')
pump(.5)
assert window.activation.get_mapped() and not window.activation.code.get_sensitive()
assert not window.activation.submit.get_sensitive() and not window.activation.paste.get_sensitive()
assert window.activation.copy_id.get_sensitive()
from p4vasp.pilot import Client
client = Client(folder / 'example.pub', folder / 'test-client')
assert window.activation.registration.get_text() == client.registration_id()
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
del structure, callback, settings, dialog
app.close_all()
pump(.3)
del window, app
gc.collect()
tmp.cleanup()
print('Community navigation: OK')
