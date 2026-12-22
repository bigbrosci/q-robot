"""V2 (GTK4) phase 2, 其他 group batch 1: 设置 window (常规 and 元素).

常规: theme (libadwaita colour scheme), accent (CSS for the libadwaita version),
default sphere size (delayed save, used by new tabs), POTCAR library (refuses a
folder without potentials; 自动), Materials Project key (format check, owner-only
file, removal). 元素: coloured periodic table, element editor (Chinese errors,
RGB ↔ colour button, POTCAR default saved without changing the 常规 library),
open tabs redraw with the new colour and radius and keep their camera.

HOME is a temporary folder, so every personal file (~/.p4vasp) is synthetic and
the user's settings are never read or changed; the POTCAR library is synthetic.
Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
import json
import os
from pathlib import Path
import stat
import sys
import tempfile

# Broadway finds its display socket in the runtime directory, which GLib falls back to
# ~/.cache without XDG_RUNTIME_DIR: keep the real one before HOME moves.
os.environ.setdefault('XDG_RUNTIME_DIR', os.environ.get('XDG_CACHE_HOME') or str(Path.home()/'.cache'))
HOME = Path(tempfile.mkdtemp(prefix='p4v-v2-settings-home-')).resolve()
os.environ['HOME'] = str(HOME)
for name in ('MP_API_KEY', 'PMG_MAPI_KEY'):
    os.environ.pop(name, None)

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app  # noqa: E402

gtk4 = gtk4_or_skip('V2 settings')
Adw = gtk4.Adw
from p4vasp import general_settings, mp_key, potcar  # noqa: E402
from p4vasp.gtk4 import app as app_module, documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.resource_data import ResourceStore  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: HOME/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-settings-')).resolve()
potcar.library_root = lambda: work/'potcars'
library = work/'potcars'/potcar.DEFAULT_LIBRARY
other = work/'potcars'/'potpaw_PBE.54'


def fake(folder, name, zval, enmax):
    path = folder/name/'POTCAR'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(('SYNTHETIC TEST ONLY\n TITEL = PAW_TEST %s 01Jan2000\n LEXCH = PE\n ZVAL = %g; ENMAX = %g;\n'
                      ' End of Dataset\n' % (name, zval, enmax)).encode())


for item in (('Cu', 11, 295), ('Cu_pv', 17, 369), ('O', 6, 400)):
    fake(library, *item)
source = work/'cuo'/'POSCAR'
source.parent.mkdir()
source.write_text('Cu2O test\n1.0\n4.27 0 0\n0 4.27 0\n0 0 4.27\nCu O\n2 1\nDirect\n0 0 0\n0.5 0.5 0\n0.25 0.25 0.25\n')
store = ResourceStore()
assert store.user_root == HOME/'.p4vasp/resources', store.user_root


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def general_file():
    path = HOME/'.p4vasp/resources/general.json'
    return path.exists() and general_settings.load(store, refresh=True)


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 900)
window.open_paths([str(source)])
for _ in range(200):
    pump(.05)
    if window.loading == 0:
        break
pump(.3)
view = window.current_view()
assert view is not None and view.data['symbols'] == ['Cu', 'Cu', 'O']
assert app.get_accels_for_action('win.settings') == ['<Control>comma']
upper = window.sphere_scale.get_adjustment().get_upper()
assert upper == 5., upper

window.activate_action('win.settings', None); pump(.5)
dialog = window.settings_dialog
assert isinstance(dialog, Adw.PreferencesDialog) and dialog.get_visible_page() is dialog.general
general = dialog.general
assert general.theme_row.get_selected() == 0 and general.accent() == 'blue'
assert general.sphere_row.get_value() == 2.
assert '自动' in general.library_row.get_subtitle() and '3 个势' in general.library_row.get_subtitle(), general.library_row.get_subtitle()
assert '没有 key' in general.key_info.get_text()
assert not (HOME/'.p4vasp/resources/general.json').exists()  # opening saves nothing
assert general.theme_row.get_width() >= general.get_width() * .82
shot(window, 'v2_settings_general.png')

# ---- theme and accent ------------------------------------------------------------------------
manager = Adw.StyleManager.get_default()
general.theme_row.set_selected(1); pump(.3)
assert general_file()['appearance'] == 'dark' and manager.get_color_scheme() == Adw.ColorScheme.FORCE_DARK
assert manager.get_dark() and general_settings.dark_mode_active()
general.accent_buttons['green'].set_active(True); pump(.2)
assert general_file()['accent'] == 'green' and general.accent() == 'green'
css = app_module._accent['css']
from p4vasp.gtk4.settings_dialog import accent_rgb, hex_color  # noqa: E402
green = hex_color(accent_rgb('green', True))
assert green in css, css
assert ('--accent-bg-color' if (Adw.get_major_version(), Adw.get_minor_version()) >= (1, 6) else '@define-color accent_bg_color') in css
shot(window, 'v2_settings_dark.png')
general.accent_buttons['blue'].set_active(True); pump(.2)
assert app_module._accent['css'] == '' and general_file()['accent'] == 'blue'
general.theme_row.set_selected(0); pump(.3)
assert general_file()['appearance'] == 'light' and manager.get_color_scheme() == Adw.ColorScheme.FORCE_LIGHT
print('PASS theme and accent: colour scheme, accent CSS for libadwaita %d.%d, saved'
      % (Adw.get_major_version(), Adw.get_minor_version()))

# ---- sphere size -----------------------------------------------------------------------------
general.sphere_row.set_value(2.5); general.sphere_row.set_value(3.5)
assert general_file()['sphere_size'] == 2.  # not yet: written after a pause
pump(1.)
assert general_file()['sphere_size'] == 3.5
from p4vasp.viewer_style import structure_radius_factor  # noqa: E402
assert structure_radius_factor() == 1.75  # new tabs
general.sphere_row.set_value(3.)
general.flush_sphere()  # closing the window also writes at once
assert general_file()['sphere_size'] == 3.
print('PASS sphere size: written once after a pause or on close, used by new tabs; slider range 0.5–5')

# ---- cell line width (1.14.0) ----------------------------------------------------------------
assert general.cell_width_row.get_value() == 2.
general.cell_width_row.set_value(3.5); pump(.2)
assert general_file()['cell_line_width'] == 3.5 and general_settings.cell_line_width() == 3.5
general.cell_width_row.set_value(2.); pump(.2)
assert general_file()['cell_line_width'] == 2.
print('PASS cell line width: saved, read by the structure views')

# ---- POTCAR library --------------------------------------------------------------------------
assert not general.set_library(str(work/'cuo'))
assert '自动' in general.library_row.get_subtitle()  # still the saved value; the toast says why
fake(other, 'O', 6, 400)
assert json.loads(store.read('potcar')[0])['library'] == ''
window.input_panel.potcar_page.picked['Cu'] = 'Cu_pv'
assert general.set_library(str(other))
assert not window.input_panel.potcar_page.picked
assert json.loads(store.read('potcar')[0])['library'] == str(other)
assert '指定' in general.library_row.get_subtitle() and '1 个势' in general.library_row.get_subtitle()
assert window.input_panel.potcar_page.library() == other
assert general.set_library('')
assert json.loads(store.read('potcar')[0])['library'] == '' and '自动' in general.library_row.get_subtitle()
assert '找到多个库' in general.library_row.get_subtitle()  # automatic needs one library
print('PASS POTCAR library: refuses a folder without potentials, saves a chosen one, 自动, input page follows')

# ---- Materials Project key -------------------------------------------------------------------
general.key_row.set_text('bad key!')
assert '字母' in general.key_info.get_text() and not general.save_key()
assert not mp_key.key_path().exists()
general.key_row.set_text('abcd1234EFGH5678')
assert '还没保存' in general.key_info.get_text()
assert general.save_key() and mp_key.saved_key() == 'abcd1234EFGH5678'
assert stat.S_IMODE(mp_key.key_path().stat().st_mode) == 0o600
assert '已保存' in general.key_info.get_text() and 'abcd1234EFGH5678' not in general.key_info.get_text()
general.key_row.set_text('')
assert general.save_key() and mp_key.saved_key() == ''
os.environ['MP_API_KEY'] = 'envkey123456'
general.describe_key()
assert 'MP_API_KEY' in general.key_info.get_text()
del os.environ['MP_API_KEY']
print('PASS Materials Project key: format check, owner-only file, masked, removal, environment variable')

assert general.set_library(str(library))  # two libraries now: 自动 cannot choose

# ---- 元素 ------------------------------------------------------------------------------------
window.activate_action('win.settings-page', gtk4.GLib.Variant('s', 'elements')); pump(.4)
assert window.settings_dialog is dialog and dialog.get_visible_page() is dialog.elements
elements = dialog.elements
assert len(elements.buttons) == 118 and all(b.get_sensitive() for b in elements.buttons.values())
assert '.p4v-element-Cu' in elements.provider.to_string()

def check_table():
    assert elements.grid.get_width() >= elements.get_width() * .82, (elements.grid.get_width(), elements.get_width())
    viewport = elements.grid.get_ancestor(gtk4.Gtk.ScrolledWindow)
    for adjustment in (viewport.get_hadjustment(), viewport.get_vadjustment()):
        assert adjustment.get_upper() <= adjustment.get_page_size() + 1
    for symbol, button in elements.buttons.items():
        x, y = button.translate_coordinates(elements, 0, 0)
        assert 0 <= x and x + button.get_width() <= elements.get_width(), (symbol, x, elements.get_width())
        assert 0 <= y and y + button.get_height() <= elements.get_height(), (symbol, y, elements.get_height())
        assert button.get_child().get_layout().get_pixel_size()[0] <= button.get_width(), symbol


check_table()
shot(window, 'v2_settings_elements.png')
dialog.set_content_width(620)
dialog.set_content_height(520)
pump(.5)
check_table()
shot(window, 'v2_settings_elements_small.png')
dialog.set_content_width(900)
dialog.set_content_height(680)
pump(.4)
view.rotation = ((1, 0, 0), (0, 0, -1), (0, 1, 0))
view.zoom = 1.7
before_color = list(view.colors[0])
editor = elements.open_element('Cu'); pump(.4)
assert elements.open_element('O') is editor  # one editor at a time
choice = editor.potential
assert sorted(choice.buttons) == ['Cu', 'Cu_pv'] and choice.selected == 'Cu_pv'  # official recommendation
assert '推荐：Cu_pv' in choice.get_description()
editor.fields[2].set_text('abc')
assert not editor.save() and '要填数字' in editor.error.get_text(), editor.error.get_text()
editor.fields[2].set_text(editor.original[2])
editor.fields[4].set_text('300')
assert not editor.save() and '0–255' in editor.error.get_text()
for column, value in zip((4, 5, 6), ('255', '0', '0')):
    editor.fields[column].set_text(value)
rgba = editor.color_button.get_rgba()
assert (round(rgba.red, 3), round(rgba.green, 3), round(rgba.blue, 3)) == (1., 0., 0.)
editor.fields[3].set_text('1.9')
choice.buttons['Cu'].set_active(True)
assert choice.selected == 'Cu' and not choice.buttons['Cu_pv'].get_active() and 'ZVAL 11' in choice.metadata.get_text()
choice.buttons['Cu'].set_active(False)
assert choice.buttons['Cu'].get_active()  # always exactly one
shot(window, 'v2_settings_element_editor.png')
assert editor.save(); pump(.3)
assert elements.editor is None
from p4vasp.element_data import ElementData  # noqa: E402
row = ElementData(store).rows[28]
assert row[0] == 'Cu' and row[3] == '1.9' and row[4:7] == ['255', '0', '0'], row
config = potcar.settings(store)
assert config['library'] == str(library) and config['preferences'][str(library)]['Cu'] == 'Cu'  # 常规 library unchanged
assert '255, 0, 0' in elements.buttons['Cu'].get_tooltip_text()
assert list(view.colors[0]) == [1., 0., 0.] != before_color and view.radii[0] == 1.9
assert view.rotation == ((1, 0, 0), (0, 0, -1), (0, 1, 0)) and view.zoom == 1.7  # camera kept
editor = elements.open_element('Cu'); pump(.3)
assert editor.potential.selected == 'Cu' and editor.fields[3].get_text() == '1.9'
assert editor.save(); pump(.2)  # nothing changed
editor = elements.open_element('O'); pump(.3)
assert sorted(editor.potential.buttons) == ['O']
editor.close(); pump(.3)
print('PASS elements: tiles, editor errors in Chinese, RGB and colour button, POTCAR default, open tab redrawn, camera kept')

dialog.close(); pump(.4)
assert window.settings_dialog is None
window.show_settings('elements'); pump(.3)
assert window.settings_dialog.get_visible_page() is window.settings_dialog.elements
window.settings_dialog.close(); pump(.3)
assert any((HOME/'.p4vasp/backups').rglob('*'))  # every save keeps a backup
print('V2 settings: PASS')
