"""Settings › General › Icons: Modern (vector icons, app tiles) and Classic (original p4vasp pictures).

Starts the real main window with a temporary HOME (personal settings stay there). Checks:
modern by default, the setting is validated and saved from the General tab, the main
sidebar switches at once both ways, Icon draws the original picture (pin, analysis cards),
replace_icon leaves Glade pictures in classic, a Show toolbar opened afterwards uses them.
P4VASP_TEST_SHOT=path.png saves the classic main window.
"""
import json, os, sys, time, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT/'src')]
from gi.repository import GLib
os.environ.setdefault('XDG_RUNTIME_DIR', GLib.get_user_runtime_dir())
os.environ['HOME'] = tempfile.mkdtemp(prefix='p4v-icons-home-')
root = Path(tempfile.mkdtemp(prefix='p4v-icons-')).resolve()
(root/'POSCAR').write_text('Cu\n3.6\n0 .5 .5\n.5 0 .5\n.5 .5 0\nCu\n1\nDirect\n0 0 0\n')
os.chdir(root)
sys.argv = ['p4v.py', str(root/'POSCAR')]

from p4vasp.gtk3 import Gtk
from p4vasp import scheduler, general_settings
from p4vasp.resource_data import validate
assert Gtk.init_check()[0], 'no display'
ns = {'__name__': 'icons_test', '__file__': str(ROOT/'p4v.py')}
exec(compile((ROOT/'p4v.py').read_text().split('\nschedule(init())')[0], str(ROOT/'p4v.py'), 'exec'), ns)
ns['schedule'](ns['init']())
from p4vasp.applet import getAppletFrame
from p4vasp.gtk3 import icons


def pump(t=1.0):
    end = time.monotonic()+t
    while time.monotonic() < end:
        for _ in range(40):
            next(scheduler())
            if Gtk.events_pending():
                Gtk.main_iteration()
        time.sleep(.01)


def check(condition, message):
    if not condition:
        print('FAIL:', message, flush=True)
        os._exit(1)


for bad in ('retro', 3):
    try:
        validate('general', json.dumps(dict(version=1, sphere_size=2.0, icon_style=bad)))
    except ValueError:
        pass
    else:
        check(False, 'accepted icon_style %r' % (bad,))

pump(4)
frame = getAppletFrame()
frame.root_window.resize(1100, 760)
pump(.5)


def sidebar():
    return {button.get_label(): button.get_icon_widget() for button in frame.toolbar.get_children()
            if isinstance(button, Gtk.ToolButton)}


check(general_settings.icon_style() == 'modern', 'modern by default')
first = sidebar()
check(all(isinstance(widget, icons.Icon) and widget.tile for widget in first.values()), 'modern sidebar %s' % first)
check(icons.Icon('pin', 22).pixbuf is None, 'modern pin draws a picture')

# Classic, saved from the General tab.
from p4vasp.gtk3.general_settings import GeneralSettings
from p4vasp.resource_data import ResourceStore
window = Gtk.Window()
page = GeneralSettings(ResourceStore(), window)
window.add(page)
check(page.icon_style.get_active_id() == 'modern', 'General tab shows modern')
page.icon_style.set_active_id('classic')
page.save()
pump(.5)
check(general_settings.icon_style() == 'classic', 'classic not saved: %s' % page.status.get_text())
classic = sidebar()
pictures = {label: widget for label, widget in classic.items() if isinstance(widget, Gtk.Image)}
check(len(pictures) == len(classic)-1 and classic.get('Open', 0) is None, 'classic sidebar %s' % classic)
check(all(widget.get_pixbuf().get_width() == 32 for widget in pictures.values()), 'classic pictures not 32 px')
# AI chat and Help have their own classic pictures (ai_i.png, help_i.png; 2026-12-15), no longer the STM tip.
import p4vasp
from p4vasp.gtk3 import GdkPixbuf
tip = GdkPixbuf.Pixbuf.new_from_file(str(Path(p4vasp.p4vasp_home)/'data/glade2/tip.png')).get_pixels()
for label in ('AI chat', 'Help'):
    check(pictures[label].get_pixbuf().get_pixels() != tip, '%s still uses the STM picture' % label)
check(pictures['AI chat'].get_pixbuf().get_pixels() != pictures['Help'].get_pixbuf().get_pixels(), 'AI chat and Help share a picture')
check(icons.Icon('pin', 22).pixbuf is not None and icons.Icon('dos', 40, tile=True).tile is False, 'classic Icon')
check(not icons.replace_icon(Gtk.ToolButton(), 'home', 20), 'replace_icon in classic')
print('PASS classic: saved, sidebar switched, original pictures')

frame.xml.get_widget('astart p4vasp.applet.StructureWindowApplet.StructureWindowApplet').emit('clicked')
pump(2)
home = [w for w in frame.root_window.get_children()[0].get_toplevel().get_children()]
items = []


def collect(widget):
    if isinstance(widget, Gtk.ToolButton) and widget.get_name() == 'home_button':
        items.append(widget)
    if isinstance(widget, Gtk.Container):
        widget.forall(collect)
collect(frame.root_window)
check(items and isinstance(items[0].get_icon_widget(), Gtk.Image), 'Show toolbar home icon %s' % items)
pump(.5)
if os.environ.get('P4VASP_TEST_SHOT'):
    from p4vasp.gtk3 import Gdk
    win = frame.root_window
    Gdk.pixbuf_get_from_window(win.get_window(), 0, 0, win.get_allocated_width(), win.get_allocated_height()).savev(
        os.environ['P4VASP_TEST_SHOT'], 'png', [], [])
print('PASS classic Show toolbar')

page.icon_style.set_active_id('modern')
page.save()
pump(.5)
check(general_settings.icon_style() == 'modern', 'modern not saved')
check(all(isinstance(widget, icons.Icon) and widget.tile for widget in sidebar().values()), 'back to modern sidebar')
print('PASS back to modern')
os._exit(0)
