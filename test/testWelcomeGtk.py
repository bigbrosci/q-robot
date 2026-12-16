"""Empty startup view: p4vasp-py3 logo with the daily quote; the quote returns to the footer
once a structure is loaded or the view is hidden.

GTK only; works under GDK_BACKEND=broadway (no window on the desktop).
"""
from io import StringIO
import os
from pathlib import Path
import sys
import time
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))
os.environ.setdefault('P4VASP_HOME', str(ROOT))

from p4vasp.gtk3 import Gtk  # noqa: E402
import cairo  # noqa: E402
from p4vasp.gtk3 import daily_status  # noqa: E402
from p4vasp.gtk3.daily_status import DailyStatus  # noqa: E402
from p4vasp.applet.StructurePreviewApplet import StructurePreviewApplet  # noqa: E402
from p4vasp.Structure import Structure  # noqa: E402

POSCAR = """Cu
3.615
1 0 0
0 1 0
0 0 1
Cu
4
Direct
0 0 0
0 .5 .5
.5 0 .5
.5 .5 0
"""


def pump(seconds=.2):
    end = time.time()+seconds
    while time.time() < end:
        while Gtk.events_pending(): Gtk.main_iteration_do(False)
        time.sleep(.01)


def ink(widget):
    """Share of non-background pixels in the widget."""
    w, h = widget.get_allocated_width(), widget.get_allocated_height()
    surface = cairo.ImageSurface(cairo.FORMAT_RGB24, w, h)
    widget.draw(cairo.Context(surface))
    data = surface.get_data()
    return sum(1 for i in range(0, len(data), 4*7) if data[i:i+3] != b'\xff\xff\xff')/(len(data)/(4*7))


window = Gtk.Window()
box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
footer = Gtk.Label()
daily = DailyStatus(footer)
assert daily_status.current() is daily and daily.quote_body
assert footer.get_text().startswith(daily.quote_body)

applet = StructurePreviewApplet()
panel = applet.createPanel(include_view_tools=False)
box.pack_start(panel, True, True, 0); box.pack_start(footer, False, False, 0)
window.add(box); window.resize(800, 600); window.show_all(); pump()
applet.updateSystem()  # no system: welcome
pump()
assert applet.welcome_showing()
assert footer.get_text() == '' and not daily.in_footer, footer.get_text()
assert applet.summary.get_text() == ''
assert ink(applet.view) > .02, 'welcome screen not drawn'

# Community QR codes under the quote (2026-12-13): QQ群, 公众号, 大师兄科研群, in that order.
boxes = applet.view.welcome_qr_boxes
assert [qr['title'] for qr in applet._qr_codes] == ['QQ群', '微信公众号', 'QQ群 VI'], applet._qr_codes
assert applet._qr_codes[1]['label'] == '公众号\n大师兄科研网', applet._qr_codes[1]
assert len(boxes) == 3, boxes
vw, vh = applet.view.get_allocated_width(), applet.view.get_allocated_height()
for x, y, w, h, index in boxes:
    assert 0 <= x and x+w <= vw and 0 <= y and y+h <= vh and w >= 60, (boxes, vw, vh)
assert boxes[0][1] == boxes[1][1] == boxes[2][1] and boxes[0][0] < boxes[1][0] < boxes[2][0]
# Below the quote: the QR row starts under the vertical centre of the text block.
assert boxes[0][1] > vh*.45, boxes
# Clicking a code opens its enlarged viewer; clicking elsewhere does nothing.
from p4vasp.gtk3 import community  # noqa: E402
opened = []
real_open, community.open_contact = community.open_contact, lambda parent, title: opened.append(title)
def click(x, y):
    return applet.welcome_press(applet.view, SimpleNamespace(button=1, x=x, y=y))
x, y, w, h, _ = boxes[2]
assert click(x+w/2, y+h/2) and opened == ['QQ群 VI'], opened
assert not click(2, 2) and opened == ['QQ群 VI']
community.open_contact = real_open

# Task text still uses the footer while the welcome is shown; OK brings back the empty footer.
daily.status('Parsing synthetic file'); assert footer.get_text() == 'Parsing synthetic file'
daily.status('OK'); assert footer.get_text() == ''

# Load a structure: the quote goes back to the footer.
structure = Structure(); structure.read(StringIO(POSCAR))
applet.system = SimpleNamespace(INITIAL_STRUCTURE=structure)
applet.updateSystem(); pump()
assert applet.view.data is not None and not applet.welcome_showing()
assert daily.in_footer and footer.get_text().startswith(daily.quote_body)

# Back to empty, then hide the view (another panel): footer again.
applet.system = None; applet.updateSystem(); pump()
assert footer.get_text() == ''
panel.hide(); pump()
assert footer.get_text().startswith(daily.quote_body)
panel.show(); pump()
assert footer.get_text() == ''

# The Show window's controller never draws the welcome.
from p4vasp.gtk3.structure_window import ShowController  # noqa: E402
assert ShowController.__mro__[1] is StructurePreviewApplet

if len(sys.argv) > 1:  # optional screenshot path
    w, h = applet.view.get_allocated_width(), applet.view.get_allocated_height()
    surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, w, h); applet.view.draw(cairo.Context(surface))
    surface.write_to_png(sys.argv[1])

window.destroy(); pump()
assert daily_status.current() is None
print('welcome screen: OK', flush=True)
