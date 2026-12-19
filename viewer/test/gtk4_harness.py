"""Helpers for V2 (GTK4) tests: headless start, event pump, screenshots.

Run under a non-desktop backend so no window appears on the user's screen:
  gtk4-broadwayd :7 &  then  GDK_BACKEND=broadway BROADWAY_DISPLAY=:7 ...
or Xvfb (DISPLAY=:91). Tests import this before anything from p4vasp.gtk4.
"""
import os
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT.parent)]
os.environ.setdefault('P4VASP_HOME', str(ROOT))
# V2 tests check the Chinese interface they were written for; the English source
# text is checked separately (testV2Language).
os.environ.setdefault('P4VASP_LANGUAGE', 'zh_CN')


def gtk4_or_skip(name):
    """Import p4vasp.gtk4, or print a SKIP line and exit 0 when GTK4/libadwaita is missing."""
    try:
        import p4vasp.gtk4 as gtk4
    except ImportError as error:
        print('%s: SKIP (%s)' % (name, str(error).splitlines()[0][:160]), flush=True)
        raise SystemExit(0)
    if not gtk4.Gtk.init_check():
        print('%s: SKIP (no display; use Broadway or Xvfb)' % name, flush=True)
        raise SystemExit(0)
    return gtk4


def pump(seconds=.2):
    from gi.repository import GLib
    context = GLib.MainContext.default()
    end = time.time()+seconds
    while time.time() < end:
        while context.pending():
            context.iteration(False)
        time.sleep(.01)


def start_app(app, *, legacy_panels=True):
    """Register and activate an application without blocking in app.run()."""
    # Existing integration fixtures exercise the previously published panels.
    if legacy_panels:
        app.community = False
    app.register(None)
    app.activate()
    pump(.5)
    return app


def screenshot(widget, path):
    """Render a mapped widget to a PNG (GTK4 has no get_window() capture)."""
    from gi.repository import Gtk
    paintable = Gtk.WidgetPaintable.new(widget)
    for _ in range(20):  # a widget swapped a moment ago (e.g. GL → Cairo) can give no node yet
        w, h = widget.get_width(), widget.get_height()
        snapshot = Gtk.Snapshot()
        paintable.snapshot(snapshot, w, h)
        node = snapshot.to_node()
        if node is not None:
            break
        pump(.1)
    if node is None:
        import os
        if os.environ.get('GDK_BACKEND') == 'broadway':
            # Known: under Broadway a separate dialog (e.g. Settings) can stay without a render node
            # although it is mapped; the checks still run, only this picture is skipped (X11 takes it).
            print('SKIP screenshot %s: nothing rendered under Broadway' % path, flush=True)
            return w, h
        raise AssertionError('screenshot: %s rendered nothing (%dx%d)' % (type(widget).__name__, w, h))
    texture = widget.get_native().get_renderer().render_texture(node, None)
    texture.save_to_png(str(path))
    return w, h
