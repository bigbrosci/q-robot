"""V2 (GTK4) phase 2, structure group batch 4: export PNG + replay script.

The camera taken from the Cairo view puts every atom where the view draws it
(orthographic, perspective, pan, zoom, repeats, hidden atoms); the dialog renders
a preview and a transparent PNG with the 1.x replay bundle (POSCAR snapshot,
view preset, script); replaying the preset with `p4v` gives the same picture.

Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 export image')
try:
    import cairo  # noqa: F401
    import numpy  # noqa: F401
except ImportError as error:
    print('V2 export image: SKIP (%s)' % error)
    raise SystemExit(0)
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.structure_view import VIEWS  # noqa: E402
from p4vasp import view_export  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-export-'))
poscar = work/'slab'/'POSCAR'
poscar.parent.mkdir()
poscar.write_text("""Cu slab with O
1.0
3.6 0 0
0.5 3.6 0
0 0 12
Cu O
3 1
Direct
0 0 0
0.5 0.5 0
0.98 0.2 0.3
0.5 0.5 0.4
""")


def wait(condition, seconds=60):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if condition():
            return True
    return False


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1200, 800)
pump(.3)
assert window.export_image() is None, 'no structure: nothing to export'
window.open_paths([str(poscar)])
assert wait(lambda: window.loading == 0)
pump(.3)
view = window.current_view()
assert wait(lambda: view.get_width() > 100 and view.get_height() > 100), 'view allocated'
assert window.export_image_button.get_sensitive()


def check(label):
    state, base, display = view_export.view_state(view)
    size = (view.get_width(), view.get_height())
    rendered = sorted(view_export.screen_points(state, size))
    shown = sorted(view.project(p)[:2] for i, p in zip(view.indices, view.display_positions()) if i not in view.hidden)
    assert len(rendered) == len(shown), label
    error = max(abs(a-b) for p, q in zip(rendered, shown) for a, b in zip(p, q))
    assert error < 1e-6, (label, error)
    return state, display


check('default view')
view.zoom *= 1.7
view.pan = (40., -25., 0.)
view.rotation = VIEWS['front']
check('zoom, pan, front view')
view.set_repeat_counts([3, 2, 1])
view.pan = (13., 7., 0.)
check('repeats')
view.set_perspective(True)
state, _ = check('perspective')
assert state['camera']['perspective'] and state['camera']['focal_distance'] > 0
view.hidden = {0}
state, display = check('hidden atom')
assert display == dict(repeat=[3, 2, 1], hidden=[0]) and len(state['scene'][1]) == 18
camera = state['camera']
depths = [sum(r*x for r, x in zip(camera['matrix'][2][:3], p))*camera['zoom']+camera['matrix'][2][3]
          for p in state['scene'][1]]
assert max(abs(z) for z in depths) < 30, 'inside the renderer depth range'
print('PASS camera from the view: ortho / perspective / pan / zoom / repeats / hidden atoms match to 1e-6 px')

# Dialog: preview, then PNG + replay bundle.
view.set_perspective(False)
view.set_view('default')
view.hidden = set()
view.set_repeat_counts([2, 2, 1])
dialog = window.export_image()
pump(.3)
assert wait(lambda: not dialog.busy), 'preview rendered'
assert dialog.preview.get_paintable() is not None, dialog.status.get_text()
shot(window, 'v2-export-dialog.png')
target = work/'out'/'slab.png'
target.parent.mkdir()
assert dialog.export(str(work/'out'/'slab'))
assert wait(lambda: not dialog.busy)
assert target.is_file(), dialog.status.get_text()
companions = [Path(str(target)+'.POSCAR'), Path(str(target)+'.view.json'), target.parent/'command_for_slab.sh']
assert all(p.is_file() for p in companions), [p for p in companions if not p.exists()]
command = dialog.command.get_text()
assert '--preset' in command and str(target) in command and dialog.copy_button.get_sensitive()
import cairo  # noqa: E402
image = cairo.ImageSurface.create_from_png(str(target))
width, height = image.get_width(), image.get_height()
assert width == 800 and abs(height-800*view.get_height()/view.get_width()) <= 1, (width, height)
pixels = bytes(image.get_data())
alpha = pixels[3::4]
assert min(alpha) == 0 and max(alpha) == 255, 'transparent background with opaque atoms'
print('PASS dialog: preview, PNG (size from the view, transparent) and replay bundle')

# Replay the preset with the command-line renderer: same picture.
from p4vasp.render_cli import main as render_main  # noqa: E402
replay = work/'out'/'replay.png'
assert render_main([str(companions[0]), '-o', str(replay), '--preset', str(companions[1])]) == 0
again = cairo.ImageSurface.create_from_png(str(replay))
assert (again.get_width(), again.get_height()) == (width, height)
assert bytes(again.get_data()) == pixels, 'replay differs from the export'
print('PASS replaying view.json + POSCAR gives the identical PNG')
dialog.force_close()
pump(.2)
print('V2 export image: OK')
