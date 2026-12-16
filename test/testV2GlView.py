"""V2 OpenGL structure view (stage 3, batch 1): same picture and behaviour as the Cairo view.

Checks, under Xvfb (Mesa software GL; GTK picks OpenGL ES 3 there):
- a structure tab draws with GL by default, and the GL scene uses the Cairo projection
  (sphere centres equal ModeRenderer.project; sizes as atom_screen_radius);
- with bonds and cell off, every frontmost atom centre has the same color in GL and Cairo,
  orthographic and perspective;
- depth: cell edges through atom centres never cover the front of a sphere;
- picking and selection rings work in GL mode, hidden atoms are not drawn;
- the 显示 page switch moves every tab between GL and Cairo and is saved in
  general.json (HOME is a temporary folder);
- fallback (subprocess, and the whole run under Broadway, which has no GL): when GL cannot be set up the tab switches to Cairo by itself,
  the switch is disabled with the reason and a notice is shown once; later tabs use Cairo.
Screenshots go to the folder given as the first argument.
"""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

os.environ.setdefault('XDG_RUNTIME_DIR', os.environ.get('XDG_CACHE_HOME') or str(Path.home()/'.cache'))
HOME = Path(tempfile.mkdtemp(prefix='p4v-v2-gl-home-')).resolve()
os.environ['HOME'] = str(HOME)
os.environ.pop('P4VASP_V2_RENDERER', None)
from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app  # noqa: E402

gtk4_or_skip('testV2GlView')
from p4vasp.gtk4 import documents, gl_view  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402

FAIL = len(sys.argv) > 1 and sys.argv[1] == '--fail'
SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 and not FAIL else None
documents.recent_file = lambda: HOME/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-gl-'))
slab = work/'slab'/'POSCAR'
slab.parent.mkdir()
slab.write_text("""Cu CO
1.0
3.615 0 0
0 3.615 0
0 0 10.845
Cu C O
4 1 1
Selective dynamics
Direct
0 0 0 F F F
0 .5 .5 F F F
.5 0 .5 T T T
.5 .5 0 T T T
0 0 .40 T T T
0 0 .51 T T T
""")
cubic = work/'cubic'/'POSCAR'
cubic.parent.mkdir()
cubic.write_text('Cu\n1.0\n3 0 0\n0 3 0\n0 0 3\nCu\n1\nDirect\n0 0 0\n')
shot_dir = SHOTS or Path(tempfile.mkdtemp(prefix='p4v-v2-gl-shots-'))
shot_dir.mkdir(parents=True, exist_ok=True)


def check(condition, message):
    if not condition:
        print('FAIL:', message, flush=True)
        raise SystemExit(1)


def open_file(window, path):
    window.open_paths([str(path)])
    for _ in range(200):
        pump(.05)
        if window.loading == 0:
            break
    pump(.6)
    view = window.current_view()
    size = None
    for _ in range(60):
        if (view.get_width(), view.get_height()) == size:
            break
        size = (view.get_width(), view.get_height())
        pump(.1)
    return view


def capture(view, name):
    from PIL import Image
    pump(.5)
    path = shot_dir/name
    screenshot(view, path)
    return Image.open(path).convert('RGB')


def front_centres(view):
    """(atom, x, y) of displayed atoms whose centre no nearer sphere covers."""
    points = [view.project(p) for p in view.display_positions()]
    result = []
    for n, (x, y, z) in enumerate(points):
        i = view.indices[n]
        if i in view.hidden:
            continue
        covered = any(m != n and view.indices[m] not in view.hidden and zz > z
                      and (xx-x)**2+(yy-y)**2 < (view.atom_screen_radius(view.indices[m], zz)+2)**2
                      for m, (xx, yy, zz) in enumerate(points))
        if not covered and 3 < x < view.get_width()-3 and 3 < y < view.get_height()-3:
            result.append((i, x, y))
    return result


def mean(img, x, y):
    pixels = [img.getpixel((int(x)+dx, int(y)+dy)) for dx in (-1, 0, 1) for dy in (-1, 0, 1)]
    return tuple(sum(p[c] for p in pixels)/9 for c in range(3))


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 820)
pump(.4)

from p4vasp.gtk4 import Gdk  # noqa: E402
NO_GL = 'Broadway' in type(Gdk.Display.get_default()).__name__  # Broadway has no GL: automatic fallback
if FAIL or NO_GL:
    if FAIL:  # simulate a driver whose shaders do not compile: the tab must fall back to Cairo
        def broken(self):
            raise RuntimeError('test: shaders refused')
        gl_view.GLStructureArea._setup = broken
    view = open_file(window, cubic)
    for _ in range(40):
        pump(.05)
        if view.renderer == 'cairo':
            break
    check(view.renderer == 'cairo' and view.gl_area is None, 'tab did not fall back to Cairo: %s' % view.renderer)
    reason = 'shaders refused' if FAIL else ''
    check(gl_view.FAILURE and reason in gl_view.FAILURE, 'failure reason: %r' % gl_view.FAILURE)
    check(not window.gl_switch.get_sensitive() and not window.gl_switch.get_active(), 'switch should be off and disabled')
    check(gl_view.FAILURE in window.gl_row.get_subtitle(), 'reason not shown: %r' % window.gl_row.get_subtitle())
    check(getattr(window, '_gl_notice', False), 'no notice shown')
    img = capture(view, 'gl_fallback.png')
    (_, x, y), = front_centres(view)[:1]
    r, g, b = mean(img, x+2, y+2)
    check(r > g > b and r > 120, 'Cairo fallback did not draw the atom: %s' % ((r, g, b),))
    second = open_file(window, slab)
    check(second.renderer == 'cairo', 'a later tab tried GL again')
    from p4vasp import general_settings
    check('structure_renderer' not in general_settings.load(refresh=True), 'a fallback must not change the saved choice')
    print('V2 GL view fallback (%s): OK' % gl_view.FAILURE, flush=True)
    if NO_GL and not FAIL:
        print('V2 GL view: OK (no GL on this backend; fallback checked)', flush=True)
    app.quit()
    pump(.2)
    raise SystemExit(0)

# ---- GL by default -----------------------------------------------------------------------
view = open_file(window, slab)
check(view.renderer == 'gl' and view.gl_area is not None, 'GL is not the default renderer: %s' % view.renderer)
for _ in range(40):
    pump(.05)
    if view.gl_area.ready:
        break
check(view.gl_area.ready and gl_view.FAILURE is None, 'GL area not ready: %r' % gl_view.FAILURE)
check(window.gl_switch.get_active() and window.gl_switch.get_sensitive(), 'switch should be on')
print('GL context: %s, %d samples' % ('GLES' if view.gl_area.get_context().get_use_es() else 'GL', view.gl_area.samples), flush=True)

# The GL scene is the Cairo projection.
from p4vasp.gl_scene import scene_arrays  # noqa: E402
view.set_bonds_visible(True)   # off by default since 1.16.2; this part checks the bonds too
view.set_repeat_counts((2, 2, 1))
pump(.3)
for perspective in (False, True):
    view.set_perspective(perspective)
    scene = scene_arrays(view)
    expected = [(view.project(p), i) for p, i in zip(view.display_positions(), view.indices)]
    check(len(scene['spheres']) == len(expected), 'sphere count')
    for row, ((x, y, z), i) in zip(scene['spheres'], expected):
        check(abs(row[0]-x) < 1e-3 and abs(row[1]-y) < 1e-3 and abs(row[2]-z) < 1e-4, 'projection differs')
        check(abs(row[3]-view.atom_screen_radius(i, z)) < 1e-3, 'radius differs')
    check(len(scene['bonds']) == len(view.bonds), 'bond count')
    check(len(scene['cell']) == len(view.cell_edges), 'cell edge count')
view.set_perspective(False)

# Same colors as Cairo at every frontmost atom centre (bonds and cell off: Cairo paints them over spheres).
view.set_bonds_visible(False)
view.set_cell_visible(False)
worst = 0
for perspective in (False, True):
    view.set_perspective(perspective)
    view.use_renderer('gl')
    gl = capture(view, 'gl_%s.png' % ('persp' if perspective else 'ortho'))
    view.use_renderer('cairo')
    cairo_img = capture(view, 'cairo_%s.png' % ('persp' if perspective else 'ortho'))
    centres = front_centres(view)
    check(len(centres) >= 6, 'too few visible atoms: %d' % len(centres))
    for i, x, y in centres:
        if i in view.constrained:
            x += view.atom_screen_radius(i, 0)*.6  # beside the cross
        a, b = mean(gl, x, y), mean(cairo_img, x, y)
        worst = max(worst, max(abs(p-q) for p, q in zip(a, b)))
check(worst < 30, 'GL and Cairo colors differ by %d at an atom centre' % worst)
print('GL vs Cairo: largest color difference at atom centres %d/255' % worst, flush=True)
view.use_renderer('gl')
view.set_perspective(False)
view.set_bonds_visible(True)
view.set_cell_visible(True)
pump(.3)

# Picking and selection rings in GL mode; hidden atoms are not drawn.
view.set_selection([])
target = next(c for c in front_centres(view) if c[0] not in view.constrained)
check(view.toggle_at(target[1], target[2]) and target[0] in view.selected_atoms(), 'picking in GL mode')
img = capture(view, 'gl_selected.png')
from p4vasp.viewer_theme import palette  # noqa: E402
accent = tuple(255*c for c in palette()['accent'])
ring = view.atom_screen_radius(target[0], view.project(view.display_positions()[view.indices.index(target[0])])[2])+3
found = min(max(abs(p-q) for p, q in zip(img.getpixel((int(target[1]+dx*ring), int(target[2]+dy*ring))), accent))
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)))
check(found < 60, 'no selection ring drawn over the GL scene')
before = len(scene_arrays(view)['spheres'])
view.show_hide('hide')
check(len(scene_arrays(view)['spheres']) < before, 'hidden atom still in the GL scene')
view.show_hide('all')

# Depth: cell edges pass through the atom centres of a cubic crystal but stay inside the spheres.
cube = open_file(window, cubic)
cube.set_repeat_counts((2, 2, 2))
cube.set_sphere_size(1.2)
for perspective in (False, True):
    cube.set_perspective(perspective)
    img = capture(cube, 'gl_depth_%d.png' % perspective)
    for _, x, y in front_centres(cube):
        r, g, b = mean(img, x+3, y+3)
        check(r > g > b, 'a cell edge covers the front of an atom (perspective=%s): %s' % (perspective, (r, g, b)))

# 显示 › OpenGL view switches every tab and is remembered.
from p4vasp import general_settings  # noqa: E402
window.gl_switch.set_active(False)
pump(.3)
check(view.renderer == 'cairo' and cube.renderer == 'cairo', 'switch did not move every tab to Cairo')
check(general_settings.load(refresh=True).get('structure_renderer') == 'cairo', 'choice not saved')
third = open_file(window, work/'slab'/'POSCAR')  # already open: selects that tab
check(third is view, 'reopening selected another tab')
window.gl_switch.set_active(True)
pump(.5)
check(view.renderer == 'gl' and cube.renderer == 'gl', 'switch did not move every tab back to GL')
check(general_settings.load(refresh=True).get('structure_renderer') == 'gl', 'choice not saved')
capture(view, 'gl_final.png')
app.quit()
pump(.2)

# ---- fallback in a fresh process --------------------------------------------------------
result = subprocess.run([sys.executable, __file__, '--fail'], capture_output=True, text=True, timeout=240,
                        env=dict(os.environ, P4VASP_V2_SHOTS=str(shot_dir)))
lines = [line for line in result.stdout.splitlines() if 'OK' in line or 'FAIL' in line]
print('\n'.join(lines), flush=True)
check(result.returncode == 0 and any('fallback' in line and line.endswith(': OK') for line in lines),
      'fallback subprocess failed:\n%s\n%s' % (result.stdout[-2000:], result.stderr[-2000:]))
print('V2 GL view: OK', flush=True)
