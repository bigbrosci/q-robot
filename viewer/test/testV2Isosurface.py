"""V2 isosurfaces (stage 3, batch 3): 显示 › Isosurface, in GL and Cairo.

Synthetic files in one folder: POSCAR (one Cu atom at the origin, 6 Å cubic
cell), CHGCAR (a Gaussian blob at the cell centre), LOCPOT (a positive blob and
a negative one) and CHGCAR_copy (same as CHGCAR, for subtraction). Checks:
- p4vasp.iso_mesh: radius and area of a Gaussian blob's surface, downsampling by
  averaging (lowered to a divisor), the negative surface, subtraction;
- the panel: files found next to the structure, default level = average, Min / Avg /
  Max, typed level, downsampling 111 / 222, subtracting a file, negative surface and
  points switches, a bad file, per-tab settings, repeats draw one surface per cell;
- pixels: the blue surface (and the red one for LOCPOT) appear where the blob
  projects, with the GL view and with Cairo.
Screenshots go to the folder given as the first argument.
"""
from pathlib import Path
import sys
import tempfile

import numpy as np

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4_or_skip('testV2Isosurface')
from p4vasp import iso_mesh  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix='p4v-v2-iso-shots-'))
SHOTS.mkdir(parents=True, exist_ok=True)
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
A, N = 6., 24
HEADER = 'Cu\n1.0\n%g 0 0\n0 %g 0\n0 0 %g\nCu\n1\nDirect\n0 0 0\n' % (A, A, A)


def check(condition, message):
    if not condition:
        print('FAIL:', message, flush=True)
        raise SystemExit(1)


def blob(centre, width=.8):
    """Gaussian on the periodic grid (nearest image), values indexed [x, y, z]."""
    grid = np.indices((N, N, N)).transpose(1, 2, 3, 0)/N
    delta = grid-np.asarray(centre)
    delta -= np.round(delta)
    r2 = ((delta*A)**2).sum(axis=3)
    return np.exp(-r2/(2*width**2))


def write(path, values):
    flat = values.transpose(2, 1, 0).ravel()  # x fastest, as VASP
    rows = [' '.join('%.6e' % v for v in flat[i:i+5]) for i in range(0, len(flat), 5)]
    path.write_text(HEADER+'\n%d %d %d\n' % (N, N, N)+'\n'.join(rows)+'\n')


work = Path(tempfile.mkdtemp(prefix='p4v-v2-iso-')).resolve()
(work/'POSCAR').write_text(HEADER)
charge = blob((.5, .5, .5))
write(work/'CHGCAR', charge)
write(work/'CHGCAR_copy', charge)
write(work/'LOCPOT', blob((.5, .5, .25))-blob((.5, .5, .75)))
(work/'BROKEN').write_text('not a volumetric file\n')

# ---- iso_mesh without GTK -------------------------------------------------------------------
lattice = np.diag([A, A, A])
level = np.exp(-1.2**2/(2*.8**2))  # radius 1.2 Å
positions, normals = iso_mesh.triangles(charge, lattice, level)
radius = np.linalg.norm(positions-A/2, axis=1)
check(abs(radius.mean()-1.2) < .03, 'blob radius %.3f' % radius.mean())
triangles = positions.reshape(-1, 3, 3)
area = np.linalg.norm(np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0]), axis=1).sum()/2
check(abs(area/(4*np.pi*1.2**2)-1) < .03, 'blob area %.3f' % area)
check(((normals*(positions-A/2)).sum(axis=1) < 0).all(), 'normals follow the gradient (inward for a blob)')
small, used = iso_mesh.downsample(charge, (5, 2, 1))
check(used == (4, 2, 1) and small.shape == (6, 12, 24) and abs(small.mean()-charge.mean()) < 1e-6, 'downsample %s' % (used,))
volume = iso_mesh.load(work/'LOCPOT', factors=(1, 1, 1))
both = iso_mesh.mesh(volume, .3)
check(len(both['positive'][0]) and len(both['negative'][0]), 'LOCPOT has both surfaces')
check(np.allclose(both['positive'][0].mean(axis=0), (3, 3, 1.5), atol=.05) and
      np.allclose(both['negative'][0].mean(axis=0), (3, 3, 4.5), atol=.05), 'surfaces in the wrong place')
zero = iso_mesh.load(work/'CHGCAR', subtract=work/'CHGCAR_copy')
check(zero['maximum'] == 0 and zero['minimum'] == 0, 'subtraction')

# ---- window ---------------------------------------------------------------------------------
app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 820)
pump(.4)
window.open_paths([str(work/'POSCAR')])
for _ in range(200):
    pump(.05)
    if window.loading == 0:
        break
pump(.6)
view = window.current_view()
panel = window.iso_panel
names = [panel.source_choice.get_model().get_string(i) for i in range(panel.source_choice.get_model().get_n_items())]
check(names == ['无', 'CHGCAR', 'LOCPOT'], 'files offered: %s' % names)
check(not panel.level_entry.get_sensitive(), 'level controls on without a file')


def wait_mesh():
    for _ in range(200):
        pump(.05)
        if not panel.busy:
            break
    pump(.3)


def blue_pixels(image, colors=((99, 195, 255),), box=None):
    """How many pixels are near a surface color (any shade of it)."""
    pixels = np.asarray(image.convert('RGB'), dtype=float)
    if box:
        x0, y0, x1, y1 = box
        pixels = pixels[y0:y1, x0:x1]
    total = 0
    for color in colors:
        c = np.asarray(color, dtype=float)/255
        brightness = pixels.sum(axis=2, keepdims=True)/max(c.sum(), 1e-6)/255
        total += int((np.abs(pixels/255-c*brightness).max(axis=2) < .06).sum())
    return total


def shot(name):
    from PIL import Image
    pump(.5)
    path = SHOTS/name
    screenshot(view, path)
    return Image.open(path)


def blob_box(fraction=(.5, .5, .5), shift=(0, 0, 0), half=25):
    x, y, _ = view.project([A*f+s for f, s in zip(fraction, shift)])
    return (int(x)-half, int(y)-half, int(x)+half, int(y)+half)


panel.source_choice.set_selected(1)  # CHGCAR
wait_mesh()
check(view.iso_mesh is not None and len(view.iso_mesh['positive'][0]) > 0, 'no isosurface')
check(abs(view.iso['level']-charge.reshape(12, 2, 12, 2, 12, 2).mean(axis=(1, 3, 5)).mean()) < 1e-6, 'default level is not the average')
check(view.iso_volume['grid'] == (12, 12, 12), 'default downsampling 2: %s' % (view.iso_volume['grid'],))
check(panel.status.get_text().startswith('%d ' % (len(view.iso_mesh['positive'][0])//3)), 'status %r' % panel.status.get_text())
panel.level_entry.set_text('%.12g' % level)
panel.level_entry.emit('activate')
wait_mesh()
check(abs(view.iso_mesh['level']-level) < 1e-9, 'typed level not applied')
panel.set_factors((1, 1, 1))
wait_mesh()
check(view.iso_volume['grid'] == (24, 24, 24) and abs(view.iso_mesh['level']-level) < 1e-9, '111 keeps the level')
radius = np.linalg.norm(view.iso_mesh['positive'][0]-A/2, axis=1).mean()
check(abs(radius-1.2) < .05, 'surface radius in the view %.3f' % radius)
counts = {}
for renderer in ('gl', 'cairo'):
    view.use_renderer(renderer)
    image = shot('iso_%s.png' % renderer)
    counts[renderer] = blue_pixels(image, box=blob_box())
check(counts['gl'] > 400 and counts['cairo'] > 400, 'surface not drawn: %s' % counts)
print('blue pixels at the blob: GL %(gl)d, Cairo %(cairo)d' % counts, flush=True)
view.use_renderer('gl')

panel.level_from('maximum')
wait_mesh()
check(len(view.iso_mesh['positive'][0]) < 30, 'level max should leave (almost) nothing')
panel.level_from('average')
wait_mesh()

# Repeats: one surface per displayed cell.
window.repeat_spins[0].set_value(2)
pump(.4)
check(len(view.image_shifts()) == 2, 'image shifts')
image = shot('iso_repeat.png')
check(blue_pixels(image, box=blob_box(shift=(A, 0, 0), half=12)) > 50, 'no surface in the repeated cell')
window.repeat_spins[0].set_value(1)
pump(.3)

# LOCPOT: positive (blue) and negative (red) surfaces; points; negative off.
panel.source_choice.set_selected(2)
wait_mesh()
panel.level_entry.set_text('0.3')
panel.level_entry.emit('activate')
wait_mesh()
check(view.iso_mesh['negative'] is not None and len(view.iso_mesh['negative'][0]), 'no negative surface')
red = ((198, 29, 72),)
for renderer in ('gl', 'cairo'):
    view.use_renderer(renderer)
    image = shot('iso_locpot_%s.png' % renderer)
    check(blue_pixels(image, red, blob_box((.5, .5, .75))) > 200, 'red surface not drawn (%s)' % renderer)
    check(blue_pixels(image, box=blob_box((.5, .5, .25))) > 200, 'blue surface not drawn (%s)' % renderer)
view.use_renderer('gl')
panel.points_switch.set_active(True)
pump(.2)
check(view.iso_mesh['points'], 'points not set')
image = shot('iso_points_gl.png')
check(0 < blue_pixels(image, box=blob_box((.5, .5, .25))) < counts['gl'], 'points mode')
panel.points_switch.set_active(False)
panel.negative_switch.set_active(False)
wait_mesh()
check(view.iso_mesh['negative'] is None, 'negative surface still shown')

# Subtracting the same file leaves nothing; clearing restores it.
panel.source_choice.set_selected(1)
wait_mesh()
panel.use_file('subtract', str(work/'CHGCAR_copy'))
wait_mesh()
check(view.iso_volume['maximum'] == 0 and panel.subtract_label.get_text() == 'CHGCAR_copy', 'subtraction in the panel')
panel.change(subtract=None, reload=True)
wait_mesh()
check(view.iso_volume['maximum'] > .9, 'clearing the subtraction')

# A bad file: notice, isosurface off.
panel.use_file('source', str(work/'BROKEN'))
wait_mesh()
check(view.iso['source'] is None and view.iso_mesh is None and panel.source_choice.get_selected() == 0, 'bad file')

# Settings are per tab.
panel.source_choice.set_selected(1)
wait_mesh()
window.open_paths([str(work/'CHGCAR')])  # another tab (the CHGCAR's own structure)
for _ in range(200):
    pump(.05)
    if window.loading == 0:
        break
pump(.5)
other = window.current_view()
check(other is not view and other.iso_mesh is None and panel.source_choice.get_selected() == 0, 'new tab inherited the isosurface')
window.tabs.set_selected_page(window.tabs.get_page(view))
pump(.3)
check(panel.source_choice.get_selected() == 1 and view.iso_mesh is not None, 'first tab lost its isosurface')
print('V2 isosurface: OK', flush=True)
app.quit()
pump(.2)
