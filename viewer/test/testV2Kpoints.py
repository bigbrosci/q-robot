"""V2 k-points and Brillouin zone (stage 3, 1.x View k-points merged into the GL view).

Pure checks of p4vasp.brillouin: zone faces / vertices / volume of sc, fcc, bcc,
hexagonal and a triclinic cell; folding into the first zone; KPOINTS meshes, line
mode and explicit lists; reading IBZKPT and KPOINTS beside a POSCAR.
Window: 分析 › k-points and Brillouin zone on an fcc POSCAR with IBZKPT and a
line-mode KPOINTS: summary, the tab with Γ, k-points and path, labels, picking a
point with Space, options (no k-points, no folding, lattice points), GL and Cairo
pixels of the red zone edges, saving a PNG. Screenshots go to the first argument.
"""
from pathlib import Path
import sys
import tempfile

import numpy as np

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4_or_skip('testV2Kpoints')
from p4vasp import brillouin  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.reciprocal_view import ReciprocalTab  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix='p4v-v2-kp-shots-'))
SHOTS.mkdir(parents=True, exist_ok=True)
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'


def check(condition, message):
    if not condition:
        print('FAIL:', message, flush=True)
        raise SystemExit(1)


def zone_volume(shape):
    total = 0.
    for face in shape['faces']:
        p = shape['vertices'][face]
        for i in range(1, len(p)-1):
            total += abs(np.dot(p[0], np.cross(p[i], p[i+1])))/6
    return total


# ---- brillouin without GTK -------------------------------------------------------------------
a = 4.
cells = dict(sc=(np.eye(3)*a, 6, 8), fcc=(np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]])*a, 14, 24),
             bcc=(np.array([[-.5, .5, .5], [.5, -.5, .5], [.5, .5, -.5]])*a, 12, 14),
             hex=(np.array([[1, 0, 0], [-.5, 3**.5/2, 0], [0, 0, 1.6]])*3, 8, 12),
             triclinic=(np.array([[3, 0, 0], [1.1, 4, 0], [.7, .9, 5.3]]), 14, 24))
for name, (cell, faces, vertices) in cells.items():
    basis = brillouin.reciprocal(cell)
    check(np.allclose(basis @ cell.T, 2*np.pi*np.eye(3)), '%s: b·a = 2π' % name)
    shape = brillouin.zone(basis)
    check((len(shape['faces']), len(shape['vertices'])) == (faces, vertices),
          '%s zone: %d faces, %d vertices' % (name, len(shape['faces']), len(shape['vertices'])))
    check(abs(zone_volume(shape)/abs(np.linalg.det(basis))-1) < 1e-9, '%s zone volume' % name)
    check(len(shape['edges']) == len(shape['faces'])+len(shape['vertices'])-2, '%s Euler' % name)
basis = brillouin.reciprocal(np.eye(3)*a)
folded = brillouin.fold(brillouin.cartesian([[.9, .1, -.7], [.5, 0, 0], [2.2, 0, 0]], basis), basis)/(2*np.pi/a)
check(np.allclose(folded, [[-.1, .1, .3], [.5, 0, 0], [.2, 0, 0]]), 'fold %s' % folded.tolist())
gamma = brillouin.parse_kpoints('x\n0\nGamma\n3 3 1\n0 0 0\n')
check(gamma['kind'] == 'mesh' and len(gamma['points']) == 9 and [0, 0, 0] in gamma['points'].tolist(), 'Γ mesh')
mp = brillouin.parse_kpoints('x\n0\nMonkhorst-Pack\n2 2 2\n')
check(len(mp['points']) == 8 and np.allclose(np.abs(mp['points']), .25), 'Monkhorst-Pack 2×2×2 is shifted off Γ')
line = brillouin.parse_kpoints('x\n10\nLine-mode\nrec\n0 0 0 ! \\Gamma\n.5 0 .5 ! X\n\n.5 0 .5 ! X\n.5 .25 .75 ! W\n')
check(line['kind'] == 'line' and [s[2:] for s in line['path']] == [('Γ', 'X'), ('X', 'W')] and len(line['points']) == 20, 'line mode')
check(brillouin.parse_kpoints('x\n0\nAuto\n20\n')['kind'] == 'unsupported', 'fully automatic is unsupported')

work = Path(tempfile.mkdtemp(prefix='p4v-v2-kp-')).resolve()
(work/'POSCAR').write_text('Cu fcc\n%g\n0 .5 .5\n.5 0 .5\n.5 .5 0\nCu\n1\nDirect\n0 0 0\n' % 3.6)
ibz = [(0, 0, 0, 1), (.25, 0, 0, 8), (.5, 0, 0, 4), (.25, .25, 0, 6), (.5, .25, 0, 24), (-.25, .25, 0, 12),
       (.5, .5, 0, 3), (-.25, .5, .25, 6), (.75, .75, 0, 1)]  # the last one lies outside the first zone
(work/'IBZKPT').write_text('Automatically generated mesh\n%d\nReciprocal lattice\n' % len(ibz) +
                           ''.join('%g %g %g %g\n' % k for k in ibz))
(work/'KPOINTS').write_text('fcc path\n20\nLine-mode\nreciprocal\n0 0 0 ! G\n.5 0 .5 ! X\n\n.5 0 .5 ! X\n.5 .25 .75 ! W\n\n'
                            '.5 .25 .75 ! W\n.5 .5 .5 ! L\n')
document = documents.load(str(work/'POSCAR'))
data = brillouin.read(document)
check(data['source'] == 'IBZKPT' and len(data['points']) == len(ibz) and data['weights'][4] == 24, 'IBZKPT read')
check([s[2:] for s in data['band_path']] == [('Γ', 'X'), ('X', 'W'), ('W', 'L')], 'band path %s' % data['band_path'])
scene = brillouin.scene(data)
check(scene['kinds'].count('kpoint') == len(ibz) and scene['kinds'].count('special') == 4, 'scene points %s' % scene['kinds'])
check(len(scene['bonds']) == 3 and len(scene['edges']) == 36, 'path and fcc zone edges')
radius = max(np.linalg.norm(p) for p in scene['positions'])
check(radius <= brillouin.ZONE_RADIUS*(1+1e-9), 'folded points inside the zone (%.3f)' % radius)
special = {text for index, text in scene['labels']}
check(special == {'Γ', 'X', 'W', 'L'}, 'labels %s' % special)
x_point = [p for p, info in zip(scene['positions'], scene['info']) if info.startswith('X ')][0]
check(abs(np.linalg.norm(x_point)/scene['scale']-2*np.pi/3.6) < 1e-9, 'X at 2π/a')
primitive = np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]])*3.6
phonon = dict(data, primitive=primitive, phonon_path=[(np.zeros(3), np.array([.5, .5, 0.]), 'Γ', 'X')])
scene = brillouin.scene(phonon, cell='primitive', path='phonon')
check(len(scene['bonds']) == 1 and {t for _, t in scene['labels']} == {'Γ', 'X'}, 'phonon path in the primitive zone')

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
panel = window.analysis_panel
window.select_section('analysis')
pump(.3)
check('IBZKPT' in panel.rows['kpoints'].get_subtitle(), 'entry hint %r' % panel.rows['kpoints'].get_subtitle())
panel.show('kpoints')
page = panel.reciprocal_page
for _ in range(100):
    pump(.05)
    if page.data is not None:
        break
check(page.data is not None, 'page did not read the k-points')
text = page.summary.get_text()
check('9 ' in text and 'IBZKPT' in text and '14' in text, 'summary %r' % text)
check('Γ – X – W – L' in text, 'path in summary %r' % text)
check(not page.cell_choice.get_sensitive(), 'primitive cell offered without vasprun.xml')
page.draw_button.emit('clicked')
pump(.6)
page_widget = window.tabs.get_selected_page().get_child()
check(isinstance(page_widget, ReciprocalTab), 'tab not opened: %r' % page_widget)
tab = page_widget
view = tab.view
check(window.current_view() is None, 'structure panels must not treat the zone tab as a structure')
check(window.analysis_document() is page.document, 'analysis document follows the zone tab')


def red_pixels(image):
    pixels = np.asarray(image.convert('RGB'), dtype=int)
    r, g, b = pixels[..., 0], pixels[..., 1], pixels[..., 2]
    return int(((r > 150) & (g < 120) & (b < 120)).sum())


def green_pixels(image):
    pixels = np.asarray(image.convert('RGB'), dtype=int)
    r, g, b = pixels[..., 0], pixels[..., 1], pixels[..., 2]
    return int(((g > r+40) & (g > b+30)).sum())


def shot(name):
    from PIL import Image
    pump(.5)
    screenshot(view, SHOTS/name)
    return Image.open(SHOTS/name)


counts = {}
for renderer in ('gl', 'cairo'):
    used = view.use_renderer(renderer)
    image = shot('kpoints_%s.png' % renderer)
    counts[renderer] = (used, red_pixels(image), green_pixels(image))
for renderer, (used, red, green) in counts.items():
    check(red > 300 and green > 100, '%s: zone %d, k-points %d red/green pixels' % (renderer, red, green))
print('zone / k-point pixels: %s' % counts, flush=True)
view.use_renderer('gl')

# Space on the X point names it.
index = [i for i, info in enumerate(view.scene['info']) if info.startswith('X ')][0]
x, y, _ = view.project(view.positions[index])
view.pointer = (x, y)
view.toggle_at(x, y)
pump(.2)
check(tab.status.get_text().startswith('X (0.5, 0, 0.5)'), 'picked %r' % tab.status.get_text())

page.switches['lattice'].set_active(True)
pump(.3)
check(view.scene['kinds'].count('lattice') == 26, 'lattice points')
check(view.selected_atoms() == [], 'selection cleared when the scene changes')
page.switches['kpoints'].set_active(False)
pump(.3)
check(view.scene['kinds'].count('kpoint') == 0, 'k-points off')
page.switches['kpoints'].set_active(True)
page.switches['lattice'].set_active(False)
page.switches['folded'].set_active(False)
pump(.3)
radius = max(np.linalg.norm(p) for p, k in zip(view.positions, view.scene['kinds']) if k == 'kpoint')
check(radius > brillouin.ZONE_RADIUS, 'unfolded IBZKPT points reach outside the zone')
page.switches['folded'].set_active(True)
page.path_choice.set_selected(2)
pump(.3)
check(not view.bonds and not view.scene['labels'], 'path off')
page.path_choice.set_selected(0)
pump(.3)
image = shot('kpoints_final.png')
target = SHOTS/'saved_zone.png'
check(tab.save_to(str(target)) and target.stat().st_size > 1000, 'saved PNG')
screenshot(window, SHOTS/'kpoints_window.png')
print('V2 k-points: OK', flush=True)
app.quit()
