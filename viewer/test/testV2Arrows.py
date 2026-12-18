"""V2 arrows (stage 3, batch 2): Forces, Step − Initial, Final − Step and length, in GL and Cairo.

Synthetic 6-step vasprun.xml (from testVaspTools, plus finalpos): Cu, Cu fixed,
O moves down (z written with two decimals: 0.40, 0.40, 0.39, 0.39, 0.38, 0.38 c)
with known forces. Checks:
- p4vasp.arrow_data: available kinds; forces of a step and of the final structure
  (the last step); Step − Initial and Final − Step per atom; the nearest periodic image
  for an atom that crossed the cell boundary;
- 显示 › Structure frames › Arrows: the choices of the file, the arrows follow the shown
  frame and playback, length ×, the longest-arrow note, hidden atoms have none;
- an arrow is drawn (pixel color along the shaft) with the GL view and with Cairo.
Screenshots go to the folder given as the first argument.
"""
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4_or_skip('testV2Arrows')
from p4vasp import arrow_data  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix='p4v-v2-arrows-shots-'))
SHOTS.mkdir(parents=True, exist_ok=True)
ROOT = Path(__file__).resolve().parents[1]
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
src = (ROOT/'test'/'testVaspTools.py').read_text()
fixtures = {'__file__': str(ROOT/'test'/'testVaspTools.py')}
exec(src.split("class ")[0].split("def run(")[0], fixtures)
FORCES = [[(0., 0., 5.-i), (0., 0., 5.-i), (0., .3*.5**i, .4*.5**i)] for i in range(6)]
steps = ''.join(fixtures['step'](.40-.004*i, -10.-.5*(1-.5**i), ['%g %g %g' % f for f in FORCES[i]]) for i in range(6))
head = src[src.index("VASPRUN = '''")+len("VASPRUN = '''"):src.index("''' % (step(")]
work = Path(tempfile.mkdtemp(prefix='p4v-v2-arrows-')).resolve()
(work/'calc').mkdir()
vasprun = work/'calc'/'vasprun.xml'
final = '''<structure name="finalpos">
  <crystal><varray name="basis"><v>4.0 0.0 0.0</v><v>0.0 4.0 0.0</v><v>0.0 0.0 12.0</v></varray></crystal>
  <varray name="positions"><v>0.0 0.0 0.10</v><v>0.5 0.5 0.10</v><v>0.0 0.0 0.38</v></varray>
 </structure>'''
vasprun.write_text(head.replace(' %s\n %s\n', ' '+steps+'\n '+final+'\n'))


def check(condition, message):
    if not condition:
        print('FAIL:', message, flush=True)
        raise SystemExit(1)


def close(a, b, tolerance=1e-6):
    return all(abs(x-y) < tolerance for x, y in zip(a, b))


# ---- arrow_data without GTK -----------------------------------------------------------------
fake = {('initial', 0): dict(positions=[[.1, 0, 0], [0, 0, 1.]], cell=[[4, 0, 0], [0, 4, 0], [0, 0, 4]]),
        ('final', 0): dict(positions=[[3.9, 0, 0], [0, 0, 1.5]], cell=[[4, 0, 0], [0, 4, 0], [0, 0, 4]])}
document = dict(system=None, frames=[('initial', 'i', 1), ('final', 'f', 1)])
lookup = lambda d, key, step: fake[(key, 0)]  # noqa: E731
check(arrow_data.available(document) == ['from_initial', 'to_final'], 'kinds without forces')
moved = arrow_data.vectors(document, 'final', 0, 'from_initial', lookup)
check(close(moved[0], (-.2, 0, 0)) and close(moved[1], (0, 0, .5)), 'nearest image: %s' % moved)
check(close(arrow_data.vectors(document, 'initial', 0, 'to_final', lookup)[0], (-.2, 0, 0)), 'Final − Step')
check(arrow_data.vectors(document, 'initial', 0, 'forces', lookup) is None, 'no forces without vasprun.xml')
check(arrow_data.largest([(0, 0, 3), (4, 0, 0)], hidden={1}) == (3., 0), 'largest skips hidden atoms')

# ---- window ---------------------------------------------------------------------------------
app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 820)
pump(.4)
window.open_paths([str(vasprun)])
for _ in range(200):
    pump(.05)
    if window.loading == 0:
        break
pump(.6)
view = window.current_view()
check(view is not None and window.frame_box.get_visible(), 'trajectory controls hidden')
check(window.arrow_box.get_visible() and window.arrow_kinds == [None, 'forces', 'from_initial', 'to_final'],
      'arrow choices: %s' % window.arrow_kinds)
labels = [window.arrow_choice.get_model().get_string(i) for i in range(4)]
check(labels == ['无', '力', '步 - 初态', '末态 - 步'], 'labels %s' % labels)
check(view.arrows is None and not window.arrow_info.get_visible(), 'arrows off at first')

window.arrow_choice.set_selected(1)  # Forces
pump(.3)
check(view.arrow_kind == 'forces' and close(view.arrows[2], FORCES[0][2]), 'initial forces: %s' % view.arrows)
check('5' in window.arrow_info.get_text() and 'eV/Å' in window.arrow_info.get_text(), 'note: %r' % window.arrow_info.get_text())
window.show_frame('sequence', 3)
pump(.2)
check(close(view.arrows[2], FORCES[3][2]) and close(view.arrows[0], FORCES[3][0]), 'step 3 forces')
window.show_frame('final', 0)
pump(.2)
check(close(view.arrows[0], FORCES[5][0]), 'final structure shows the last step forces')

window.arrow_choice.set_selected(2)  # Step − Initial
window.show_frame('sequence', 5)
pump(.2)
check(close(view.arrows[2], (0, 0, (round(.40-.004*5, 2)-.40)*12.), 1e-4) and close(view.arrows[0], (0, 0, 0)), 'Step − Initial: %s' % view.arrows)
window.arrow_choice.set_selected(3)  # Final − Step
window.show_frame('sequence', 1)
pump(.2)
check(close(view.arrows[2], (0, 0, (.38-round(.40-.004, 2))*12.), 1e-4), 'Final − Step: %s' % view.arrows)  # step() writes z as %.2f

# Playback recomputes the arrows of each frame.
window.arrow_choice.set_selected(2)
window.show_frame('initial', 0)
window.toggle_play()  # from the initial structure: Play switches to the ionic steps
seen = set()
for _ in range(80):
    pump(.05)
    seen.add(round(view.arrows[2][2], 4))
    if len(seen) >= 3:
        break
window.toggle_play()
check(window.frame_choice.get_selected() == 2, 'frame list does not show the trajectory during playback')
check(len(seen) >= 3, 'arrows did not follow playback: %s' % seen)

# Drawn on screen, GL and Cairo; length × and hidden atoms.
window.arrow_choice.set_selected(1)
window.show_frame('sequence', 0)
window.arrow_spin.set_value(.3)
pump(.2)
check(abs(view.arrow_scale-.3) < 1e-9, 'length × not applied')
color = tuple(round(255*c) for c in view.arrow_colors()[0])
points = view.display_positions()
for renderer in ('gl', 'cairo'):
    view.use_renderer(renderer)
    pump(.6)
    path = SHOTS/('arrows_%s.png' % renderer)
    screenshot(view, path)
    from PIL import Image
    image = Image.open(path).convert('RGB')
    hits = 0
    for n, i in enumerate(view.indices):
        if i != 0:
            continue
        p = points[n]
        q = [p[j]+view.arrow_scale*view.arrows[i][j] for j in range(3)]
        (x, y, _), (a, b, _) = view.project(p), view.project(q)
        for t in (.3, .45, .6):
            px, py = int(round(x+(a-x)*t)), int(round(y+(b-y)*t))
            near = [image.getpixel((px+dx, py+dy)) for dx in (-1, 0, 1) for dy in (-1, 0, 1)
                    if 0 <= px+dx < image.width and 0 <= py+dy < image.height]
            if any(max(abs(u-v) for u, v in zip(pixel, color)) < 40 for pixel in near):
                hits += 1
    check(hits >= 2, 'no arrow drawn with %s (%d hits)' % (view.renderer, hits))
window.arrow_spin.set_value(1.)
pump(.3)
screenshot(window, SHOTS/'arrows_window.png')
view.set_selection([(0, 0, 0, 0), (1, 0, 0, 0)])
view.show_hide('hide')  # only O (force 0.5) is shown now
window.refresh_panel()
check(window.arrow_info.get_text() == '最长：0.5 eV/Å（原子 2）', 'hidden atoms counted: %r' % window.arrow_info.get_text())
view.show_hide('all')
window.arrow_choice.set_selected(0)
pump(.2)
check(view.arrows is None and view.arrow_kind is None, 'None turns arrows off')
print('V2 arrows: OK', flush=True)
app.quit()
pump(.2)
