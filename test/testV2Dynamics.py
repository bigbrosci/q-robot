"""V2 (GTK4) phase 2, 分析 group, batch 6: phonon dispersion (with the k-point path table) and VAC.

Phonons: spring-model crystals (phonon_fixtures) written as vasprun.xml with a
primitive cell and force constants. Checks: the monatomic chain branch equals
√(2k/m·(1−cos 2πq)); a two-atom cell equals the 1.x PhononsCalculation (3×3×3
supercell: same order; 2×2×2 with equal shortest vectors: same values); DYNA read
(reciprocal and Cartesian), write in the 1.x format, path points, distances and
X|U labels; units. VAC: a synthetic MD run (one atom oscillating with a 20-step
period, one drifting through the cell face, one at rest). Checks: vac_data equal
to the 1.x VACApplet functions (run in a GTK3 process when a display is there),
nearest-image velocities, spectrum peak at 1/(20·POTIM). Pages: entry hints,
path table (from DYNA, add, remove, bad number), draw, units, save DYNA, VAC /
spectrum, selected atoms, window, smoothing, limit, skip and reload, and the
messages for a vasprun.xml without force constants. Under Broadway or Xvfb only.
Optional argv[1]: screenshot folder.
"""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 analysis: phonon dispersion and VAC')
import numpy as np  # noqa: E402
from phonon_fixtures import phonon_calculation  # noqa: E402
from p4vasp import phonon_data, vac_data  # noqa: E402
from p4vasp.SystemPM import XMLSystemPM  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.plot_view import PlotTab  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-dynamics-')).resolve()
DYNA = "path\nhead\nReciprocal\n11\n'G'  0.0\n0 0 0\n0.5 0 0\n'X'  0.0\n0.5 0 0\n0.5 0.5 0.5\n'R'  0.0\n"
mono, _ = phonon_calculation(work/'mono', dyna=DYNA)
pair, _ = phonon_calculation(work/'pair', basis=((0, 0, 0), (.5, 0, 0)), symbols=('Na', 'Cl'),
                             masses=(22.99, 35.45), cutoff=3.01, repeat=3)
bcc, _ = phonon_calculation(work/'bcc', basis=((0, 0, 0), (.5, .5, .5)), symbols=('Na', 'Cl'),
                            masses=(22.99, 35.45), cutoff=2.7, repeat=2)
K, MASS = 1.0, 26.98

# ---- an MD run --------------------------------------------------------------------
STEPS, PERIOD, CELL = 120, 20, 5.0


def md_positions(step):
    oscillating = (0.5+0.04*math.cos(2*math.pi*step/PERIOD), 0.5, 0.5)
    drifting = (0.2, 0.2, (0.9+0.01*step) % 1.)  # through the face z = 1 at step 10
    return [oscillating, drifting, (0.1, 0.7, 0.3)]


def md_run(folder, potim=1.0):
    folder.mkdir(parents=True, exist_ok=True)
    atominfo = ('<atominfo><atoms>3</atoms><types>1</types><array name="atoms"><set>%s</set></array>'
                '<array name="atomtypes"><dimension dim="1">type</dimension><field type="int">atomspertype</field>'
                '<field type="string">element</field><field>mass</field><field>valence</field>'
                '<field type="string">pseudopotential</field><set><rc><c>3</c><c>Ar</c><c>39.95</c><c>8</c>'
                '<c>PAW Ar</c></rc></set></array></atominfo>' % ('<rc><c>Ar</c><c>1</c></rc>'*3))
    crystal = '<crystal><varray name="basis"><v>5 0 0</v><v>0 5 0</v><v>0 0 5</v></varray></crystal>'

    def structure(step, name=''):
        return '<structure%s>%s<varray name="positions">%s</varray></structure>' % (
            ' name="%s"' % name if name else '', crystal,
            ''.join('<v>%.10f %.10f %.10f</v>' % p for p in md_positions(step)))
    calculations = ''.join('<calculation>%s<energy><i name="e_fr_energy">%g</i></energy></calculation>'
                           % (structure(s), -1.-1e-3*s) for s in range(STEPS))
    (folder/'vasprun.xml').write_text(
        '<modeling><generator><i name="version" type="string">6.4</i></generator>'
        '<incar><i name="SYSTEM" type="string">MD</i></incar>'
        '<parameters><i name="POTIM">%g</i><i name="IBRION" type="int">0</i></parameters>%s%s%s%s</modeling>'
        % (potim, atominfo, structure(0, 'initialpos'), calculations, structure(STEPS-1, 'finalpos')))
    (folder/'POSCAR').write_text('md\n1.0\n 5 0 0\n 0 5 0\n 0 0 5\n Ar\n 3\nDirect\n' +
                                 ''.join(' %.10f %.10f %.10f\n' % p for p in md_positions(0)))
    return folder


md = md_run(work/'md')


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def wait(condition, seconds=20):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if condition():
            return True
    return False


# ---- phonon_data without GTK ------------------------------------------------------
data = phonon_data.read(XMLSystemPM(str(mono/'vasprun.xml')))
assert data['masses'] == [26.98] and data['symbols'] == ['Al'] and data['force_constants'].shape == (1, 27, 3, 3)
model = phonon_data.Model(data)
qs = [(q, 0., 0.) for q in np.linspace(0, .5, 6)]
omega = np.array(model.frequencies(qs))
expected = [math.sqrt(2*K/MASS*(1-math.cos(2*math.pi*q))) for q, _, _ in qs]
assert np.abs(np.sort(omega, axis=1)[:, 2]-expected).max() < 1e-9 and np.abs(np.sort(omega, axis=1)[:, :2]).max() < 1e-9
from p4vasp.PhononsCalculation import PhononsCalculation  # noqa: E402
from p4vasp.matrix import Vector  # noqa: E402
for folder, ordered in ((pair, True), (bcc, False)):
    system = XMLSystemPM(str(folder/'vasprun.xml'))
    primitive = system.PRIMITIVE_STRUCTURE
    masses = [primitive.getRecordForAtom(i)['mass'] for i in range(len(primitive))]
    path = [Vector(float(q), float(q*.5), 0.) for q in np.linspace(0, .5, 7)]
    old = np.array(list(PhononsCalculation(primitive, system.INITIAL_STRUCTURE, system.FORCE_CONSTANTS,
                                           masses).calcPhononFrequencies(path)))
    new = np.array(phonon_data.Model(phonon_data.read(XMLSystemPM(str(folder/'vasprun.xml')))).frequencies(
        [tuple(p) for p in path]))
    assert np.abs(np.sort(old, 1)-np.sort(new, 1)).max() < 1e-7, folder
    if ordered:
        assert np.abs(old-new).max() < 1e-7, "same band order as 1.x"
dyna = phonon_data.read_dyna(str(mono/'DYNA'))
assert dyna['size'] == 11 and [s[0] for s in dyna['segments']] == ['G', 'X'] and dyna['segments'][-1][2] == 'R'
assert dyna['segments'][0][2] == 'X' and dyna['segments'][1][3] == (.5, .5, .5)
points, distance, ticks = phonon_data.path_points(dyna, np.eye(3)*3.)
assert len(points) == 22 and abs(distance[10]-0.5/3) < 1e-12 and abs(distance[-1]-(0.5+math.sqrt(.5))/3) < 1e-12
assert [label for _, label in ticks] == ['Γ', 'X', 'R'], ticks
jump = dict(dyna, segments=[['G', (0, 0, 0), 'X', (.5, 0, 0)], ['U', (.5, .5, 0), 'G', (0, 0, 0)]])
assert [label for _, label in phonon_data.path_points(jump, np.eye(3))[2]] == ['Γ', 'X|U', 'Γ']
phonon_data.write_dyna(work/'DYNA.out', dyna)
again = phonon_data.read_dyna(str(work/'DYNA.out'))
assert again['segments'] == dyna['segments'] and again['size'] == 11
(work/'cart').mkdir()
(work/'cart'/'DYNA').write_text("c\nh\nCartesian\n5\n'G' 0.0\n0 0 0\n0.25 0 0\n'X' 0.0\n")
assert phonon_data.read_dyna(str(work/'cart'/'DYNA'), np.eye(3)*2.)['segments'][0][3] == (0.5, 0., 0.)
assert dict((key, factor) for key, _, factor in phonon_data.UNITS)['cm-1'] == phonon_data.THZ*33.35641
try:
    phonon_data.read(XMLSystemPM(str(md/'vasprun.xml')))
    raise AssertionError('no primitive cell')
except ValueError as error:
    assert 'primitive_cell' in str(error)
print('PASS phonon data: spring chain analytic, equal to 1.x PhononsCalculation, DYNA read / write / Cartesian, path')

# ---- vac_data without GTK -----------------------------------------------------------
trajectory = vac_data.read(XMLSystemPM(str(md/'vasprun.xml')))
assert trajectory['potim'] == 1.0 and trajectory['fractional'].shape == (STEPS, 3, 3) and trajectory['symbols'] == ['Ar']*3
assert vac_data.read(XMLSystemPM(str(md/'vasprun.xml')), skip=20)['fractional'].shape[0] == STEPS-20
v = vac_data.velocities(trajectory)
assert np.allclose(v[:, 1], (0, 0, 0.1)), 'nearest image: constant drift'
raw = vac_data.velocities(trajectory, unwrap=False)
assert abs(raw[:, 1, 2].min()+4.9) < 1e-6, '1.x: a spike where the atom crosses the face'
assert not v[:, 2].any() and not vac_data.velocities(trajectory, atoms=[0])[:, 1].any()
values = vac_data.vac(vac_data.velocities(trajectory, atoms=[0]))
wavenumbers, intensity = vac_data.spectrum(values, trajectory['potim'], 'hann')
peak = wavenumbers[int(np.argmax(intensity[1:]))+1]
assert abs(peak-1/(PERIOD*1e-15)/vac_data.LIGHT) < wavenumbers[1], (peak, wavenumbers[1])
if os.environ.get('DISPLAY'):  # the 1.x functions need GTK3, so they run in their own process
    script = work/'vac1x.py'
    script.write_text(
        'import json, sys, importlib\nimport numpy as np\nfrom p4vasp.gtk3 import Gtk\n'
        'm = importlib.import_module("p4vasp.applet.VACApplet")\n'
        'v = np.array(json.load(open(sys.argv[1])))\nvac = m.give_vac(v)\n'
        'out = dict(vac=list(vac), sg=m.savitzky_golay_filter(list(np.abs(np.fft.fft(vac))), 3, 2, 3))\n'
        'for k in (1, 2, 3): out["w%d" % k] = list(m.window_function(vac, k))\nprint(json.dumps(out))\n')
    sample = np.random.default_rng(3).normal(size=(40, 5, 3))
    sample[:, 2] = 0
    (work/'v.json').write_text(json.dumps(sample.tolist()))
    environment = dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path))
    environment.pop('GDK_BACKEND', None)
    result = subprocess.run([sys.executable, str(script), str(work/'v.json')], capture_output=True, text=True,
                            env=environment, timeout=120)
    old = json.loads(result.stdout.strip().splitlines()[-1])
    mine = vac_data.vac(sample)
    assert np.abs(mine-old['vac']).max() < 1e-12
    for k, name in ((1, 'bartlett'), (2, 'hann'), (3, 'welch')):
        assert np.abs(vac_data.window(40, name)-old['w%d' % k]).max() < 1e-12
    assert np.abs(np.array(vac_data.savitzky_golay(np.abs(np.fft.fft(mine)), 3, 2, 3))-old['sg']).max() < 1e-9
    print('PASS vac data equal to the 1.x VACApplet functions (GTK3 process)')
else:
    print('SKIP 1.x VACApplet comparison: needs an X display for GTK3')
print('PASS vac data: positions, POTIM, skip, nearest image, selection, spectrum peak')

# ---- the pages ------------------------------------------------------------------
app = start_app(P4vaspApp())
window = app.window
panel = window.analysis_panel
window.open_file(str(mono/'POSCAR'))
assert wait(lambda: window.loading == 0 and window.current_view() is not None)
window.select_section('analysis'); pump(.3)
assert panel.rows['phonon'].get_activatable() and panel.rows['phonon'].get_subtitle() == '有 vasprun.xml'
[c for c in window.search.search('色散') if c.label == '声子色散'][0].run(); pump(.2)
page = panel.phonon_page
assert wait(lambda: page.data is not None), page.source.get_text()
assert page.path_source.get_text().endswith('DYNA') and len(page.path_rows) == 2 and page.size.get_value() == 11
assert '原胞 1 个原子（Al），超胞 27 个原子' in page.summary.get_text()
pages = window.tabs.get_n_pages()
page.draw_button.emit('clicked'); pump(.3)
tab = window.tabs.get_selected_page().get_child()
assert isinstance(tab, PlotTab) and tab.plot_key == 'phonon' and window.tabs.get_n_pages() == pages+1
plot = tab.view.plot
assert len(plot.series) == 3 and [label for _, label in plot.xticks] == ['Γ', 'X', 'R'] and plot.ylabel == '频率（THz）'
top = max(max(s.y) for s in plot.series)
assert abs(top-phonon_data.THZ*math.sqrt(4*K/MASS)) < 1e-6, top  # X: 2k(1−cos π)/m, in THz
assert '33 个 k 点' not in page.summary.get_text() and '22 个 k 点，3 条声子支' in page.summary.get_text()
shot(window, 'v2_phonon.png')
page.unit.set_selected(1); pump(.2)
assert abs(max(max(s.y) for s in tab.view.plot.series)-top*33.35641) < 1e-4 and tab.view.plot.ylabel == '频率（cm⁻¹）'
page.unit.set_selected(3); pump(.2)
assert abs(max(max(s.y) for s in tab.view.plot.series)-math.sqrt(4*K/MASS)) < 1e-9
page.unit.set_selected(0)
page.add_row(); pump(.1)
entries = page.path_rows[-1][0]
assert entries[0].get_text() == 'R' and entries[1].get_text() == '0.5'
entries[4].set_text('G')
for entry in entries[5:8]:
    entry.set_text('0')
page.draw_button.emit('clicked'); pump(.3)
assert [label for _, label in tab.view.plot.xticks] == ['Γ', 'X', 'R', 'Γ'] and len(tab.view.plot.series[0].x) == 33
toasts = []
original_toast, window.toast = window.toast, lambda text, *a, **k: toasts.append(text)
entries[5].set_text('abc')
page.draw_button.emit('clicked'); pump(.2)
assert toasts and '第 3 段' in toasts[-1], toasts
entries[5].set_text('0')
page.path_rows[1][1].emit('clicked'); pump(.2)
assert len(page.path_rows) == 2 and page.segments()[1][0] == 'R'
page.path_rows[1][1].emit('clicked'); pump(.1)
page.path_rows[0][1].emit('clicked'); pump(.1)
assert len(page.path_rows) == 1 and '至少要有一段' in toasts[-1]
window.toast = original_toast
assert page.save_to(str(work/'saved'/'DYNA')) is False, 'missing folder: not saved'
(work/'saved').mkdir()
assert page.save_to(str(work/'saved'/'DYNA'))
saved = phonon_data.read_dyna(str(work/'saved'/'DYNA'))
assert saved['segments'] == page.segments() and saved['size'] == 11, (saved, page.segments())
print('PASS phonon page: path from DYNA, draw, units, add / remove segments, bad number, save DYNA')

window.open_file(str(md/'POSCAR'))
assert wait(lambda: window.loading == 0 and (window.current_document() or {}).get('path', '').endswith('md/POSCAR'))
window.select_section('analysis'); panel.show('list'); pump(.3)
panel.show('phonon'); pump(.2)
assert wait(lambda: '读不到数据' in page.source.get_text()), page.source.get_text()
assert 'primitive_cell' in page.source.get_text() and not page.draw_button.get_sensitive()
panel.show('list'); pump(.2)
[c for c in window.search.search('速度自相关') if c.label == '速度自相关（VAC）'][0].run(); pump(.2)
vpage = panel.vac_page
assert wait(lambda: vpage.data is not None), vpage.source.get_text()
assert '120 步（跳过前 0 步，用 120 步），3 个原子，POTIM 1 fs' in vpage.summary.get_text(), vpage.summary.get_text()
vpage.draw_button.emit('clicked'); pump(.3)
tab = window.tabs.get_selected_page().get_child()
assert tab.plot_key == 'vac' and tab.view.plot.ylabel == 'VAC' and len(tab.view.plot.series[0].y) == STEPS-2
assert tab.view.plot.series[0].y[0] == 1.
assert np.allclose(tab.view.plot.series[0].y, vac_data.vac(vac_data.velocities(trajectory)))
vpage.unwrap.set_active(False); pump(.2)
assert np.allclose(tab.view.plot.series[0].y, vac_data.vac(vac_data.velocities(trajectory, unwrap=False)))
vpage.unwrap.set_active(True)
structure = window.structure_view_of(vpage.document)
structure.selected.setSelection([0]); pump(.1)
vpage.atoms.set_selected(1); pump(.2)
assert np.allclose(tab.view.plot.series[0].y, values) and '选中原子 1' in tab.view.plot.note
vpage.show_kind.set_selected(1); pump(.2)
plot = tab.view.plot
assert plot.xlabel == '波数 (cm⁻¹)' and plot.limits[:2] == (0., 5000.)
shot(window, 'v2_vac.png')
vpage.window_kind.set_selected(2); pump(.2)
assert np.allclose(tab.view.plot.series[0].y, intensity)
vpage.smooth.set_active(True); pump(.2)
assert np.allclose(tab.view.plot.series[0].y, vac_data.spectrum(values, 1.0, 'hann', (5, 5, 3))[1])
vpage.limit.set_value(3000); pump(.2)
assert tab.view.plot.limits[1] == 3000.
vpage.skip.set_value(20)
vpage.load(force=True)
assert wait(lambda: vpage.data is not None and vpage.data['skip'] == 20)
assert '跳过前 20 步，用 100 步' in vpage.summary.get_text()
print('PASS VAC page: VAC, nearest image, selected atoms, spectrum, window, smoothing, limit, skip')
print('ALL PASS')
