"""V2 (GTK4) phase 2, 分析 group, batch 2: DOS, bands, projected curves, fat bands, d 带中心.

Synthetic spin-polarised Fe-Ni calculation (dos_projected_fixtures plus a
two-segment line-mode band path with projections, KPOINTS with labels):
electronic_data sums (as 1.x: |partial DOS| over atoms, orbitals and spins),
k-path length without the jump between segments, Γ / X / M labels; the page:
summary, curve list (typed atoms, elements, selection of the structure tab,
errors), DOS / vertical DOS / bands / bands + DOS in one plot tab, energy
window, total DOS and fat-band switches, removal; d 带中心 with a stand-in
worker (rows, marker on the DOS plot, CSV, cancel, install hint). With
P4VASP_TEST_REAL_ASE=1 the real pymatgen worker runs as well (needs
P4VASP_SCIENCE_PYTHON with pymatgen). Under Broadway or Xvfb only.
Optional argv[1]: screenshot folder.
"""
import json
import os
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 analysis: DOS and bands')
from dos_projected_fixtures import projected_calculation  # noqa: E402
from p4vasp import electronic_data, plot_model  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.plot_view import PlotTab  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-electronic-')).resolve()
folder = projected_calculation(work/'feni', spin=True, xml=True)
FIELDS = ['s', 'py', 'pz', 'px', 'dxy', 'dyz', 'dz2', 'dxz', 'dx2']
KPOINTS = [(0, 0, 0), (.25, 0, 0), (.5, 0, 0), (.5, 0, 0), (.5, .25, 0), (.5, .5, 0)]


def energy(spin, k, band):
    return 2.+(band-1)+0.1*k+0.5*spin  # E_F = 2 eV in the fixture


def weight(ion, band, field):
    # Fe (ion 0) carries d weight in band 0, Ni (ion 1) in band 2; s everywhere small
    if FIELDS[field].startswith('d'):
        return 0.2 if (ion == 0 and band == 0) or (ion == 1 and band == 2) else 0.
    return 0.01


eig = ''.join('<set comment="spin %d">%s</set>' % (s+1, ''.join(
    '<set comment="kpoint %d">%s</set>' % (k+1, ''.join('<r>%g 1</r>' % energy(s, k, b) for b in range(3)))
    for k in range(6))) for s in range(2))
eigen_array = ('<array><dimension dim="1">band</dimension><dimension dim="2">kpoint</dimension>'
               '<dimension dim="3">spin</dimension><field>eigene</field><field>occ</field><set>%s</set></array>' % eig)
proj = ''.join('<set comment="spin%d">%s</set>' % (s+1, ''.join(
    '<set comment="kpoint %d">%s</set>' % (k+1, ''.join(
        '<set comment="band %d">%s</set>' % (b+1, ''.join(
            '<r>%s</r>' % ' '.join('%g' % weight(i, b, f) for f in range(len(FIELDS))) for i in range(2)))
        for b in range(3))) for k in range(6))) for s in range(2))
projected = ('<projected><eigenvalues>%s</eigenvalues><array><dimension dim="1">ion</dimension>'
             '<dimension dim="2">band</dimension><dimension dim="3">kpoint</dimension><dimension dim="4">spin</dimension>'
             '%s<set>%s</set></array></projected>' % (eigen_array, ''.join('<field>%s</field>' % f for f in FIELDS), proj))
kpoints = ('<kpoints><generation param="listgenerated"><i name="divisions" type="int">3</i></generation>'
           '<varray name="kpointlist">%s</varray></kpoints>' % ''.join('<v>%g %g %g</v>' % k for k in KPOINTS))
xml = (folder/'vasprun.xml').read_text()
xml = xml.replace('<calculation>', kpoints+'<calculation>', 1).replace(
    '</calculation>', '<eigenvalues>%s</eigenvalues>%s</calculation>' % (eigen_array, projected), 1)
(folder/'vasprun.xml').write_text(xml)
(folder/'KPOINTS').write_text('band path\n3\nLine-mode\nreciprocal\n0 0 0 ! G\n0.5 0 0 ! X\n\n0.5 0 0 ! X\n0.5 0.5 0 ! M\n')
(work/'plain').mkdir()
(work/'plain'/'POSCAR').write_text((folder/'POSCAR').read_text())


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def wait(condition, seconds=15):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if condition():
            return True
    return False


# ---- electronic_data without GTK ----------------------------------------------
from p4vasp.SystemPM import XMLSystemPM  # noqa: E402
system = XMLSystemPM(str(folder/'vasprun.xml'))
dos = electronic_data.load_dos(system)
assert dos['spins'] == 2 and dos['nions'] == 2 and dos['fields'] == FIELDS and abs(dos['energies'][0]+10) < 1e-9
assert electronic_data.fields_for(FIELDS, 'p') == [1, 2, 3] and electronic_data.fields_for(FIELDS, 'dx2') == [8]
assert electronic_data.fields_for(FIELDS, 'f') == []
total, _ = electronic_data.dos_curve(dos, None, 'all', 'sum')
assert max(abs(a-b-c) for a, b, c in zip(total, *dos['total'])) < 1e-6, 'all atoms, all orbitals, both spins = total DOS'
up, down = electronic_data.dos_curve(dos, [0], 'd', 'split')
assert abs(max(up)-15.) < 1e-6 and abs(min(down)+15.) < 1e-6
only_up, none = electronic_data.dos_curve(dos, [0], 's', 'up', scale=2.)
assert none is None and abs(only_up[0]-0.2) < 1e-9
for bad, message in (([5], '不在这个计算里'), ([0], '没有 f')):
    try:
        electronic_data.dos_curve(dos, bad, 'f' if message == '没有 f' else 'd', 'sum')
        raise AssertionError(message)
    except ValueError as error:
        assert message.split()[0] in str(error) or '没有 f 轨道' in str(error), error
bands = electronic_data.load_bands(system, (folder/'KPOINTS').read_text())
assert [round(d, 6) for d in bands['distance']] == [0, .0625, .125, .125, .1875, .25], bands['distance']
assert bands['ticks'] == [(0., 'Γ'), (.125, 'X'), (.25, 'M')], bands['ticks']
assert abs(bands['bands'][1][2][0]-(0.2+0.5-1)) < 1e-9 and bands['nions'] == 2
weights = electronic_data.band_weights(bands, [0], 'd', 0)
assert abs(weights[0][0]-1.0) < 1e-9 and weights[0][2] == 0.
assert electronic_data.kpoint_labels('a\n10\nLine\nrec\n0 0 0 G\n.5 0 0 L\n') == [('Γ', 'L')]
assert electronic_data.tick_labels([0, 1, 2], [('Γ', 'X'), ('U', 'K')]) == [(0, 'Γ'), (1, 'X|U'), (2, 'K')]
assert electronic_data.curve_name([0], ['Fe', 'Ni'], 'd', 'up', 2) == 'Fe d（上）'
assert electronic_data.curve_name([0, 1], ['Fe', 'Fe', 'Ni'], 'all', 'sum', 1) == 'Fe'
assert electronic_data.compact([0, 1, 2, 5]) == '1-3 6'
print('PASS electronic data: DOS sums as 1.x, spin split, k-path and labels, fat-band weights')

# side panel and fixed limits in plot_model
side = plot_model.Plot('', 'DOS', '', [plot_model.Series('a', [0, 5, 1], [-1, 0, 3])])
assert side.extent(ylimits=(-2, 2))[:2] == plot_model.padded([0, 5], 0.02)
plot = plot_model.Plot('t', 'k', 'E', [plot_model.Series('b', [0, 1], [-20, 5], weights=[1, 2])],
                       limits=(0, 1, -6, 6), xticks=[(0, 'Γ'), (1, 'X')], hlines=[(0, 'E_F')], side=side)
assert plot.extent() == (0, 1, -6, 6) and 'b: 权重' in plot.csv().splitlines()[0] and 'a: DOS' in plot.csv()
assert plot_model.export(plot, work/'bands.png') == 'png'
print('PASS plot model: limits, side panel, band ticks, weights in CSV')

# ---- the pages ----------------------------------------------------------------
app = start_app(P4vaspApp())
window = app.window
panel = window.analysis_panel
window.open_file(str(folder/'POSCAR'))
assert wait(lambda: window.loading == 0 and window.current_view() is not None)
structure = window.current_view()
window.select_section('analysis'); pump(.3)
assert panel.rows['dos'].get_activatable() and panel.rows['dos'].get_subtitle() == '有 vasprun.xml'
assert panel.rows['dband'].get_subtitle() == '有 vasprun.xml、DOSCAR', panel.rows['dband'].get_subtitle()
[c for c in window.search.search('胖能带') if c.label == 'DOS 与能带'][0].run(); pump(.2)
page = panel.dos_page
assert panel.stack.get_visible_child() is page
assert wait(lambda: page.data is not None), page.source.get_text()
assert '自旋极化' in page.summary.get_text() and 'Γ' not in page.summary.get_text()
assert '6 个 k 点、3 条带，有投影' in page.summary.get_text(), page.summary.get_text()

pages = window.tabs.get_n_pages()
page.draw_button.emit('clicked'); pump(.3)
tab = window.tabs.get_selected_page().get_child()
assert isinstance(tab, PlotTab) and window.tabs.get_n_pages() == pages+1
assert [s.name for s in tab.view.plot.series] == ['总 DOS', '总 DOS'] and tab.view.plot.limits[:2] == (-6, 6)
assert tab.view.plot.vlines == [(0., 'E_F')]

def add(atoms, orbital, spin=0):
    page.atoms_entry.set_text(atoms)
    page.orbital.set_selected([k for k, _ in electronic_data.ORBITALS].index(orbital))
    page.spin.set_selected(spin)
    count = len(page.data['curves'])
    curve = page.add_curve()
    assert curve is not None and len(page.data['curves']) == count+1
    assert wait(lambda: curve.dos is not None or curve.error), curve.error
    pump(.2)
    return curve

fe = add('Fe', 'd', spin=1)     # split
assert fe.name == 'Fe d' and fe.dos[1] is not None and fe.weights and set(fe.weights) == {0, 1}
names = [s.name for s in tab.view.plot.series]
assert names == ['总 DOS', '总 DOS', 'Fe d', 'Fe d'] and tab.view.plot.series[3].legend is False
structure.selected.setSelection([1]); pump(.1)
page.use_selection()
assert page.atoms_entry.get_text() == '2'
ni = add(page.atoms_entry.get_text(), 'all')
assert ni.name == 'Ni' and ni.dos[1] is None
page.atoms_entry.set_text('9')
assert page.add_curve() is None and '不在 1–2 之间' in window.status.get_text(), window.status.get_text()
page.atoms_entry.set_text('Cu')
assert page.add_curve() is None and '没有元素 Cu' in window.status.get_text()
assert page.curve_list.get_row_at_index(1).get_title() == 'Ni'
shot(window, 'v2-electronic-dos.png')

page.total_switch.set_active(False); pump(.2)
assert [s.name for s in tab.view.plot.series] == ['Fe d', 'Fe d', 'Ni']
page.emin.set_value(-3); pump(.2)
assert tab.view.plot.limits[0] == -3
page.mode.set_selected(1); pump(.2)                       # DOS vertical
assert tab.view.plot.limits[2:] == (-3, 6) and tab.view.plot.hlines == [(0., 'E_F')]
page.mode.set_selected(2); pump(.2)                       # bands + fat bands
plot = tab.view.plot
assert plot.xticks == [(0., 'Γ'), (.125, 'X'), (.25, 'M')] and plot.limits == (0., .25, -3, 6)
lines = [s for s in plot.series if s.weights is None]
fat = [s for s in plot.series if s.weights is not None]
assert len(lines) == 6 and lines[3].dash and lines[0].name == '自旋上' and lines[3].name == '自旋下'
assert {s.name for s in fat} == {'Fe d', 'Ni'} and sum(s.legend for s in fat) == 2
largest = max(max(s.weights)*s.size_scale for s in fat)   # one scale for all curves: Ni (all orbitals) 1.04
assert abs(largest-9.) < 1e-9 and window.tabs.get_n_pages() == pages+1
page.fat_switch.set_active(False); pump(.2)
assert all(s.weights is None for s in tab.view.plot.series)
page.fat_switch.set_active(True)
page.mode.set_selected(3); pump(.2)                       # bands + DOS
assert tab.view.plot.side is not None and [s.name for s in tab.view.plot.side.series] == ['Fe d', 'Fe d', 'Ni']
shot(window, 'v2-electronic-bands.png')
assert tab.export_to(str(work/'bands.svg')) and tab.export_to(str(work/'bands'), ('csv',))
assert 'Fe d: 权重' in (work/'bands.csv').read_text().splitlines()[0]
page.emin.set_value(7); pump(.2)
assert '下限要小于上限' in window.status.get_text()
page.emin.set_value(-6)
page.remove_curve(ni); pump(.2)
assert [c.name for c in page.data['curves']] == ['Fe d']
print('PASS DOS 与能带: curves from atoms / elements / selection, four views in one tab, window, switches, export')

# ---- d 带中心 with a stand-in worker ---------------------------------------
fake = work/'fake_dband.py'
fake.write_text('''import json, sys
request = json.load(sys.stdin)
if request.get('atoms') == [2]:
    print(json.dumps(dict(ok=False, error='pymatgen is unavailable. Run bash install/install-science.sh.'))); sys.exit(1)
rows = [['d-band center', -1.25, 'eV'], ['d-band width (standard deviation)', 0.6, 'eV'],
        ['d-band filling (selected window)', 0.8, 'a.u.'], ['d-band upper edge (Hilbert)', None, 'eV']]
print(json.dumps(dict(ok=True, result=dict(rows=rows, band_label='d', atoms=request.get('atoms', [1, 2]),
      orbital=request['orbital'], spin=request['spin'], emin=-10., emax=10., notes=['note'], path=request['path'],
      request=request))))
''')
command = lambda: [sys.executable, '-I', str(fake)]  # noqa: E731
window.select_section('analysis')
panel.show('dband')
dband = panel.dband_page
assert wait(lambda: dband.path is not None) and dband.path.endswith('vasprun.xml')
dband.atoms_entry.set_text('Fe')
task = dband.start(command)
assert task is not None and not dband.run_button.get_sensitive()
assert wait(lambda: dband.result is not None), dband.status.get_text()
assert dband.result['request'] == dict(path=dband.path, orbital='d', spin='both', atoms=[1], emin=None, emax=None)
titles = [dband.results.get_row_at_index(i).get_title() for i in range(4)]
assert titles == ['d 带中心', 'd 带宽度（标准差）', 'd 带填充（所选窗口）', 'd 带上边缘（Hilbert）'], titles
assert structure.document['analysis']['dband_center'] == (-1.25, 'd 带中心')
page.mode.set_selected(0); pump(.2)
assert (-1.25, 'd 带中心') in tab.view.plot.vlines
assert dband.save_csv(str(work/'dband.csv')) and 'd-band center' in (work/'dband.csv').read_text()
assert dband.save_csv(str(work/'dband.csv'))      # replacing (the dialog asked) works
dband.atoms_entry.set_text('2')
dband.start(command)
assert wait(lambda: dband.task is None) and dband.hint.get_visible() and dband.status.has_css_class('error')
dband.emin.set_text('abc')
assert dband.start(command) is None and '要填数字' in dband.status.get_text()
dband.emin.set_text('')
slow = work/'slow.py'
slow.write_text('import time; time.sleep(30)\n')
dband.start(lambda: [sys.executable, '-I', str(slow)])
dband.cancel()
assert dband.task is None and dband.status.get_text() == '已取消。' and dband.run_button.get_sensitive()
shot(window, 'v2-electronic-dband.png')
print('PASS d 带中心: request, Chinese rows, marker on the DOS plot, CSV, worker error with install hint, cancel')

if os.environ.get('P4VASP_TEST_REAL_ASE') == '1':
    dband.atoms_entry.set_text('Fe')
    dband.start()
    assert wait(lambda: dband.task is None, 120) and dband.result is not None, dband.status.get_text()
    center = dband.result['rows'][0][1]
    assert -3 < center < 1, center
    print('PASS real pymatgen worker: d-band center %.3f eV' % center)

# another folder without vasprun.xml
window.open_file(str(work/'plain'/'POSCAR'))
assert wait(lambda: window.loading == 0 and window.current_view() is not structure)
panel.show('dos'); pump(.2)
assert wait(lambda: '读不到数据' in page.source.get_text()) and not page.draw_button.get_sensitive()
print('V2 analysis batch 2 (DOS, bands, projected curves, d-band): OK')
