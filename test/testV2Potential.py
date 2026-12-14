"""V2 (GTK4) phase 2, 分析 group, batch 4: local potential (LOCPOT) and dielectric function.

Synthetic calculation (dos_projected_fixtures vasprun.xml with E_F = 2 eV) plus
a small LOCPOT whose plane average rises along c, and two <dielectricfunction>
blocks in vasprun.xml. Checks: locpot_data plane minimum / average / maximum and
x = i·|a|/n as 1.x, negative scale, truncated file refused, E_F from vasprun.xml
or OUTCAR, vacuum level and work function; dielectric_data both functions,
titles, static ε₁; the pages (entry hints, direction, curve toggles, E_F and
vacuum lines, real / imaginary / both, components, dashed imaginary part, CSV),
and the messages for a folder without LOCPOT or without a dielectric function.
Under Broadway or Xvfb only. Optional argv[1]: screenshot folder.
"""
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 analysis: local potential and dielectric function')
from dos_projected_fixtures import projected_calculation  # noqa: E402
from p4vasp import dielectric_data, locpot_data  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.plot_view import PlotTab  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-potential-')).resolve()
folder = projected_calculation(work/'slab', spin=False, xml=True)
bare = projected_calculation(work/'bare', spin=False, xml=True)
(work/'plain').mkdir()
(work/'plain'/'POSCAR').write_text((folder/'POSCAR').read_text())
NX, NY, NZ = 4, 3, 10


def value(x, y, z):
    return -10.+z-(1. if (x, y) == (0, 0) else 0.)+(2. if (x, y) == (1, 1) else 0.)


def locpot(scale='1.0', grid=(NX, NY, NZ), cut=None):
    values = [value(x, y, z) for z in range(NZ) for y in range(NY) for x in range(NX)]  # x fastest
    text = ('slab\n%s\n 3 0 0\n 0 3 0\n 0 0 20\n Fe\n 1\nSelective dynamics\nDirect\n 0 0 0 T T T\n\n %d %d %d\n'
            % (scale, *grid))
    body = '\n'.join(' '.join('%.6f' % v for v in values[i:i+5]) for i in range(0, len(values), 5))
    text += (body if cut is None else body[:cut]) + '\naugmentation occupancies 1 2\n 0.1 0.2\n'
    text += ' %d %d %d\n%s\n' % (NX, NY, NZ, ' '.join('99' for _ in values))  # second (spin) block is ignored
    return text


(folder/'LOCPOT').write_text(locpot())


def block(comment, offset):
    def array(start):
        rows = ''.join('<r> %g %s </r>' % (e, ' '.join('%g' % (start+i+e) for i in range(6))) for e in (0, 1, 2, 3))
        return ('<array><dimension dim="1">gridpoints</dimension>%s<set>%s</set></array>'
                % (''.join('<field>%s</field>' % f for f in ('energy',)+dielectric_data.COMPONENTS), rows))
    attribute = ' comment="%s"' % comment if comment else ''
    return ('<dielectricfunction%s><imag>%s</imag><real>%s</real></dielectricfunction>'
            % (attribute, array(offset), array(offset+10)))


xml = (folder/'vasprun.xml').read_text()
(folder/'vasprun.xml').write_text(xml.replace('</calculation>', block('density-density', 0)+block('', 100)+'</calculation>', 1))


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


# ---- data modules without GTK -------------------------------------------------
data = locpot_data.read(str(folder/'LOCPOT'))
assert data['grid'] == [NX, NY, NZ] and data['lengths'] == [3., 3., 20.]
minimum, average, maximum = data['planes']['Z']
assert abs(average[0]-(-10+1/12)) < 1e-9 and minimum[0] == -11 and maximum[0] == -8, (minimum[0], average[0], maximum[0])
assert data['planes']['X'][0][0] == -11 and data['planes']['X'][2][1] == 1, 'plane x = 1 holds the +2 column'
assert locpot_data.positions(data, 'Z')[:3] == [0., 2., 4.] and len(data['planes']['Y'][1]) == NY
level, where = locpot_data.vacuum(data, 'Z')
assert abs(level-(-1+1/12)) < 1e-9 and where == 18.
assert locpot_data.fermi_level(str(folder)) == (2., 'vasprun.xml')
(work/'plain'/'OUTCAR').write_text(' E-fermi :  -3.0  XC(G=0): -1\n E-fermi :  -2.5  XC(G=0): -1\n')
assert locpot_data.fermi_level(str(work/'plain')) == (-2.5, 'OUTCAR')
assert locpot_data.fermi_level(str(work/'bare'/'nothing')) == (None, None)
(work/'scaled').mkdir()
(work/'scaled'/'LOCPOT').write_text(locpot(scale='-720'))  # volume 180 → scale 4^(1/3)
assert abs(locpot_data.read(str(work/'scaled'/'LOCPOT'))['lengths'][2]-20*4**(1/3)) < 1e-9
(work/'scaled'/'LOCPOT').write_text(locpot(cut=300))
try:
    locpot_data.read(str(work/'scaled'/'LOCPOT'))
    raise AssertionError('truncated LOCPOT')
except ValueError as error:
    assert 'LOCPOT 文件不完整' in str(error), error

from p4vasp.SystemPM import XMLSystemPM  # noqa: E402
functions = dielectric_data.read(XMLSystemPM(str(folder/'vasprun.xml')))
assert [f['title'] for f in functions] == ['density-density', '介电函数 2']
assert functions[0]['imag']['xx'] == [0, 1, 2, 3] and functions[0]['real']['zz'] == [12, 13, 14, 15]
assert dielectric_data.static(functions[1]) == {'xx': 110, 'yy': 111, 'zz': 112, 'xy': 113, 'yz': 114, 'zx': 115}
try:
    dielectric_data.read(XMLSystemPM(str(bare/'vasprun.xml')))
    raise AssertionError('no dielectric function')
except ValueError as error:
    assert 'LOPTICS' in str(error)
print('PASS data: LOCPOT planes as 1.x, scale, truncated file, E_F, vacuum; dielectric functions')

# ---- the pages ----------------------------------------------------------------
app = start_app(P4vaspApp())
window = app.window
panel = window.analysis_panel
window.open_file(str(folder/'POSCAR'))
assert wait(lambda: window.loading == 0 and window.current_view() is not None)
window.select_section('analysis'); pump(.3)
assert panel.rows['locpot'].get_activatable() and panel.rows['locpot'].get_subtitle() == '有 LOCPOT'
assert panel.rows['dielectric'].get_activatable() and panel.rows['dielectric'].get_subtitle() == '有 vasprun.xml'
[c for c in window.search.search('功函数') if c.label == '局域势（平面平均）'][0].run(); pump(.2)
page = panel.locpot_page
assert panel.stack.get_visible_child() is page
assert wait(lambda: page.data is not None), page.source.get_text()
summary = page.summary.get_text()
assert '网格 4 × 3 × 10' in summary and '20.000 Å' in summary and '-0.9167 eV，位于 18.000 Å' in summary, summary
assert 'E_F = 2.0000 eV（vasprun.xml）；功函数 ≈ -2.9167 eV' in summary, summary
pages = window.tabs.get_n_pages()
page.draw_button.emit('clicked'); pump(.3)
tab = window.tabs.get_selected_page().get_child()
assert isinstance(tab, PlotTab) and window.tabs.get_n_pages() == pages+1
plot = tab.view.plot
assert [s.name for s in plot.series] == ['最小', '平均', '最大'] and plot.xlabel == 'Z (Å)'
assert plot.series[1].x[:2] == [0., 2.] and abs(plot.series[1].y[0]-average[0]) < 1e-9
assert [label for _, label in plot.hlines] == ['真空能级', 'E_F']
shot(window, 'v2_locpot.png')
page.statistics['minimum'].set_active(False); page.statistics['maximum'].set_active(False); pump(.2)
assert [s.name for s in tab.view.plot.series] == ['平均']
page.fermi_switch.set_active(False); pump(.1)
assert tab.view.plot.hlines == []
page.direction.set_selected(0); pump(.2)
assert tab.view.plot.xlabel == 'X (Å)' and len(tab.view.plot.series[0].x) == NX and '沿 X 长 3.000 Å' in page.summary.get_text()
toasts = []
original_toast, window.toast = window.toast, lambda text, *a, **k: toasts.append(text)
page.statistics['average'].set_active(False); pump(.1)
assert toasts and '至少选一条' in toasts[-1] and len(tab.view.plot.series) == 1, toasts
window.toast = original_toast
page.statistics['average'].set_active(True); pump(.1)
assert '平均' in tab.view.plot.csv().splitlines()[0], tab.view.plot.csv().splitlines()[0]
print('PASS local potential page: summary, E_F and vacuum lines, curves, direction')

panel.show('list'); pump(.2)
[c for c in window.search.search('介电') if c.label == '介电函数'][0].run(); pump(.2)
page = panel.dielectric_page
assert wait(lambda: page.data is not None), page.source.get_text()
assert page.function.get_model().get_n_items() == 2 and page.function.get_model().get_string(0) == 'density-density'
assert '4 个能量点，0 到 3 eV' in page.summary.get_text() and 'xx 10，yy 11，zz 12' in page.summary.get_text(), \
    page.summary.get_text()
page.draw_button.emit('clicked'); pump(.3)
tab = window.tabs.get_selected_page().get_child()
plot = tab.view.plot
assert isinstance(tab, PlotTab) and tab.plot_key == 'dielectric'
assert [s.name for s in plot.series] == ['ε₁ xx', 'ε₂ xx', 'ε₁ yy', 'ε₂ yy', 'ε₁ zz', 'ε₂ zz'], [s.name for s in plot.series]
assert [s.dash for s in plot.series[:2]] == [False, True] and plot.series[0].color == plot.series[1].color
assert plot.series[1].y == [0, 1, 2, 3] and plot.title.endswith('density-density')
shot(window, 'v2_dielectric.png')
page.part.set_selected(1); page.components['xy'].set_active(True); pump(.2)
assert [s.name for s in tab.view.plot.series] == ['ε₂ xx', 'ε₂ yy', 'ε₂ zz', 'ε₂ xy'] and tab.view.plot.hlines == []
page.function.set_selected(1); pump(.2)
assert tab.view.plot.series[0].y == [100, 101, 102, 103] and '介电函数 2' in tab.view.plot.title
assert 'xx 110' in page.summary.get_text()
page.part.set_selected(2); pump(.2)
assert tab.view.plot.series[0].name == 'ε₁ xx' and tab.view.plot.hlines == [(0., '')]
print('PASS dielectric page: functions, real / imaginary / both, components, dashed ε₂')

# folders without the data
window.open_file(str(work/'plain'/'POSCAR'))
assert wait(lambda: window.loading == 0 and (window.current_document() or {}).get('path', '').endswith('plain/POSCAR'))
window.select_section('analysis'); panel.show('list'); pump(.3)
assert panel.rows['locpot'].get_subtitle() == '需要 LOCPOT（这个文件夹里没有）', panel.rows['locpot'].get_subtitle()
panel.show('locpot'); pump(.2)
assert wait(lambda: '读不到数据' in panel.locpot_page.source.get_text()), panel.locpot_page.source.get_text()
assert 'LVTOT' in panel.locpot_page.source.get_text() and not panel.locpot_page.draw_button.get_sensitive()
window.open_file(str(bare/'POSCAR'))
assert wait(lambda: window.loading == 0 and (window.current_document() or {}).get('path', '').endswith('bare/POSCAR'))
window.select_section('analysis'); panel.show('dielectric'); pump(.3)
assert wait(lambda: '读不到数据' in panel.dielectric_page.source.get_text()), panel.dielectric_page.source.get_text()
assert 'LOPTICS' in panel.dielectric_page.source.get_text() and panel.dielectric_page.function.get_model().get_n_items() == 0
print('PASS missing data: LOCPOT hint and message, vasprun.xml without dielectric function')
print('ALL PASS')
