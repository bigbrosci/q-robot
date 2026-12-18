"""V2 (GTK4) phase 2, 分析 group, batch 1: plot component, entry list, 收敛.

plot_model: ticks, extent, CSV and PNG / SVG / PDF export. Entry list: groups,
file hints for the current tab's folder, batches of the entries not yet
migrated, Ctrl+K. 收敛 (synthetic 6-step vasprun.xml with selective dynamics,
fixture of testVaspTools.py): energy, per-atom |F| (1.x Forces), free-DOF
components (1.x Selected forces), atoms selected in the structure tab (new);
one plot tab per (file, analysis), updated when the curve changes; opening
CONTCAR in the same folder reads the vasprun.xml beside it; plot tab zoom,
fit and export. Under Broadway or Xvfb only (see gtk4_harness.py). Optional
argv[1]: screenshot folder.
"""
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 analysis: plots and convergence')
from p4vasp import convergence_data, plot_model  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.plot_view import PlotTab  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
ROOT = Path(__file__).resolve().parents[1]
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'

src = (ROOT/'test'/'testVaspTools.py').read_text()
fixtures = {'__file__': str(ROOT/'test'/'testVaspTools.py')}
exec(src.split("class ")[0].split("def run(")[0], fixtures)
step = fixtures['step']
steps = ''.join(step(0.40-0.004*i, -10.0-0.5*(1-0.5**i),
                     ['0.0 0.0 %g' % (5-i), '0.0 0.0 %g' % (5-i), '0.0 %g %g' % (0.3*0.5**i, 0.4*0.5**i)])
                for i in range(6))
head = src[src.index("VASPRUN = '''")+len("VASPRUN = '''"):src.index("''' % (step(")]
work = Path(tempfile.mkdtemp(prefix='p4v-v2-analysis-')).resolve()
(work/'calc').mkdir()
(work/'calc'/'vasprun.xml').write_text(head.replace(' %s\n %s\n', ' '+steps+'\n'))
(work/'calc'/'CONTCAR').write_text('CuO\n1.0\n4 0 0\n0 4 0\n0 0 12\nCu O\n2 1\nDirect\n0 0 .1\n.5 .5 .1\n0 0 .38\n')
(work/'other').mkdir()
(work/'other'/'POSCAR').write_text((work/'calc'/'CONTCAR').read_text())


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def wait(condition, seconds=10):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if condition():
            return True
    return False


# plot_model without GTK
assert plot_model.ticks(0, 1, 6)[:3] == [0.0, 0.2, 0.4], plot_model.ticks(0, 1, 6)
plot = plot_model.Plot('t', '离子步', '力 (eV/Å)', [plot_model.Series('平均', [1, 2, 3], [3, 2, 1]),
                                                    plot_model.Series('最大', [1, 2], [5, 4])])
xmin, xmax, ymin, ymax = plot.extent()
assert xmin < 1 and xmax > 3 and ymin < 1 and ymax > 5
assert plot.csv().splitlines() == ['平均: 离子步,平均: 力 (eV/Å),最大: 离子步,最大: 力 (eV/Å)',
                                   '1.0,3.0,1.0,5.0', '2.0,2.0,2.0,4.0', '3.0,1.0,,'], plot.csv()
for kind in ('png', 'svg', 'pdf', 'csv'):
    path = work/('plot.'+kind)
    assert plot_model.export(plot, path) == kind and path.stat().st_size > 100, kind
assert (work/'plot.png').read_bytes()[:4] == b'\x89PNG' and (work/'plot.pdf').read_bytes()[:4] == b'%PDF'
try:
    plot_model.export(plot, work/'plot.eps')
    raise AssertionError('eps accepted')
except ValueError as error:
    assert '.png' in str(error)
print('PASS plot model: ticks, extent, CSV, PNG / SVG / PDF export, unknown format refused')

app = start_app(P4vaspApp())
window = app.window
panel = window.analysis_panel
window.select_section('analysis'); pump(.3)
assert panel.stack.get_visible_child_name() == 'list'
assert '没有对应的计算文件夹' in panel.source.get_text()
assert all(row.get_activatable() and '批次' not in row.get_title() for row in panel.rows.values())
assert panel.rows['convergence'].get_subtitle() == '需要 vasprun.xml'
assert '批次' not in ''.join(w.get_text() for w in [panel.list_page.box.get_last_child()] if hasattr(w, 'get_text'))
labels = [c.label for c in window.search.search('收敛')]
assert '能量与力收敛' in labels, labels
print('PASS entry list: groups, every entry available, Ctrl+K')

window.open_file(str(work/'calc'/'CONTCAR'))
assert wait(lambda: window.loading == 0 and window.current_view() is not None)
contcar = window.current_view()
window.select_section('analysis'); pump(.3)
assert panel.rows['convergence'].get_subtitle() == '有 vasprun.xml', panel.rows['convergence'].get_subtitle()
assert panel.rows['locpot'].get_subtitle() == '需要 LOCPOT（这个文件夹里没有）'
shot(window, 'v2-analysis-list.png')

window.select_section('struct')
[c for c in window.search.search('收敛') if c.label == '能量与力收敛'][0].run(); pump(.2)
assert window.panel.get_visible_child_name() == 'analysis' and panel.stack.get_visible_child_name() == 'convergence'
page = panel.convergence_page
assert wait(lambda: page.data is not None), page.source.get_text()
assert page.path.endswith('vasprun.xml') and '6 个离子步' in page.summary.get_text(), page.summary.get_text()
assert '2 个原子完全固定' in page.summary.get_text()
pages = window.tabs.get_n_pages()
page.draw_button.emit('clicked'); pump(.3)
tab = window.tabs.get_selected_page().get_child()
assert isinstance(tab, PlotTab) and window.tabs.get_n_pages() == pages+1
assert tab.view.plot.series[0].y == [-10.02, -10.27, -10.395, -10.4575, -10.48875, -10.504375]
assert window.analysis_document() is contcar.document and window.current_view() is None
shot(window, 'v2-analysis-energy.png')

page.curve.set_selected(1); pump(.3)   # 力（全部原子）: tab updated in place
assert window.tabs.get_n_pages() == pages+1 and [s.name for s in tab.view.plot.series] == ['平均', '最大']
assert tab.view.plot.series[1].y[0] == 5.0 and abs(tab.view.plot.series[1].y[-1]-0.015625) < 1e-9
page.curve.set_selected(2); pump(.3)   # 可动自由度 (1.x Selected forces)
assert tab.view.plot.series[1].y[:2] == [0.4, 0.2] and '可动自由度' in tab.view.plot.title
shot(window, 'v2-analysis-free.png')
page.curve.set_selected(3); pump(.3)   # 选中原子, none selected yet: message, plot unchanged
assert '还没有选中原子' in window.status.get_text() and '可动自由度' in tab.view.plot.title
contcar.selected.setSelection([0]); pump(.1)
page.update_plot(select=False); pump(.2)
assert tab.view.plot.series[0].y == [5.0, 4.0, 3.0, 2.0, 1.0, 0.0] and '原子 1' in tab.view.plot.note
print('PASS 收敛: CONTCAR reads vasprun.xml beside it; energy, all atoms, free DOF, selected atoms in one plot tab')

# plot tab: zoom, fit, export
view = tab.view
full = view.current_view()
view.pointer = (300, 150)
view.view = plot_model.zoom(full, view.frame.to_data(300, 150), .5)
assert view.current_view()[1]-view.current_view()[0] < full[1]-full[0]
view.fit()
assert view.view is None
assert tab.export_to(str(work/'conv.svg')) and (work/'conv.svg').stat().st_size > 1000
assert tab.export_to(str(work/'conv'), ('csv',)) and (work/'conv.csv').read_text().startswith('平均: 离子步')
assert not tab.export_to(str(work/'conv.txt')) and '没能导出' in window.status.get_text()
print('PASS plot tab: zoom, fit, SVG and CSV export, wrong extension refused')

# another structure tab: other folder has no vasprun.xml; back on the plot tab, the page follows its source
window.open_file(str(work/'other'/'POSCAR'))
assert wait(lambda: window.loading == 0 and window.current_view() is not contcar and window.current_view() is not None)
assert wait(lambda: '读不到数据' in page.source.get_text()), page.source.get_text()
window.tabs.set_selected_page(window.tabs.get_page(tab)); pump(.3)
assert wait(lambda: page.data is not None and page.document is contcar.document)
page.draw_button.emit('clicked'); pump(.3)
assert sum(isinstance(window.tabs.get_nth_page(i).get_child(), PlotTab) for i in range(window.tabs.get_n_pages())) == 1
window.tabs.close_page(window.tabs.get_page(tab)); pump(.3)
assert window.plot_tab(contcar.document, 'convergence') is None
print('PASS other folder explains missing vasprun.xml; plot tab follows its source; closes cleanly')
print('V2 analysis batch 1 (plots, entry list, convergence): OK')
