#!/usr/bin/env python3
"""Headless regression for the Analysis menu and its plots.

Boots the real p4v.py init on a synthetic 6-step relaxation and checks:
  * Analysis > Forces / Selected forces convergence hand their curves to the
    canvas (they used to stay empty with template axes 0..95), with the
    average first and the maximum second, as the legend says;
  * Energy and Forces convergence still draw after another page
    (Analysis > Local potential) was shown first: the axes must be fitted
    before the redraw, not after;
  * the left control panel of Analysis > VAC is not cropped by the paned;
  * one grouped Analysis menu replaces Electronic / Convergence / Mechanics;
  * the sidebar Analysis page lists the same tools as cards and opens them;
  * the sidebar Help page lists real tools and scripts and copies commands;
  * Database lists Databases / Useful tools / Useful links; Community is a menu right of About;
  * 公众号 (menu bar) and Community › QQ群 / 微信群 open their QR codes in one click.
Run with DISPLAY pointing at an Xvfb server.
"""
import os, sys, time, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'lib'), str(ROOT/'src'), str(ROOT/'test')]

src = (ROOT/'test'/'testVaspTools.py').read_text()
fixtures = {'__file__': str(ROOT/'test'/'testVaspTools.py')}
exec(src.split("class ")[0].split("def run(")[0], fixtures)
step = fixtures['step']
# forces: atoms 1 and 2 along z shrink 5,4,...; atom 3 is the "selected" one
steps = ''.join(step(0.40-0.004*i, -10.0-0.5*(1-0.5**i),
                     ['0.0 0.0 %g' % (5-i), '0.0 0.0 %g' % (5-i),
                      '0.0 %g %g' % (0.3*0.5**i, 0.4*0.5**i)]) for i in range(6))
head = src[src.index("VASPRUN = '''")+len("VASPRUN = '''"):src.index("''' % (step(")]
head = head.replace(' %s\n %s\n', ' '+steps+'\n')

folder = Path(tempfile.mkdtemp(prefix='p4v-conv-'))
(folder/'vasprun.xml').write_text(head)
os.chdir(folder)
sys.argv = ['p4v.py', str(folder/'vasprun.xml')]

from p4vasp.gtk3 import Gtk, Gdk
from p4vasp import scheduler
from p4vasp.applet import getAppletFrame
assert Gtk.init_check()[0], 'no display'

ns = {'__name__': 'convergence_test', '__file__': str(ROOT/'p4v.py')}
exec(compile((ROOT/'p4v.py').read_text().split('\nschedule(init())')[0],
             str(ROOT/'p4v.py'), 'exec'), ns)
errors = []
ns['FrameMessageDriver'].error = lambda self, text: errors.append(text)
ns['schedule'](ns['init']())


def pump(t=1.5):
    end = time.monotonic()+t
    while time.monotonic() < end:
        for _ in range(40):
            next(scheduler())
            if Gtk.events_pending():
                Gtk.main_iteration()
        time.sleep(.01)


pump(6)
frame = getAppletFrame()
frame.root_window.resize(1200, 820)
pump(1)


def open_menu(*path):
    frame.getMenuItem(list(path)).activate()
    pump(2.5)
    return frame.embedded_applet


def curves(applet):
    """y values of every set the canvas will draw."""
    canvas = applet.canvas
    assert canvas is not None, 'no canvas'
    data = canvas.graphdata
    assert data, ('canvas has no data', type(applet).__name__)
    return [[[float(p[1]) for p in s] for s in g] for g in data]


def assert_fitted(applet, ylo, yhi):
    g = applet.world[0]
    assert g.world_xmax < 20, ('x axis not fitted to 6 steps', g.world_xmin, g.world_xmax)
    assert g.world_ymin <= ylo and g.world_ymax >= yhi, \
        ('y axis does not cover the data', g.world_ymin, g.world_ymax, ylo, yhi)
    assert g.world_ymax - g.world_ymin < 10*(yhi-ylo+1), \
        ('y axis far wider than the data', g.world_ymin, g.world_ymax)


# 1. Forces right after start-up
forces = open_menu('Analysis', 'Forces convergence')
(avg, mx), = curves(forces)
assert len(avg) == len(mx) == 6, (len(avg), len(mx))
assert abs(mx[0]-5) < 1e-6 and abs(avg[0]-3.5) < 1e-3, ('first step avg/max', avg[0], mx[0])
assert all(a <= m for a, m in zip(avg, mx)), 'average set must come first'
assert_fitted(forces, min(avg), max(mx))
print('PASS Forces convergence draws avg/max with fitted axes')

# 1b. Forces on the atoms selected in the structure view (from V2, 1.3.0)
from p4vasp.Selection import selection
show = [i for i in forces.menubar.get_children() if i.get_label() == 'Show'][0]
check, = show.get_submenu().get_children()
assert check.get_label() == 'Forces on selected atoms' and check.get_active()
selection().setSelection([(2, 0, 0, 0), (2, 1, 0, 0)])   # atom 3 and one periodic image
selection().notify(None)
pump(2)
(avg, mx, savg, smx), = curves(forces)
expected = [0.5*0.5**i for i in range(6)]
assert all(abs(a-e) < 1e-6 and abs(m-e) < 1e-6 for a, m, e in zip(savg, smx, expected)), (savg, smx)
assert [str(x.legend) for x in forces.world[0].data][2:] == ['average (selected atoms)', 'maximum (selected atoms)']
assert forces.world[0].subtitle.endswith('atoms 3'), forces.world[0].subtitle
check.set_active(False)
pump(2)
assert len(curves(forces)[0]) == 2
check.set_active(True)
selection().setSelection([])
selection().notify(None)
pump(2)
assert len(curves(forces)[0]) == 2
print('PASS Forces convergence: curves for selected atoms follow the selection and the Show switch')

# 2. Selected forces
sel = open_menu('Analysis', 'Selected forces convergence')
(savg, smx), = curves(sel)
assert len(savg) == len(smx) == 6
assert all(a <= m for a, m in zip(savg, smx))
assert smx[0] > 0
print('PASS Selected forces convergence draws')

# 3. Another page first, then Energy and Forces must still be drawn and fitted
open_menu('Analysis', 'Local potential')
energy = open_menu('Analysis', 'Energy convergence')
ys = [y for g in curves(energy) for s in g for y in s]
assert ys and min(ys) < -10, ys[:3]
assert_fitted(energy, min(ys), max(ys))
open_menu('Analysis', 'Local potential')
forces = open_menu('Analysis', 'Forces convergence')
(avg, mx), = curves(forces)
assert_fitted(forces, min(avg), max(mx))
print('PASS Energy/Forces redraw with fitted axes after Local potential')

# 4. VAC control panel is not cropped by the paned
vac = open_menu('Analysis', 'VAC')
paned = vac.xml.get_widget('hpaned1')
left = paned.get_child1()
pump(1)
# every control must end inside the panel (the old add1/add2 packing let
# GTK3 shrink it below its minimum, cutting the labels off on the left)
have = left.get_allocated_width()
for child in left.get_children():
    if not child.get_visible():
        continue
    x = child.translate_coordinates(left, 0, 0)[0]
    assert x >= 0 and x+child.get_allocated_width() <= have, \
        ('VAC control clipped', type(child).__name__, x, child.get_allocated_width(), have)
    assert child.get_allocated_width() >= child.get_preferred_width()[0], \
        ('VAC control squeezed', type(child).__name__)
assert paned.child_get_property(left, 'shrink') is False
print('PASS VAC left panel keeps its minimum width')

# 4b. x-axis titles ("Time (fs)", "Step") fit above the bottom edge
def assert_title_fits(applet):
    canvas = applet.canvas
    for g in applet.world:
        ax = g.xaxis
        if not ax.label or ax.position != "down":
            continue
        below = g.view2screenY(0.0)-g.getScreenYmin()
        need = canvas.fontHeight(ax.label_font)*1.1+canvas.fontHeight(ax.ticklabel_font)*1.3 \
            + canvas.fontDescent(ax.label_font)
        assert below >= need, ('x-axis title clipped', type(applet).__name__, ax.label, below, need)
assert_title_fits(vac)
assert_title_fits(open_menu('Analysis', 'Energy convergence'))
print('PASS x-axis titles fit inside the plot')
for label in ('Energy convergence', 'Forces convergence', 'Selected forces convergence'):
    xa = open_menu('Analysis', label).world[0].xaxis
    assert xa.major >= 1 and xa.major == int(xa.major) and not xa.minor, (label, xa.major, xa.minor)
    assert xa.formatTick(2.0) == '2', (label, xa.formatTick(2.0))
print('PASS Step axes of the convergence plots show whole numbers')
for label in ('Energy convergence', 'Forces convergence'):
    g = open_menu('Analysis', label).world[0]
    n = abs(g.world_ymax-g.world_ymin)/g.yaxis.major
    px = abs(g.getScreenYmax()-g.getScreenYmin())/max(n, 1e-9)
    assert 3 <= n <= 12 and px >= 40, ('Y ticks too dense or too sparse', label, g.yaxis.major, n, px)
print('PASS Y tick labels at least 40 px apart')

# 5. One Analysis menu replaces Electronic / Convergence / Mechanics
names = [i.get_name() for i in frame.menubar.get_children()]
for gone in ('Electronic', 'Convergence', 'Mechanics'):
    assert gone not in names, names
menu = frame.getMenuItem(['Analysis']).get_submenu()
labels = [i.get_label() or '---' for i in menu.get_children()]
assert labels == ['DOS + bands', 'Local DOS+bands control', 'Local potential', 'Dielectric function', '---',
                  'Energy convergence', 'Forces convergence', 'Selected forces convergence', '---',
                  'Vibrations', 'Phonon dispersion', 'VAC', '---', 'STM', '---',
                  'View k-points', 'Phonon k-points path'], labels
assert 'STM Window' not in labels
for label, cls in (('DOS + bands', 'ElectronicApplet'), ('STM', 'STMWindowControlApplet'),
                   ('Vibrations', 'VibrationsApplet')):
    frame.getMenuItem(['Analysis', label]).activate()
    pump(2.5)
    assert type(frame.embedded_applet).__name__ == cls, (label, type(frame.embedded_applet).__name__)
print('PASS Analysis menu holds all analysis tools in groups')

# 6. Sidebar Analysis page: grouped cards, file hints, cards open the tools
labels = [i.get_label() for i in frame.toolbar.get_children() if isinstance(i, Gtk.ToolButton)]
assert labels == ['Open', 'Show', 'Control', 'Build', 'INCAR', 'Analysis', 'AI chat', 'Models', 'Help'], labels
frame.xml.get_widget('astart p4vasp.applet.AnalysisApplet.AnalysisApplet').emit('clicked')
pump(2)
hub = frame.embedded_applet.hub
from p4vasp.gtk3.analysis_hub import menu_order
menu_labels = [i.get_label() or None for i in frame.getMenuItem(['Analysis']).get_submenu().get_children()]
assert menu_labels == menu_order(), (menu_labels, menu_order())
assert [c.label_text for c in hub.cards] == [l for l in menu_order() if l], 'page and menu differ'
assert hub.folder == str(folder), hub.folder
assert hub.card('Energy convergence').found and 'vasprun.xml' in hub.card('Energy convergence').status.get_text()
assert not hub.card('Local potential').found and hub.card('Local potential').status.get_text() == 'Needs LOCPOT'
assert not hub.card('STM').found and not hub.card('Vibrations').found
for label, cls in (('Energy convergence', 'EnergyConvergenceApplet'), ('DOS + bands', 'ElectronicApplet')):
    frame.xml.get_widget('astart p4vasp.applet.AnalysisApplet.AnalysisApplet').emit('clicked'); pump(1.5)
    frame.embedded_applet.hub.card(label).clicked(); pump(2.5)
    assert type(frame.embedded_applet).__name__ == cls, (label, type(frame.embedded_applet).__name__)
print('PASS Analysis page: sidebar, grouped cards, file hints and opening tools')

# 7. Sidebar Help page: mouse/keyboard, tools and scripts, all real
from p4vasp.gtk3.help_page import SECTIONS
from p4vasp.vasp_tools_launcher import COMMANDS
frame.xml.get_widget('astart p4vasp.applet.HelpApplet.HelpApplet').emit('clicked'); pump(2)
assert type(frame.embedded_applet).__name__ == 'HelpApplet'
page = frame.embedded_applet.page
titles = [t for t, _, _ in SECTIONS]
for needed in ('Mouse in the structure view', 'Keyboard in the structure view',
               'Command-line tools (no window)', 'Scripts in the p4vasp folder'):
    assert needed in titles, titles
rows = {t: r for t, _, r in SECTIONS}
tools = [c.split()[1] for c, _ in rows['Command-line tools (no window)'] if c.startswith('p4v ')]
known = set(COMMANDS) | {'tools', 'pp', 'relax', 'bulk', 'DOSCAR', 'POSCAR'}
assert set(tools) <= known, set(tools) - known
assert set(COMMANDS) <= set(tools), 'tool missing on the Help page: %s' % (set(COMMANDS) - set(tools))
for script, _ in rows['Scripts in the p4vasp folder']:
    assert (ROOT / script).is_file(), script
page.copy_buttons['p4v energy'].clicked(); pump(.5)
assert Gtk.Clipboard.get(Gdk.SELECTION_CLIPBOARD).wait_for_text() == 'p4v energy'
print('PASS Help page: sections, every tool and script exists, Copy works')

assert not [e for e in errors if 'Traceback' in e], errors
# 8. Database menu: three pages; Community moved to About
labels = [i.get_label() for i in frame.getMenuItem(['Database']).get_submenu().get_children()]
assert labels == ['Databases', 'Useful tools', 'Useful links'], labels
for label, cls in (('Databases', 'DBApplet'), ('Useful tools', 'UsefulToolsApplet'), ('Useful links', 'UsefulLinksApplet')):
    frame.getMenuItem(['Database', label]).activate(); pump(1.5)
    assert type(frame.embedded_applet).__name__ == cls, (label, type(frame.embedded_applet).__name__)
about = [i.get_label() for i in frame.getMenuItem(['About']).get_submenu().get_children()]
assert about == ['About p4vasp', 'License agreement', 'Acknowledgment', 'Check for updates…'], about
# Community is its own menu right of About (2026-12-15): QQ群, 微信群, All QR codes.
names = [i.get_name() for i in frame.menubar.get_children()]
i = names.index('About')
assert names[i:i+4] == ['About', 'Community', '公众号', '使用教程'], names   # an Update item may follow
inside = [i.get_name() for i in frame.getMenuItem(['Community']).get_submenu().get_children()]
assert inside[0:2] == ['QQ群', '微信群'] and inside[-1] == 'All QR codes' and len(inside) == 4, inside
before = set(Gtk.Window.list_toplevels())
frame.getMenuItem(['Community', 'All QR codes']).activate(); pump(1)
dialog = [w for w in Gtk.Window.list_toplevels() if w not in before and isinstance(w, Gtk.Dialog) and w.get_visible()][0]
assert dialog.get_title() == 'Community' and len(dialog.page.buttons) == 6
dialog.response(Gtk.ResponseType.CLOSE); pump(.5)
print('PASS Database menu (Databases, Useful tools, Useful links) and the Community menu')

# 9. 公众号 on the bar, QQ群 / 微信群 in Community open their QR codes directly
from p4vasp.gtk3 import community
for path, expect in ((['公众号'], ['微信公众号']), (['Community', 'QQ群'], ['QQ群', 'QQ群 VI', 'QQ群 V', 'QQ群 I']), (['Community', '微信群'], ['微信'])):
    label = path[-1]
    item = frame.getMenuItem(path)
    assert item.get_submenu() is None
    before = set(Gtk.Window.list_toplevels())
    item.activate(); pump(.8)
    new = [w for w in Gtk.Window.list_toplevels() if w not in before and isinstance(w, Gtk.Dialog) and w.get_visible()]
    assert len(new) == 1, (label, new)
    window = new[0]
    if len(expect) == 1:
        assert isinstance(window, community.QRViewer) and window.get_title().startswith(expect[0]), window.get_title()
        assert window.image.get_pixbuf() is not None
    else:
        # QQ群: the QQ groups side by side, each card clickable, number copyable
        assert window.get_title() == label and len(window.page.buttons) == 4
        assert len(window.page.copy_buttons) == 4
        window.page.copy_buttons[1].clicked()
        assert Gtk.Clipboard.get(Gdk.SELECTION_CLIPBOARD).wait_for_text() == '1140206432'
        window.page.copy_buttons[3].clicked()
        assert Gtk.Clipboard.get(Gdk.SELECTION_CLIPBOARD).wait_for_text() == '217821116'
        xs = [b.translate_coordinates(window, 0, 0) for b in window.page.buttons]
        assert xs[0][0] < xs[1][0] < xs[2][0] < xs[3][0] and max(y for x, y in xs)-min(y for x, y in xs) < 40, xs   # one row
    if os.environ.get('P4V_SHOT') and label == 'QQ群':
        pump(.5); v = window.get_window()
        Gdk.pixbuf_get_from_window(v, 0, 0, v.get_width(), v.get_height()).savev(os.environ['P4V_SHOT']+'/qq.png', 'png', [], [])
    window.response(Gtk.ResponseType.CLOSE); pump(.3)
print('PASS 公众号 and Community › QQ群 / 微信群 open their QR codes')
item = frame.getMenuItem(['使用教程'])
assert item.get_submenu() is None
before = set(Gtk.Window.list_toplevels())
item.activate(); pump(.8)
new = [w for w in Gtk.Window.list_toplevels() if w not in before and isinstance(w, Gtk.Dialog) and w.get_visible()]
assert len(new) == 1, new
uris = [l.get_uri() for l in new[0].links]
assert uris == ['https://www.bigbrosci.com', 'https://www.bigbrosci.cn'], uris
assert all(l.get_mapped() for l in new[0].links)
if os.environ.get('P4V_SHOT'):
    pump(.5); w = frame.root_window.get_window()
    Gdk.pixbuf_get_from_window(w, 0, 0, w.get_width(), 60).savev(os.environ['P4V_SHOT']+'/menubar.png', 'png', [], [])
    v = new[0].get_window()
    Gdk.pixbuf_get_from_window(v, 0, 0, v.get_width(), v.get_height()).savev(os.environ['P4V_SHOT']+'/tutorial.png', 'png', [], [])
new[0].response(Gtk.ResponseType.CLOSE); pump(.3)
print('PASS 使用教程 menu bar item opens the bigbrosci.com / bigbrosci.cn links')
print('PASS: convergence plots, fit-then-redraw, VAC panel, Analysis menu and page, Help page, Database and About menus')
os._exit(0)
