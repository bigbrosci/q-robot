"""V2 (GTK4) phase 2, modelling group batch 3: 吸附.

Substrate and adsorbate come from open tabs; anchors and sites from the tabs'
selection (取选择) or typed indices; single binding along the surface normal,
dual binding with the rigid turn of 1.x; site names; stale indices cleared when
a tab changes or closes; result in a new unsaved tab.

Under Broadway or Xvfb only (see gtk4_harness.py). Optional argv[1]: screenshot folder.
"""
import math
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 modelling: adsorption')
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.Structure import physical_geometry  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-ads-'))
slab = work/'slab'/'POSCAR'
slab.parent.mkdir()
slab.write_text('slab\n1.0\n5 0 0\n0 5 0\n0 0 20\nCu\n4\nCartesian\n'
                '0 0 5\n2.5 0 5\n0 2.5 5\n2.5 2.5 5\n')
co = work/'co'/'POSCAR'
co.parent.mkdir()
co.write_text('CO\n1.0\n10 0 0\n0 10 0\n0 0 10\nC O\n1 1\nCartesian\n5 5 5\n5 5 6.128\n')
dimer = work/'dimer'/'POSCAR'
dimer.parent.mkdir()
dimer.write_text('O2\n1.0\n10 0 0\n0 10 0\n0 0 10\nO\n2\nCartesian\n4 5 5\n6.5 5 5\n')


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def wait_loaded(window):
    for _ in range(200):
        pump(.05)
        if window.loading == 0:
            break
    pump(.3)


def close(a, b, tol=1e-6):
    return all(abs(x-y) <= tol for x, y in zip(a, b))


app = start_app(P4vaspApp())
window = app.window
window.set_default_size(1280, 900)
for path in (slab, co, dimer):
    window.open_paths([str(path)]); wait_loaded(window)
views = [window.tabs.get_nth_page(i).get_child() for i in range(1, 4)]
slab_view, co_view, dimer_view = views
window.select_section('model')
panel = window.model_panel
panel.show('adsorption'); pump(.3)
page = panel.adsorption_page
assert page.substrate.views == views and page.substrate.view() is None and not page.place_button.get_sensitive()

page.substrate.select(slab_view)
page.species.select(co_view); pump(.1)
assert page.place_button.get_sensitive()
assert page.capture(page.site, page.substrate) is None and page.status.has_css_class('error')  # nothing selected
slab_view.set_selection([0, 1])
co_view.set_selection([0])
assert page.capture(page.site, page.substrate) == [0, 1] and page.site.get_text() == '0 1'
assert page.site.row.get_subtitle() == '桥位'
page.site.set_text('0'); pump(.05)
assert page.site.row.get_subtitle() == '顶位'
page.capture(page.anchors, page.species)
assert page.anchors.get_text() == '0' and page.anchors.row.get_subtitle() == '1 个原子'
page.site.set_text('0 9'); pump(.05)
assert page.site.row.get_subtitle() == '吸附位序号超出范围', page.site.row.get_subtitle()
page.site.set_text('0 1 2'); pump(.05)
assert page.site.row.get_subtitle() == '三重空位'
page.site.set_text('0')

pages = window.tabs.get_n_pages()
view = page.place(); pump(.2)
assert window.tabs.get_n_pages() == pages+1 and window.current_view() is view
document = view.document
assert document['title'] == 'co/POSCAR 吸附于 slab/POSCAR', document['title']
assert document['modified'] and document['path'] is None
points, cell = physical_geometry(document['structure'])
assert len(points) == 6 and close(cell[2], [0, 0, 20])
assert document['data']['symbols'] == ['Cu']*4+['C', 'O'], document['data']['symbols']
assert close(points[4], [0, 0, 7]) and close(points[5], [0, 0, 8.128]), points[4:]
print('PASS single binding: tabs as sources, 取选择, site names, anchor 2 Å above the top site, new tab')

page.distance.set_text('-1')
assert page.place() is None and page.status.get_text() == '距离要是正数（Å）'
page.distance.set_text('abc')
assert page.place() is None and '数字' in page.status.get_text()
page.distance.set_text('2.0')
page.species.select(slab_view); pump(.05)
assert page.anchors.get_text() == '', 'another adsorbate tab clears its indices'
assert page.place() is None and '不同的标签' in page.status.get_text()
print('PASS errors: distance, same tab, stale indices cleared')

# Dual binding: O2 along x turned onto the bridge 0-1 (also along x), 2 Å above.
window.tabs.set_selected_page(window.tabs.get_page(dimer_view)); pump(.1)
page.species.select(dimer_view)
page.dual_mode.set_active(True); pump(.1)
assert page.fields.get_visible_child_name() == 'dual'
page.a1.set_text('0'); page.b1.set_text('1'); page.a2.set_text('0'); page.b2.set_text('1')
view = page.place(); pump(.2)
points, _ = physical_geometry(view.document['structure'])
assert close(points[4], [-0.0, 0, 7]) and close(points[5], [2.5, 0, 7]), points[4:]
assert page.status.get_text().startswith('已双点吸附')
page.b2.set_text('3')  # diagonal: 3.54 Å against the 2.5 Å O–O
view = page.place(); pump(.2)
points, _ = physical_geometry(view.document['structure'])
assert '离目标' in page.status.get_text()
assert abs(math.dist(points[4], points[5])-2.5) < 1e-9, 'molecule geometry kept'
page.a1.set_text('0 1')
assert page.place() is None and '各填一个' in page.status.get_text()
shot(window, 'v2-model-adsorption.png')
print('PASS dual binding: rigid turn onto two sites, spacing mismatch reported, one atom per anchor')

window.tabs.close_page(window.tabs.get_page(dimer_view)); pump(.3)
assert page.species.view() is None and page.a1.get_text() == '' and not page.place_button.get_sensitive()
assert dimer_view not in page.substrate.views
print('PASS closing the adsorbate tab clears the choice and its indices')

assert any(c.label == '吸附（放置分子）' for c in window.search.commands)
print('V2 modelling adsorption: OK')
