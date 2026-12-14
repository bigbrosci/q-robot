"""V2 (GTK4) phase 2, 分析 group, batch 5: two-dimensional STM from PARCHG.

Synthetic slab (dos_projected_fixtures POSCAR folder) plus a small PARCHG whose
density decays above two surface atoms. Checks: volumetric_data (VASP 5 names,
Cartesian / Direct positions); stm_data constant height = grid plane, constant
current equal to a direct port of 1.x STMSearchProcess (linear and cubic,
1.x searches down from the lowest-average plane, missing columns give 0), in-plane
frame of a skewed cell, upsampling keeps grid values, smoothing keeps the mean,
1.x isovalue slider, surface atoms; plot_model Image (grey levels, contrast
functions, inverse, value at a point, CSV, PNG export); the page (entry hint,
file list, modes, direction, plane slider, isovalue entry, limits, contrast,
inverse, repeat, atoms, post-processing, zoom kept while only the colours
change) and the message for a folder without PARCHG. Under Broadway or Xvfb
only. Optional argv[1]: screenshot folder.
"""
import math
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 analysis: STM')
import numpy as np  # noqa: E402
from dos_projected_fixtures import projected_calculation  # noqa: E402
from p4vasp import plot_model, stm_data, volumetric_data  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402
from p4vasp.gtk4.plot_view import PlotTab  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-stm-')).resolve()
folder = projected_calculation(work/'slab', spin=False, xml=True)
(work/'plain').mkdir()
(work/'plain'/'POSCAR').write_text((folder/'POSCAR').read_text())
NX, NY, NZ = 12, 10, 30
A, C = 5.0, 15.0
ATOMS = ((0.25, 0.25, 0.30), (0.75, 0.75, 0.25))  # fractional; the first is the top atom (4.5 Å)


def density():
    x, y, z = np.meshgrid(np.arange(NX)/NX, np.arange(NY)/NY, np.arange(NZ)/NZ, indexing='ij')
    rho = np.zeros((NX, NY, NZ))
    for fx, fy, fz in ATOMS:
        dx = ((x-fx+.5) % 1-.5)*A
        dy = ((y-fy+.5) % 1-.5)*A
        dz = ((z-fz+.5) % 1-.5)*C
        rho += np.exp(-np.sqrt(dx*dx+dy*dy+dz*dz)/0.8)
    return rho


RHO = density()


def parchg(cartesian=False):
    lines = ['slab parchg', '1.0', ' %g 0 0' % A, ' 0 %g 0' % A, ' 0 0 %g' % C, ' Fe Ni', ' 1 1',
             'Cartesian' if cartesian else 'Direct']
    for fx, fy, fz in ATOMS:
        lines.append(' %g %g %g' % ((fx*A, fy*A, fz*C) if cartesian else (fx, fy, fz)))
    flat = RHO.transpose(2, 1, 0).ravel()
    body = '\n'.join(' '.join('%.8e' % v for v in flat[i:i+5]) for i in range(0, flat.size, 5))
    return '\n'.join(lines)+'\n\n %d %d %d\n' % (NX, NY, NZ)+body+'\n'


(folder/'PARCHG').write_text(parchg())
(folder/'PARCHG.0002.ALLK').write_text(parchg(cartesian=True))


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


def port(data, n0, value, length, cubic):
    """1.x STMSearchProcess getHeightFast / getHeightFastCubic, point by point."""
    n, m, nz = data.shape
    out = np.zeros((n, m))
    for I in range(n):
        for J in range(m):
            def g(i):
                return data[I, J, i % nz]
            i1 = next((i for i in range(n0, n0-nz-1, -1) if g(i) >= value), None)
            if i1 is None:
                continue
            if not cubic:
                y1, y2 = g(i1), g(i1+1)
                out[I, J] = i1*length/nz if y2 == y1 else (i1+(value-y1)/(y2-y1))*length/nz
                continue
            y0, y1, y2, y3 = (g(i1+k) for k in (-1, 0, 1, 2))
            a, b = 0.5*(-y0+3*y1-3*y2+y3), 0.5*(2*y0-5*y1+4*y2-y3)
            c, d = 0.5*(y2-y0), y1-value
            p = (3*a*c-b*b)/(9*a*a)
            q = b**3/(27*a**3)-b*c/(6*a*a)+d/(2*a)
            D = q*q+p**3
            if D >= 0:
                u, v = -q+math.sqrt(D), -q-math.sqrt(D)
                t = math.copysign(abs(u)**(1/3), u)+math.copysign(abs(v)**(1/3), v)-b/(3*a)
            else:
                r = math.copysign(math.sqrt(abs(p)), q)
                o = math.acos(q/r**3)
                xs = [-2*r*math.cos(o/3)-b/(3*a), 2*r*math.cos(o/3-math.pi/3)-b/(3*a),
                      2*r*math.cos(o/3+math.pi/3)-b/(3*a)]
                t = next((x for x in xs if 0 <= x <= 1), xs[0])
            out[I, J] = (i1+t)*length/nz
    return out


# ---- data modules without GTK -------------------------------------------------
volume = stm_data.read(str(folder/'PARCHG'))
assert volume['symbols'] == ['Fe', 'Ni'] and volume['grid'] == [NX, NY, NZ]
assert np.allclose(volume['data'], RHO, rtol=1e-7)
other = volumetric_data.read(str(folder/'PARCHG.0002.ALLK'))
assert np.allclose(other['positions'], volume['positions'])
assert np.array_equal(stm_data.height_plane(volume, 2, 13), volume['data'][:, :, 13])
assert stm_data.height_plane(volume, 0, 2).shape == (NY, NZ)
n0 = stm_data.vacuum_plane(volume, 2)
assert n0 == int(volume['data'].mean(axis=(0, 1)).argmin())
for cubic in (False, True):
    for value in (0.05, 0.2):
        heights = stm_data.current_plane(volume, 2, value, cubic=cubic)
        assert np.abs(heights-port(volume['data'], n0, value, C, cubic)).max() < 1e-9, (cubic, value)
heights = stm_data.current_plane(volume, 2, 0.05)
peak = np.unravel_index(heights.argmax(), heights.shape)
assert abs(peak[0]-3) <= 1 and abs(peak[1]-2.5) <= 1, peak  # the image is highest over the top atom
missing, found = stm_data.current_plane(volume, 2, 10., with_found=True)
assert not found.any() and not missing.any(), 'no value that large: height 0 as 1.x'
skew = dict(volume, lattice=np.array([[4., 0, 0], [2., 3., 0], [0.5, 0, 10.]]))
geometry = stm_data.frame(skew, 2)
assert geometry['u'] == (4., 0.) and np.allclose(geometry['v'], (2., 3.)) and geometry['length'] == math.sqrt(100.25)
plane = volume['data'][:, :, 10]
up = stm_data.upsample(plane, 3)
assert up.shape == (3*NX, 3*NY) and np.allclose(up[::3, ::3], plane)
smoothed = stm_data.smooth(plane, (A, 0), (0, A), 0.6)
assert abs(smoothed.mean()-plane.mean()) < 1e-12 and smoothed.max() < plane.max()
assert stm_data.smooth(plane, (A, 0), (0, A), 0) is plane
assert abs(stm_data.isovalue(volume, 10)-volume['sigma']*math.exp(-1.5)) < 1e-15
assert [a[0] for a in stm_data.atoms(volume, 2, 0.5)] == ['Fe']
assert [a[0] for a in stm_data.atoms(volume, 2, 1.0)] == ['Fe', 'Ni']
assert np.allclose(stm_data.atoms(volume, 2, 1.0)[1][1:], (3.75, 3.75, 3.75))
assert abs(stm_data.top_height(volume, 2)-4.5) < 1e-12

image = plot_model.Image([[0., 1.], [2., 4.]], (2., 0.), (0., 2.), (2, 2), 0., 4.)
assert np.allclose(image.levels([0., 2., 4., 8.]), [0., .5, 1., 1.])
assert np.allclose(plot_model.Image([[0., 4.]], (1, 0), (0, 1), inverse=True).levels([0., 4.]), [1., 0.])
assert np.allclose(plot_model.clamp(np.array([0., .5, 1.]), 'cos'), [0., .5, 1.])
assert abs(plot_model.clamp(np.array([.5]), 'atan')[0]-.5) < 1e-12 and plot_model.clamp(np.array([.5]), 'fermi')[0] == .5
assert image.value_at(1.0, 0.) == 2. and image.value_at(3.9, 0.1) == 0. and image.value_at(2.9, 1.1) == 4.  # periodic, nearest grid point
plot = plot_model.Plot('stm', 'x (Å)', 'y (Å)', [plot_model.Series('Fe', [1.], [1.], line=False, marker=5)], image=image)
assert plot.extent()[:2] == plot_model.padded([0, 4, 4, 0, 1], 0.02)
assert plot.csv().splitlines()[0].startswith('图像: x (Å),图像: y (Å),图像: 值') and len(plot.csv().splitlines()) == 5
assert plot_model.export(plot, work/'stm.png') == 'png' and (work/'stm.png').stat().st_size > 1000
print('PASS data: PARCHG read, constant height, constant current = 1.x port (linear, cubic), frame, '
      'upsample, smoothing, atoms; image levels, contrast, CSV, export')

# ---- the page ------------------------------------------------------------------
app = start_app(P4vaspApp())
window = app.window
panel = window.analysis_panel
window.open_file(str(folder/'POSCAR'))
assert wait(lambda: window.loading == 0 and window.current_view() is not None)
window.select_section('analysis'); pump(.3)
assert panel.rows['stm'].get_activatable() and panel.rows['stm'].get_subtitle() == '有 PARCHG'
[c for c in window.search.search('恒流') if c.label == 'STM（二维）'][0].run(); pump(.2)
page = panel.stm_page
assert panel.stack.get_visible_child() is page
assert wait(lambda: page.data is not None), page.source.get_text()
files = page.file.get_model()
assert [files.get_string(i) for i in range(files.get_n_items())] == ['PARCHG', 'PARCHG.0002.ALLK']
assert page.current_group.get_visible() and not page.height_group.get_visible()
assert page.iso_entry.get_text() == '%.4g' % volume['sigma']
pages = window.tabs.get_n_pages()
page.draw_button.emit('clicked'); pump(.3)
tab = window.tabs.get_selected_page().get_child()
assert isinstance(tab, PlotTab) and tab.plot_key == 'stm' and window.tabs.get_n_pages() == pages+1
plot = tab.view.plot
assert plot.image is not None and plot.image.repeat == (2, 2) and plot.image.label == '高度 (Å)'
assert np.allclose(plot.image.values, stm_data.current_plane(volume, 2, volume['sigma']))
assert [s.name for s in plot.series] == ['Fe', 'Ni'] and len(plot.series[0].x) == 4  # 2 × 2 cells
assert '恒流，等值密度' in page.summary.get_text() and '12 × 10 点' in page.summary.get_text()
assert page.lo_entry.get_text() == '%.6g' % plot.image.lo and not page.lo_entry.get_sensitive()
page.atoms_switch.set_active(False); pump(.2)  # markers would catch the pointer in a small window
image_plot = tab.view.plot
assert wait(lambda: tab.view.frame is not None and tab.view.frame_plot is image_plot)
point = tab.view.frame.to_device(2.5, 0.5)
tab.view._motion(None, *point)
expected = '：高度 (Å) %.6g' % image_plot.image.value_at(*tab.view.frame.to_data(*point))
assert tab.status.get_text().endswith(expected), (tab.status.get_text(), expected)
page.atoms_switch.set_active(True); pump(.2)
shot(window, 'v2_stm_current.png')

# zoom kept while only colours change; reset for a new direction
tab.view.view = (0., 4., 0., 4.)
page.inverse.set_active(True); pump(.2)
assert tab.view.view == (0., 4., 0., 4.) and tab.view.plot.image.inverse
page.contrast.set_selected(2); pump(.2)
assert tab.view.plot.image.contrast == 'atan' and tab.view.view == (0., 4., 0., 4.)
page.iso_entry.set_text('0.05'); page.iso_entry.emit('activate'); pump(.2)
assert np.allclose(tab.view.plot.image.values, stm_data.current_plane(volume, 2, 0.05))
page.interpolation.set_selected(1); pump(.2)
assert np.allclose(tab.view.plot.image.values, stm_data.current_plane(volume, 2, 0.05, cubic=True))
page.auto.set_active(False); pump(.1)
page.lo_entry.set_text('3'); page.hi_entry.set_text('6'); page.hi_entry.emit('activate'); pump(.2)
assert (tab.view.plot.image.lo, tab.view.plot.image.hi) == (3., 6.)
page.repeat1.set_value(3); pump(.2)
assert tab.view.view is None and tab.view.plot.image.repeat == (3, 2), 'a new cell count fits again'
page.atoms_switch.set_active(False); pump(.2)
assert tab.view.plot.series == []
page.upsample.set_value(2); pump(.2)
assert tab.view.plot.image.values.shape == (2*NX, 2*NY)
page.sigma.set_value(0.3); pump(.2)
page.upsample.set_value(1); page.sigma.set_value(0); page.auto.set_active(True); page.inverse.set_active(False); pump(.2)
print('PASS constant current: isovalue, cubic, limits, contrast, inverse, repeat, atoms, post-processing, zoom')

page.mode.set_selected(1); pump(.2)
assert page.height_group.get_visible() and not page.current_group.get_visible()
start = page.plane()
assert start == int(round((4.5+2.0)/C*NZ)), start
assert '6.50 Å（平面 13）' == page.plane_label.get_text(), page.plane_label.get_text()
assert np.array_equal(tab.view.plot.image.values, volume['data'][:, :, 13])
assert tab.view.plot.image.label == '密度（文件原值）'
page.plane_scale.set_value(10); pump(.2)
assert np.array_equal(tab.view.plot.image.values, volume['data'][:, :, 10])
page.direction.set_selected(0); pump(.2)
assert tab.view.plot.image.values.shape == (NY, NZ) and tab.view.plot.xlabel.endswith('沿 b)')
page.direction.set_selected(2); pump(.2)
shot(window, 'v2_stm_height.png')
page.file.set_selected(1); pump(.1)
assert wait(lambda: page.data is not None and page.path.endswith('PARCHG.0002.ALLK')), page.source.get_text()
assert page.mode.get_selected() == 1 and np.allclose(tab.view.plot.image.values, volume['data'][:, :, 13])
print('PASS constant height: plane above the top atom, slider, direction, second PARCHG file')

window.open_file(str(work/'plain'/'POSCAR'))
assert wait(lambda: window.loading == 0 and (window.current_document() or {}).get('path', '').endswith('plain/POSCAR'))
window.select_section('analysis'); panel.show('list'); pump(.3)
assert panel.rows['stm'].get_subtitle() == '需要 PARCHG（这个文件夹里没有）', panel.rows['stm'].get_subtitle()
panel.show('stm'); pump(.2)
assert wait(lambda: '读不到数据' in page.source.get_text()), page.source.get_text()
assert 'LPARD' in page.source.get_text() and not page.draw_button.get_sensitive()
print('PASS missing PARCHG: hint and message')
print('ALL PASS')
