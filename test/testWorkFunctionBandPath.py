"""1.x Local potential work function and k-point band path (features from V2, 1.2.0).

Synthetic folder: cubic cell, LOCPOT whose plane average along z peaks at 5 eV,
OUTCAR with E-fermi -1.25 eV, and a line-mode KPOINTS G-X-M|R-G. Runs the real
Local potential applet and the GLUT k-point viewer (needs an X display).
"""
import os
import shutil
import sys
import tempfile
from io import StringIO

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
os.environ['P4VASP_LANGUAGE'] = 'en'

folder = tempfile.mkdtemp(prefix='p4vasp-wf-')
nx, ny, nz = 2, 2, 10
profile = [-3., -2., -1., 1., 3., 5., 3., 1., -1., -2.]
with open(os.path.join(folder, 'LOCPOT'), 'w') as f:
    f.write('slab\n1.0\n4 0 0\n0 4 0\n0 0 20\nH\n1\nDirect\n0 0 0.1\n\n%d %d %d\n' % (nx, ny, nz))
    values = [profile[k]+(0.5 if (i+j) % 2 else -0.5) for k in range(nz) for j in range(ny) for i in range(nx)]
    for n in range(0, len(values), 5):
        f.write(' '.join('%.6E' % v for v in values[n:n+5])+'\n')
with open(os.path.join(folder, 'OUTCAR'), 'w') as f:
    f.write(' E-fermi :  -1.2500     XC(G=0): -1.0\n')
with open(os.path.join(folder, 'KPOINTS'), 'w') as f:
    f.write('path\n20\nLine-mode\nReciprocal\n0 0 0 ! G\n0.5 0 0 ! X\n\n0.5 0 0 ! X\n0.5 0.5 0 ! M\n\n'
            '0.5 0.5 0.5 ! R\n0 0 0 ! \\Gamma\n')

from p4vasp.gtk3 import Gtk, GLib
from p4vasp.SystemPM import SetupPM
from p4vasp import locpot_data, brillouin
import p4vasp.applet.LocalPotentialApplet as lpmod
from p4vasp.applet.KpointsViewerApplet import KpointsViewerApplet


def system():
    s = SetupPM()
    s.add('URL', os.path.join(folder, 'vasprun.xml'))
    s.add('PATH', folder)
    s.INITIAL_STRUCTURE.read(StringIO('slab\n1\n4 0 0\n0 4 0\n0 0 20\nH\n1\nDirect\n0 0 0.1\n'))
    s.add('KPOINT_LIST', [[0, 0, 0], [.5, 0, 0]])
    return s


# shared module: E_F from OUTCAR
assert locpot_data.fermi_level(folder) == (-1.25, 'OUTCAR')

# Local potential applet: average curve, vacuum level 5 eV at z = 10 Å, work function 6.25 eV
messages = []
import p4vasp
real_msg = p4vasp.msg()
real_msg.message = lambda text, _m=real_msg.message: (messages.append(text), _m(text))
from p4vasp.GraphPM import createGraph
applet = lpmod.LocalPotentialApplet()
applet.system = system()
applet.world = createGraph('locpot')
applet.coord = 2
for _ in applet.updateSystemGen():
    pass
sets = {str(x.legend): x.data for x in applet.world[0].data}
assert set(sets) == {'minimum', 'average', 'maximum', 'Vacuum level', 'E_F'}, sorted(sets)
assert [round(y, 6) for _, y in sets['average']] == profile, sets['average']
assert sets['Vacuum level'] == [(0.0, 5.0), (20.0, 5.0)] and sets['E_F'] == [(0.0, -1.25), (20.0, -1.25)]
levels = applet.levels
assert abs(levels['vacuum']-5) < 1e-9 and abs(levels['position']-10) < 1e-9, levels
assert abs(levels['work_function']-6.25) < 1e-9 and levels['source'] == 'OUTCAR', levels
assert applet.world[0].subtitle.endswith('Φ ≈ 6.250 eV'), applet.world[0].subtitle
assert any('work function ≈ 6.2500 eV' in m for m in messages), messages
assert any('vacuum level estimate): 5.0000 eV, at 10.000 Å' in m for m in messages), messages
# switch off the marks: only the three 1.x curves, work function still given
applet.mark_levels = False
applet.world = createGraph('locpot')
for _ in applet.updateSystemGen():
    pass
assert [str(x.legend) for x in applet.world[0].data] == ['minimum', 'average', 'maximum']
assert abs(applet.levels['work_function']-6.25) < 1e-9
# no OUTCAR: vacuum level only, no work function
os.rename(os.path.join(folder, 'OUTCAR'), os.path.join(folder, 'OUTCAR.off'))
applet.mark_levels = True
applet.world = createGraph('locpot')
for _ in applet.updateSystemGen():
    pass
assert [str(x.legend) for x in applet.world[0].data] == ['minimum', 'average', 'maximum', 'Vacuum level']
assert applet.levels['work_function'] is None and any('E_F not found' in m for m in messages)
print('PASS Local potential: vacuum level, E_F, work function, marks on/off, missing E_F')

# k-point viewer: band path from the line-mode KPOINTS
path = brillouin.parse_kpoints(open(os.path.join(folder, 'KPOINTS')).read())['path']
assert [(a, b) for _, _, a, b in path] == [('Γ', 'X'), ('X', 'M'), ('R', 'Γ')], path
assert Gtk.init_check()[0]


def pump():
    import time
    for _ in range(40):
        while Gtk.events_pending():
            Gtk.main_iteration_do(False)
        time.sleep(.005)


viewer = KpointsViewerApplet()
viewer.celltype = viewer.SUPERCELL
viewer.setSystem(system())
pump()
paint = viewer.paint
assert paint is not None and paint.window
assert [t for _, t in paint.labels] == ['Γ', 'X', 'M', 'R'], paint.labels
x = paint.labels[1][0]
# X = 0.5 b1, b1 = 1/4 1/Å, viewer scale 10
assert abs(float(x[0])-1.25) < 1e-6 and abs(float(x[1])) < 1e-9, x
assert any('Band path from KPOINTS: Γ–X–M|R–Γ' in m for m in messages), messages
from OpenGL.GL import glReadPixels, glReadBuffer, GL_BACK, GL_RGB, GL_UNSIGNED_BYTE
from OpenGL.GLUT import glutSetWindow
import p4vasp.paint3d.OpenGLPaint3D as glpaint
# Draw once into the back buffer without swapping, then read it (the front buffer
# reads back black under Xvfb).
paint.zoom = 1
paint.lastx, paint.lasty = 30, 20
glutSetWindow(paint.window)
swap = glpaint.glutSwapBuffers
glpaint.glutSwapBuffers = lambda: None
try:
    paint.draw()
    glReadBuffer(GL_BACK)
    pixels = bytes(glReadPixels(0, 0, paint.width, paint.height, GL_RGB, GL_UNSIGNED_BYTE))
finally:
    glpaint.glutSwapBuffers = swap
magenta = sum(1 for n in range(0, len(pixels), 3) if pixels[n] > 150 and pixels[n+1] < 80 and pixels[n+2] > 150)
white = sum(1 for n in range(0, len(pixels), 3) if pixels[n] > 240 and pixels[n+1] > 240 and pixels[n+2] > 240)
from PIL import Image; Image.frombytes("RGB", (paint.width, paint.height), pixels).transpose(Image.FLIP_TOP_BOTTOM).save(os.environ.get("P4VASP_TEST_PNG", os.devnull+".png") if os.environ.get("P4VASP_TEST_PNG") else os.path.join(tempfile.gettempdir(), "p4vasp-bandpath.png"))
assert magenta > 50 and white > 20, (magenta, white)
viewer.dmenu(viewer.BAND_PATH)
assert viewer.show_band_path is False and paint.labels == []
viewer.dmenu(viewer.PRIMITIVE_CELL)  # no primitive cell here: falls back to the supercell
viewer.dmenu(viewer.BAND_PATH)
assert len(viewer.paint.labels) == 4
viewer.destroyApplet()
pump()
shutil.rmtree(folder)
print('PASS k-point viewer: band path lines, special points and labels from KPOINTS, on/off')
