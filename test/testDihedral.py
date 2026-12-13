"""Dihedral angles: p4vasp.matrix.dihedral is the signed IUPAC angle (1.0.9 fix).

Before 1.0.9, Measure, Show (old) and Edit sub-Z-matrix printed 180° minus the
unsigned angle (trans showed 0°, cis 180°). Edit sub-Z-matrix also places the
fourth atom so that the dihedral read back equals the one entered.
"""
from math import pi
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from p4vasp.matrix import Vector, dihedral  # noqa: E402

a, b, c = Vector(0, 1, 0), Vector(0, 0, 0), Vector(1, 0, 0)
assert dihedral(a, b, c, Vector(1, -1, 0)) == 180.  # trans
assert dihedral(a, b, c, Vector(1, 1, 0)) == 0.     # cis
assert abs(dihedral(a, b, c, Vector(1, 0, 1))-90.) < 1e-12   # clockwise along b->c: positive
assert abs(dihedral(a, b, c, Vector(1, 0, -1))+90.) < 1e-12
assert abs(dihedral(Vector(1, 0, -1), c, b, a)+90.) < 1e-12, 'reversed order keeps the sign'
for bad in ((a, b, b, Vector(1, 0, 0)), (Vector(-1, 0, 0), b, c, Vector(2, 0, 1))):
    try:
        dihedral(*bad)
    except ValueError:
        pass
    else:
        raise AssertionError('undefined dihedral accepted')
print('PASS signed dihedral: trans 180, cis 0, sign, undefined cases')

try:
    from p4vasp.applet.EditSubZMatApplet import rot
except Exception as error:  # GTK3 missing
    print('SKIP sub-Z-matrix round trip (%s)' % str(error).splitlines()[0])
else:
    normal = (c-b).cross(a-b).normal()
    start = rot(c, normal, c-(c-b), 109.5*pi/180.)
    for wanted in (0., 60., 120., 180., -60., -120., -179.):
        placed = rot(c, c-b, start, -wanted*pi/180.)
        got = dihedral(a, b, c, placed)
        assert abs((got-wanted+180.) % 360.-180.) < 1e-9, (wanted, got)
    print('PASS Edit sub-Z-matrix places the dihedral it shows')
print('dihedral: OK')
