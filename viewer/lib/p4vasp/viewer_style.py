"""Shared ball-and-stick appearance; never change scientific atom data."""
import math

# Native interactive tessellation: ~70% of the former 32 segments.
# Independent image-export quality presets do not use this setting.
INTERACTIVE_PRIMITIVES_RESOLUTION = 22
CELL_LINE_WIDTH = 1
RADIUS_FACTOR = .5
# Structure preview/Show default Sphere multiplier (slider = 2 * radius factor).
# Settings › General can change it; these constants are the built-in default.
STRUCTURE_SPHERE_SIZE = 2.
STRUCTURE_RADIUS_FACTOR = .5 * STRUCTURE_SPHERE_SIZE


def structure_sphere_size():
    from p4vasp.general_settings import sphere_size
    return sphere_size()


def structure_radius_factor():
    return .5 * structure_sphere_size()
BOND_FACTOR = 1.2
BOND_COLOR = (.5,.5,.7)
BOND_RADIUS = .1


def ball_radius(symbol, radius):
    """Visual ball size only: retain covalent radii for bond detection."""
    return radius * (1.5 if str(symbol).strip() == 'H' else 1.)


def display_radius(record):
    return record.covalent if math.isfinite(record.covalent) and record.covalent > 0 else .7


def covalent_atomtypes():
    from p4vasp.Structure import AtomInfo
    from p4vasp.util import getAtomtypes
    table=AtomInfo(getAtomtypes())
    from p4vasp.element_data import personal_radii
    overrides = personal_radii()
    for index in range(len(table)):
        record=table.getRecord(index)
        record.radius=overrides.get(str(record.element).strip(), display_radius(record))
        record.radius=ball_radius(record.element,record.radius)
    return table


def display_values(symbols,radii,colors):
    from p4vasp.util import getAtomtypes
    from p4vasp.element_data import personal_radii
    overrides = personal_radii()
    table=getAtomtypes();out_radii=[];out_colors=[]
    for symbol,radius,color in zip(symbols,radii,colors):
        record=table.getRecordForElement(symbol)
        if record is not None:
            radius=overrides.get(str(symbol).strip(), display_radius(record))
            color=[record.red,record.green,record.blue]
        out_radii.append(radius);out_colors.append(tuple(color))
    return out_radii,out_colors
