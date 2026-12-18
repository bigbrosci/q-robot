"""Instance arrays for the V2 OpenGL structure view (numpy, no GTK or OpenGL).

The GL view draws the same picture as the Cairo renderer (p4vasp.mode_render):
it uses the same projection (rotation, centre, pan, zoom, perspective), the same
sphere and stick sizes in screen pixels, the same colors, fog and hidden atoms.
Only the depth handling differs: spheres and sticks write a per-pixel depth, so
they intersect correctly instead of being painted back to front.

scene_arrays(view) takes a ModeRenderer (the V2 StructureView) and returns
float32 arrays for the shaders in p4vasp.gtk4.gl_view:
  spheres  (N, 12): sx, sy, z, radius_px, r, g, b, constrained, radius_A, 0, 0, 0
  bonds    (M, 16): ax, ay, bx, by, za, zb, half_width_px, radius_A, ra, ga, ba, rb, gb, bb, 0, 0
  cell     (K, 8):  ax, ay, bx, by, za, zb, half_width_px, 0
`distance` is the perspective eye distance (0 when orthographic): the shaders
interpolate 1/(distance - z) along sticks and cell lines, which is linear on screen.
Screen coordinates are logical pixels, y down, as in Cairo; z is the depth in Å
along the line of sight (larger is nearer), as returned by ModeRenderer.project.
"""
import numpy

from p4vasp.viewer_theme import palette
from p4vasp.viewer_style import CELL_LINE_WIDTH


def _project(view, points):
    """(sx, sy, z, scale) arrays for Cartesian points, identical to ModeRenderer.project."""
    points = numpy.asarray(points, dtype=float).reshape(-1, 3)
    w, h = view.get_allocated_width(), view.get_allocated_height()
    xyz = (points-numpy.asarray(view.center, dtype=float)) @ numpy.asarray(view.rotation, dtype=float).T
    factor = view.projection_scale()
    if view.perspective:
        distance = view.perspective_distance()
        scale = factor*distance/numpy.maximum(.05*distance, distance-xyz[:, 2])
    else:
        scale = numpy.full(len(points), factor)
    sx = w/2+view.pan[0]+scale*xyz[:, 0]
    sy = h/2-view.pan[1]-scale*xyz[:, 1]
    return sx, sy, xyz[:, 2], scale


def depth_scale(view, z):
    """ModeRenderer.depth_scale for an array of depths."""
    z = numpy.asarray(z, dtype=float)
    if not view.perspective:
        return numpy.ones_like(z)
    distance = view.perspective_distance()
    return distance/numpy.maximum(.05*distance, distance-z)


def scene_arrays(view):
    theme = palette()
    out = dict(spheres=numpy.zeros((0, 12), numpy.float32), bonds=numpy.zeros((0, 16), numpy.float32),
               cell=numpy.zeros((0, 8), numpy.float32))
    modern_scene = view.modern('background')
    if modern_scene:
        out['background'] = (tuple(theme['background_top']), tuple(theme['background_bottom']))
    else:
        out['background'] = (tuple(view.background), tuple(view.background))
    out['modern_scene'] = modern_scene
    out['modern_bonds'] = view.modern('bond_color')
    out['outline'] = tuple(theme['outline']) if len(theme['outline']) == 4 else tuple(theme['outline'])+(1.,)
    out['bond_color'] = tuple(view.bond_color)
    out['fog'] = 0.
    out['near'], out['span'] = 0., 1.
    out['fog_color'] = tuple(view.background_rgb())
    out['zmax'] = 1.
    out['distance'] = 0.
    if not view.data or not len(view.indices):
        return out
    factor = view.projection_scale()
    if view.perspective:
        out['distance'] = float(view.perspective_distance())
    points = view.display_positions()
    sx, sy, z, scale = _project(view, points)
    indices = numpy.asarray(view.indices, dtype=int)
    visible = numpy.array([i not in view.hidden for i in view.indices], dtype=bool)
    ball = numpy.asarray(view.ball_radii, dtype=float)[indices]
    radius_a = numpy.maximum(.15, ball*view.radius_factor)
    radius_px = numpy.maximum(2., scale*radius_a)
    colors = numpy.asarray([tuple(view.colors[i][:3]) for i in view.indices], dtype=float).reshape(-1, 3)
    constrained = numpy.array([i in view.constrained for i in view.indices], dtype=float)
    keep = numpy.nonzero(visible)[0]
    spheres = numpy.zeros((len(keep), 12), numpy.float32)
    spheres[:, 0], spheres[:, 1], spheres[:, 2], spheres[:, 3] = sx[keep], sy[keep], z[keep], radius_px[keep]
    spheres[:, 4:7] = colors[keep]
    spheres[:, 7] = constrained[keep]
    spheres[:, 8] = radius_a[keep]
    out['spheres'] = spheres
    zmax = float(numpy.max(numpy.abs(z))+numpy.max(radius_a)+1.)
    if len(keep):
        near, far = float(z[keep].max()), float(z[keep].min())
        span = near-far
        if modern_scene and span > 1e-6:
            out['fog'], out['near'], out['span'] = float(theme['fog']), near, span
    if view.show_bonds and view.bonds:
        pairs = numpy.asarray([(i, j) for i, j in view.bonds if visible[i] and visible[j]], dtype=int).reshape(-1, 2)
        a, b = pairs[:, 0], pairs[:, 1]
        middle = (z[a]+z[b])/2
        width = .7*numpy.maximum(2., factor*depth_scale(view, middle)*2*view.bond_radius)
        bonds = numpy.zeros((len(pairs), 16), numpy.float32)
        bonds[:, 0], bonds[:, 1], bonds[:, 2], bonds[:, 3] = sx[a], sy[a], sx[b], sy[b]
        bonds[:, 4], bonds[:, 5] = z[a], z[b]
        bonds[:, 6] = width/2
        bonds[:, 7] = .7*view.bond_radius
        bonds[:, 8:11], bonds[:, 11:14] = colors[a], colors[b]
        out['bonds'] = bonds
    if view.cell_edges:
        ends = numpy.asarray(view.cell_edges, dtype=float).reshape(-1, 3)
        ex, ey, ez, _ = _project(view, ends)
        zmax = max(zmax, float(numpy.max(numpy.abs(ez))+1.))  # also bounds isosurfaces when the cell is hidden
    if view.show_cell and view.cell_edges:
        cell = numpy.zeros((len(ends)//2, 8), numpy.float32)
        cell[:, 0], cell[:, 1], cell[:, 2], cell[:, 3] = ex[0::2], ey[0::2], ex[1::2], ey[1::2]
        cell[:, 4], cell[:, 5] = ez[0::2], ez[1::2]
        modern_cell = view.modern('cell_color')
        from p4vasp.general_settings import cell_line_width
        cell[:, 6] = cell_line_width()/2   # Settings › General › Cell line width (both color paths, as the Cairo view)
        out['cell'] = cell
        out['cell_color'] = tuple(theme['cell']) if modern_cell else tuple(view.cell_color)+(1.,)
    out['zmax'] = zmax
    return out
