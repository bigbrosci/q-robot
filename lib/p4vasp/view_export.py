"""Camera and scene of a Cairo structure view for the studio PNG export (no GTK).

1.x exported from the native FLTK window (`export_image.snapshot`). V2 exports
the Cairo view (`p4vasp.mode_render.ModeRenderer`), so this module turns its
rotation, centre, zoom, pan and perspective into the camera dictionary of
`p4vasp.render_cli.render` and `p4vasp.render_recipe`:

  camera point q = zoom_r * R (p - c'),  screen = W/2 + q * scale_r (+ pan)

with scale_r * zoom_r equal to the view's pixels per ångström, so the PNG frames
the structure as the view does. Depth stays within the renderer's ±30 range by
choosing zoom_r <= 1. The scene uses the replay convention of `render_recipe`
(positions wrapped into the cell, repeated cells centred on the original one),
so the saved POSCAR + view.json + script reproduce the same picture.
"""
import itertools
from p4vasp.i18n import tr

DEPTH_LIMIT = 20.  # camera units; the renderer clips orthographic scenes at ±30


def _lattice(cell, n):
    return [sum(n[i]*cell[i][j] for i in range(3)) for j in range(3)]


def view_state(view):
    """(state, base, display) like `export_image.snapshot(window, with_recipe=True)`.

    state: scene, camera, radius_scale, cell for render(); base: (basis, positions,
    elements) for the snapshot POSCAR; display: repeat and hidden for the preset.
    """
    data = view.data
    if not data:
        raise ValueError(tr('Open a structure first'))
    width, height = max(1, view.get_allocated_width()), max(1, view.get_allocated_height())
    cell = [list(map(float, v)) for v in data['cell']]
    count = len(data['positions'])
    counts = list(view.repeats)
    # The first block of display positions is image (0, 0, 0): the atoms wrapped into the cell.
    wrapped = [list(p) for p in view.display_positions()[:count]]
    elements = list(data['symbols'])
    hidden = sorted(i for i in view.hidden if i < count)
    if len(hidden) == count:
        raise ValueError(tr('No visible atoms'))
    images = [tuple(n[i]-counts[i]//2 for i in range(3)) for n in itertools.product(*(range(c) for c in counts))]
    origins = [tuple(_lattice(cell, image)) for image in images]
    positions, labels = [], []
    for origin in origins:
        for i, p in enumerate(wrapped):
            if i not in hidden:
                positions.append(tuple(p[j]+origin[j] for j in range(3)))
                labels.append(elements[i])
    # The view draws images 0..n-1; the replay scene is shifted by -(n//2) cells.
    shift = _lattice(cell, [-(c//2) for c in counts])
    center = [view.center[j]+shift[j] for j in range(3)]
    rotation = [list(map(float, row)) for row in view.rotation]
    pixels = view.projection_scale()          # pixels per Å at the view centre
    if not pixels > 0:
        raise ValueError(tr('The structure view is not shown yet'))
    depth = max(1., max(abs(sum(rotation[2][j]*(p[j]-center[j]) for j in range(3))) for p in positions))
    zoom = min(1., DEPTH_LIMIT/depth)
    scale = pixels/zoom                        # render scale: pixels per camera unit
    translation = [-zoom*sum(rotation[i][j]*center[j] for j in range(3)) for i in range(3)]
    pan_x, pan_y = view.pan[0]/scale, view.pan[1]/scale
    # render() uses min(W/width, H/height)/.04 pixels per camera unit: at the view's own size that is `scale`.
    camera = dict(matrix=[rotation[i]+[translation[i]] for i in range(3)]+[[0., 0., 0., 1.]],
                  zoom=zoom, width=width/(.04*scale), height=height/(.04*scale), perspective=bool(view.perspective))
    if view.perspective:
        camera['focal_distance'] = zoom*view.perspective_distance()
        camera['screen_pan'] = [pan_x, pan_y]
    else:
        camera['matrix'][0][3] += pan_x
        camera['matrix'][1][3] += pan_y
    state = dict(scene=([list(v) for v in cell], positions, labels, origins), camera=camera,
                 radius_scale=float(view.radius_factor), cell=bool(view.show_cell))
    base = ([list(v) for v in cell], wrapped, elements)
    return state, base, dict(repeat=counts, hidden=hidden)


def render_size(camera, width):
    """Output height for a chosen width, keeping the view's aspect ratio."""
    height = max(32, round(width*camera['height']/camera['width']))
    if height > 8192:
        raise ValueError(tr('Image too tall: reduce the width or widen the view'))
    return int(width), int(height)


def screen_points(state, size):
    """Where render() puts each atom centre (orthographic and perspective), for checks."""
    from p4vasp.render_cli import camera_point, perspective_factor
    camera = state['camera']
    width, height = size
    scale = min(width/camera['width'], height/camera['height'])/.04
    pan_x, pan_y = camera.get('screen_pan', (0., 0.)) if camera['perspective'] else (0., 0.)
    result = []
    for p in state['scene'][1]:
        q = camera_point(p, camera)
        f = perspective_factor(q, camera)
        result.append((width/2+(q[0]*f+pan_x)*scale, height/2-(q[1]*f+pan_y)*scale))
    return result
