"""Two-dimensional STM images for V2 分析 · STM, without GTK.

Same definitions as the 1.x STM page (cp4vasp Chgcar.getPlaneX/Y/Z and
STMSearchProcess, STMWindowApplet):
- 恒高 (constant height): the grid plane n normal to the tip direction;
- 恒流 (constant current): for every in-plane grid point, search from the plane
  with the lowest average (the vacuum) down towards the slab for the first value
  >= the isovalue, periodic in the tip direction, and interpolate the height
  between it and the point above: linear, or cubic through four points
  (Cardano's formula and root choice of 1.x). Height = index·|a_tip|/n_tip
  (Å); a column without such a value gets height 0, as in 1.x.
The in-plane axes are those of 1.x: tip along a → (b, c), along b → (a, c),
along c → (a, b). Post-processing (new form): periodic cubic upsampling and a
Gaussian smoothing with σ in Å (1.x smear used exp(−l²/2σ), σ in Å², and its
3D PARCHG_SMOOTH smoothing is not carried over).
"""
import math

from p4vasp import volumetric_data

AXES = ('X', 'Y', 'Z')
IN_PLANE = {0: (1, 2), 1: (0, 2), 2: (0, 1)}


def read(path):
    """The volumetric file plus per-axis plane averages (for the vacuum plane)."""
    volume = volumetric_data.read(path)
    data = volume['data']
    volume['averages'] = [data.mean(axis=tuple(i for i in range(3) if i != axis)) for axis in range(3)]
    volume['sigma'] = float(data.std(ddof=1)) if data.size > 1 else 0.
    volume['symbols'] = volumetric_data.symbols(volume)
    return volume


def frame(volume, axis):
    """In-plane 2D cell vectors u, v (Å; u along the first in-plane lattice vector), the
    unit normal (3D), the in-plane unit vectors e1, e2 and the tip length |a_tip|."""
    import numpy as np
    first, second = IN_PLANE[axis]
    b1, b2 = volume['lattice'][first], volume['lattice'][second]
    e1 = b1/np.linalg.norm(b1)
    normal = np.cross(b1, b2)
    normal /= np.linalg.norm(normal)
    tip = volume['lattice'][axis]
    if float(np.dot(tip, normal)) < 0:  # heights grow along the tip lattice vector
        normal = -normal
    e2 = np.cross(normal, e1)
    u = (float(np.dot(b1, e1)), 0.)
    v = (float(np.dot(b2, e1)), float(np.dot(b2, e2)))
    return dict(u=u, v=v, e1=e1, e2=e2, normal=normal, length=float(np.linalg.norm(tip)),
                planes=volume['grid'][axis])


def oriented(volume, axis):
    """The data as [i, j, k] with i, j the in-plane indices and k along the tip."""
    first, second = IN_PLANE[axis]
    return volume['data'].transpose(first, second, axis)


def height_plane(volume, axis, n):
    """恒高: values on grid plane n (taken modulo the number of planes)."""
    data = oriented(volume, axis)
    return data[:, :, n % data.shape[2]].copy()


def vacuum_plane(volume, axis):
    """Index of the plane with the lowest average (1.x searchMinPlane: where the search starts)."""
    return int(volume['averages'][axis].argmin())


def current_plane(volume, axis, value, cubic=False, start=None, with_found=False):
    """恒流: height map (Å) of the isovalue surface seen from the vacuum, as 1.x STMSearchProcess;
    with_found: also the mask of columns where the isovalue was reached."""
    import numpy as np
    data = oriented(volume, axis)
    nz = data.shape[2]
    n0 = vacuum_plane(volume, axis) if start is None else start
    steps = np.arange(nz+1)  # 1.x looks at n0, n0−1, … n0−nz
    column = data[:, :, (n0-steps) % nz]
    hits = column >= value
    found = hits.any(axis=2)
    first = hits.argmax(axis=2)
    i1 = n0-first
    length = float(np.linalg.norm(volume['lattice'][axis]))

    def at(index):
        return np.take_along_axis(data, (index % nz)[:, :, None], axis=2)[:, :, 0]
    y1, y2 = at(i1), at(i1+1)
    with np.errstate(divide='ignore', invalid='ignore'):
        t = np.where(y2 == y1, 0., (value-y1)/(y2-y1))
    if cubic:
        y0, y3 = at(i1-1), at(i1+2)
        a = 0.5*(-y0+3*y1-3*y2+y3)
        b = 0.5*(2*y0-5*y1+4*y2-y3)
        c = 0.5*(y2-y0)
        d = y1-value
        t = np.where(np.abs(a) > 1e-12*np.maximum(1., np.abs(value)), cardano(a, b, c, d), t)  # a = 0: linear
    heights = (i1+t)*length/nz
    heights = np.where(found, heights, 0.)
    return (heights, found) if with_found else heights


def cardano(a, b, c, d):
    """Root of a·t³ + b·t² + c·t + d as 1.x getHeightFastCubic picks it: the single real root,
    else the first of the three in [0, 1] (else the first)."""
    import numpy as np
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        p = (3*a*c-b*b)/(9*a*a)
        q = b**3/(27*a**3)-b*c/(6*a*a)+d/(2*a)
        D = q*q+p**3
        root = np.sqrt(np.maximum(D, 0.))
        single = np.cbrt(-q+root)+np.cbrt(-q-root)-b/(3*a)
        r = np.where(q >= 0, 1., -1.)*np.sqrt(np.abs(p))
        o = np.arccos(np.clip(q/(r**3), -1., 1.))
        x1 = -2*r*np.cos(o/3)-b/(3*a)
        x2 = 2*r*np.cos(o/3-np.pi/3)-b/(3*a)
        x3 = 2*r*np.cos(o/3+np.pi/3)-b/(3*a)

        def inside(x):
            return (x >= 0) & (x <= 1)
        three = np.where(inside(x1), x1, np.where(inside(x2), x2, np.where(inside(x3), x3, x1)))
        return np.where(D >= 0, single, three)


def upsample(values, factor):
    """Periodic Catmull-Rom interpolation: factor× points along both in-plane axes (0/1 = unchanged)."""
    import numpy as np
    if factor <= 1:
        return values
    for axis in (0, 1):
        y0, y1, y2, y3 = (np.roll(values, shift, axis=axis) for shift in (1, 0, -1, -2))
        parts = []
        for step in range(factor):
            t = step/factor
            parts.append(0.5*((2*y1)+(-y0+y2)*t+(2*y0-5*y1+4*y2-y3)*t*t+(-y0+3*y1-3*y2+y3)*t**3))
        stacked = np.stack(parts, axis=axis+1)
        shape = list(values.shape)
        shape[axis] *= factor
        values = stacked.reshape(shape)
    return values


def smooth(values, u, v, sigma):
    """Periodic Gaussian smoothing with σ in Å on the skewed in-plane grid (σ ≤ 0: unchanged)."""
    import numpy as np
    if sigma <= 0:
        return values
    n, m = values.shape
    du, dv = np.array(u)/n, np.array(v)/m
    reach_u = min(n//2, int(math.ceil(3*sigma/max(1e-9, abs(du[0]*dv[1]-du[1]*dv[0])/np.linalg.norm(dv)))))
    reach_v = min(m//2, int(math.ceil(3*sigma/max(1e-9, abs(du[0]*dv[1]-du[1]*dv[0])/np.linalg.norm(du)))))
    result = np.zeros_like(values)
    total = 0.
    for i in range(-reach_u, reach_u+1):
        shifted = np.roll(values, -i, axis=0)
        for j in range(-reach_v, reach_v+1):
            d = i*du+j*dv
            weight = math.exp(-0.5*float(d @ d)/sigma**2)
            result += weight*np.roll(shifted, -j, axis=1)
            total += weight
    return result/total


def statistics(values):
    """(minimum, maximum, average, sigma) as 1.x shows them."""
    flat = values.ravel()
    sigma = float(flat.std(ddof=1)) if flat.size > 1 else 0.
    return float(flat.min()), float(flat.max()), float(flat.mean()), sigma


def isovalue(volume, slider):
    """1.x isovalue slider: σ(whole grid)·exp(−0.15·s), s = 0…100."""
    return volume['sigma']*math.exp(-0.15*slider)


def atoms(volume, axis, depth):
    """Atoms within depth Å below the highest one along the tip: [(symbol, x, y, height)].
    x, y place the atom by its in-plane fractional coordinates (f1·u + f2·v), the same
    lattice frame as the image, so a tilted tip axis does not shift atoms off the grid."""
    geometry = frame(volume, axis)
    first, second = IN_PLANE[axis]
    (ux, uy), (vx, vy) = geometry['u'], geometry['v']
    fractional = volume['positions'] % 1.
    height = fractional[:, axis]*geometry['length']
    top = height.max() if len(height) else 0.
    found = []
    for symbol, f, h in zip(volume['symbols'], fractional, height):
        if h >= top-depth-1e-9:
            found.append((symbol, float(f[first]*ux+f[second]*vx), float(f[first]*uy+f[second]*vy), float(h)))
    return found


def top_height(volume, axis):
    """Height (Å) of the highest atom along the tip (fractional coordinate · |a_tip|)."""
    positions = volume['positions'][:, axis] % 1.
    return float(positions.max())*frame(volume, axis)['length'] if len(positions) else 0.
