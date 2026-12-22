"""Geometry of an a,b-periodic slab. Also usable by GTK without ASE."""

from math import ceil, dist, floor, hypot, isfinite


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def cross(u, v):
    x, y, z = u
    a, b, c = v
    return (y*c - z*b, z*a - x*c, x*b - y*a)


def surface_report(cell, positions, pair=None):
    """Use Cartesian Å and optional zero-based atom IDs. Never wrap along c."""
    a, b, c = cell
    if not len(positions) or any(len(row) != 3 or not all(map(isfinite, row))
                                 for group in (cell, positions) for row in group):
        raise ValueError("Expected finite 3D coordinates and a cell")
    normal = cross(a, b)
    area = hypot(*normal)
    if area < 1e-10:
        raise ValueError("Degenerate surface cell")
    normal = [x / area for x in normal]
    period = abs(dot(c, normal))
    if period < 1e-10:
        raise ValueError("Missing cell height")
    heights = sorted(dot(p, normal) % period for p in positions)
    gap = max(y - x for x, y in zip(heights, heights[1:] + [heights[0] + period]))
    result = dict(normal=normal, area_A2=area, repeat_A=period, largest_gap_A=gap,
                  nuclear_span_A=period-gap)
    if pair is None:
        return result
    i, j = pair
    if i == j or not 0 <= i < len(positions) or not 0 <= j < len(positions):
        raise ValueError("Choose two distinct atoms in the structure")
    delta = [y - x for x, y in zip(positions[i], positions[j])]
    # In this orthonormal basis a lies on x. Each row n*b has exactly one
    # nearest a translation (up to ties). Bound the rows by the best radius.
    length = hypot(*a)
    axis = [x / length for x in a]
    x, y = dot(delta, axis), dot(delta, cross(normal, axis))
    bx, by = dot(b, axis), area / length

    def candidate(n):
        m = floor((x - n * bx) / length + .5)
        return hypot(x - n * bx - m * length, y - n * by), m, n

    best = candidate(floor(y / by + .5))
    low, high = ceil((y - best[0]) / by), floor((y + best[0]) / by)
    if high - low > 10000:
        raise ValueError("Surface basis too skewed for a reliable measurement")
    for n in range(low, high + 1):
        other = candidate(n)
        if other[0] < best[0]:
            best = other
    lateral, m, n = best
    height = dot(delta, normal)
    result["pair"] = dict(indices_zero_based=[i, j], image_shift_ab=[-m, -n],
                          distance_A=hypot(lateral, height), lateral_A=lateral,
                          signed_height_A=height, direct_A=dist(positions[i], positions[j]))
    return result
