"""Place an adsorbate by translation along the substrate surface normal."""
import math

from p4vasp.Array import ArrayRecord
from p4vasp.Structure import Structure, physical_geometry
from p4vasp.matrix import Vector
from p4vasp.periodic_preview import cross, dot, MAX_DISPLAY_ATOMS


def centroid(points, indices, label):
    indices = sorted(set(indices))
    if not indices or any(index < 0 or index >= len(points) for index in indices):
        raise ValueError(f"Select valid 0-based {label} indices.")
    return [sum(points[index][axis] for index in indices) / len(indices) for axis in range(3)]


def substrate_site(indices, atom_count):
    """Classify a site by its distinct substrate atoms."""
    indices = sorted(set(indices))
    names = ('Top', 'Bridge', 'Threefold hollow', 'Fourfold hollow')
    if not 1 <= len(indices) <= len(names):
        raise ValueError("Choose 1–4 distinct substrate atoms.")
    if any(index < 0 or index >= atom_count for index in indices):
        raise ValueError("Select valid 0-based substrate site indices.")
    return names[len(indices) - 1], indices


def build_adsorption(species, substrate, anchors, site, distance):
    """Place a single anchor centroid above the site centroid."""
    molecule, slab, cell, normal = placement_geometry(species, substrate, distance)
    anchor_center = centroid(molecule, anchors, "anchoring atom")
    _, site_indices = substrate_site(site, len(slab))
    site_center = centroid(slab, site_indices, "substrate site")
    offset = [target + distance * n - anchor
              for target, n, anchor in zip(site_center, normal, anchor_center)]
    points = [[value + shift for value, shift in zip(point, offset)] for point in molecule]
    return combined_structure(species, substrate, points, slab, cell)


def build_dual_adsorption(species, substrate, anchors, sites, distance):
    """Rigidly align the ordered anchor pair to the ordered site pair."""
    molecule, slab, cell, normal = placement_geometry(species, substrate, distance)
    a, b = (centroid(molecule, [index], "anchoring atom") for index in anchors)
    site_a, site_b = (centroid(slab, substrate_site(site, len(slab))[1], "substrate site")
                      for site in sites)
    source = [end - start for start, end in zip(a, b)]
    target = [end - start for start, end in zip(site_a, site_b)]
    source_length, target_length = math.hypot(*source), math.hypot(*target)
    if min(source_length, target_length) < 1e-10:
        raise ValueError("Choose two distinct anchor positions and two distinct site centers.")
    source = [value / source_length for value in source]
    target = [value / target_length for value in target]
    axis = cross(source, target)
    sine, cosine = math.hypot(*axis), dot(source, target)
    if sine > 1e-12:
        axis = [value / sine for value in axis]
    elif cosine < 0:
        # For a 180° turn, choose a reproducible perpendicular axis.
        axis_index = min(range(3), key=lambda i: abs(source[i]))
        perpendicular = [float(i == axis_index) for i in range(3)]
        axis = cross(source, perpendicular)
        axis = [value / math.hypot(*axis) for value in axis]
        sine, cosine = 0., -1.
    else:
        sine, cosine = 0., 1.

    center = [(x + y) / 2 for x, y in zip(a, b)]
    destination = [(x + y) / 2 + distance * n for x, y, n in zip(site_a, site_b, normal)]
    points = []
    for point in molecule:
        relative = [value - origin for value, origin in zip(point, center)]
        axial = dot(axis, relative)
        points.append([origin + cosine * value + sine * turned + (1 - cosine) * axial * unit
                       for origin, value, turned, unit in
                       zip(destination, relative, cross(axis, relative), axis)])
    return combined_structure(species, substrate, points, slab, cell), abs(source_length - target_length) / 2


def placement_geometry(species, substrate, distance):
    if len(species) + len(substrate) > MAX_DISPLAY_ATOMS:
        raise ValueError(f"The combined preview supports up to {MAX_DISPLAY_ATOMS} atoms.")
    if not math.isfinite(distance) or distance <= 0:
        raise ValueError("Enter a positive distance in angstrom.")

    molecule, _ = physical_geometry(species)
    slab, cell = physical_geometry(substrate)
    if any(not math.isfinite(value) for point in (*molecule, *slab, *cell) for value in point):
        raise ValueError("All coordinates and cell vectors must be finite.")
    normal = cross(cell[0], cell[1])
    length = math.hypot(*normal)
    height = dot(normal, cell[2])
    if not math.isfinite(height) or abs(height) < 1e-10:
        raise ValueError("The substrate needs a non-singular periodic cell.")
    normal = [math.copysign(1, height) * value / length for value in normal]
    return molecule, slab, cell, normal


def combined_structure(species, substrate, molecule, slab, cell):
    result = Structure(substrate)
    result.comment = "Adsorption model"
    result.scaling = [1.0]
    result.coordinates = "Cartesian"
    for i, vector in enumerate(cell):
        result.basis[i] = Vector(*vector)
    result.updateRecipBasis()
    for i, point in enumerate(slab):
        result[i] = Vector(*point)
    if species.isSelective():
        result.setSelective()

    # Append separate species records in order, preserving input atom order.
    atomtypes = result.info.atomtypes
    source_fields = species.info.atomtypes.field
    for source in species.info:
        target = ArrayRecord(atomtypes)
        for field in atomtypes.field:
            if field in source_fields:
                target[field] = source[field]
        atomtypes.append(target.getRecord())
    for atom, point in enumerate(molecule):
        result.positions.append(Vector(*point))
        if result.isSelective():
            flags = list(species.selective[atom]) if species.isSelective() else [True] * 3
            result.selective.append(flags)
    result.reorderAtoms(list(range(len(result))))
    return result
