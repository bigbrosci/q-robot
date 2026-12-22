"""Read-only structure and optional py4vasp data for Q-Robot."""
from pathlib import Path

from .surface import surface_report

FORMATS = {".xyz": "extxyz", ".extxyz": "extxyz", ".cif": "cif", ".cell": "castep-cell",
           ".xsf": "xsf", ".vasp": "vasp", ".pwi": "espresso-in"}
QUANTITIES = ("energy", "force", "stress", "dos", "band", "bandgap", "workfunction",
              "local_moment", "dielectric_tensor", "elastic_modulus", "phonon.mode",
              "phonon.band", "phonon.dos", "electronic_minimization", "born_effective_charge",
              "dielectric_function", "force_constant", "kpoint", "pair_correlation",
              "piezoelectric_tensor", "polarization", "projector", "structure", "velocity",
              "density", "potential", "partial_density", "current_density", "internal_strain",
              "effective_coulomb", "nics", "run_info", "system", "symmetry", "reaction_path")


def calculation(path):
    try:
        import py4vasp
    except ImportError as exc:
        raise RuntimeError("Install py4vasp-core in the scientific Python environment for HDF5.") from exc
    return py4vasp.Calculation.from_file(str(path)), py4vasp.__version__


def read_atoms(path, fmt=None):
    from ase.io import read
    path = Path(path)
    if fmt is None:
        fmt = "aims" if path.name == "geometry.in" else FORMATS.get(path.suffix.lower(), "vasp")
    if fmt not in {*FORMATS.values(), "aims"}:
        raise ValueError("Unsupported geometry format")
    atoms = read(str(path), index=-1, format=fmt, do_not_split_by_at_sign=True)
    if fmt == "cif" and "occupancy" in atoms.info:
        for site in atoms.info["occupancy"].values():
            if len(site) != 1 or abs(sum(site.values()) - 1) > 1e-6:
                raise ValueError("Resolve partial occupancy before measuring the surface")
    return atoms, fmt


def report(path, *, fmt=None, slab=False, pair=None, quantities=(), selection=None, history=False):
    import ase
    import numpy as np
    from ase.constraints import FixAtoms, FixScaled
    path = Path(path).expanduser()
    if path.is_dir():
        path = path / "vaspout.h5"
    if not path.is_file():
        raise FileNotFoundError(f"Missing calculation file: {path}")
    if selection is not None and (len(quantities) != 1 or quantities[0] not in ("dos", "band", "energy")):
        raise ValueError("Use --selection with one of dos, band or energy")
    if history and "energy" not in quantities:
        raise ValueError("--history requires --quantity energy")
    result = {"schema": "qrobot.structure.v1", "source": path.name, "ase_version": ase.__version__}
    if path.suffix.lower() in (".h5", ".hdf5"):
        if fmt:
            raise ValueError("Omit --format for VASP HDF5")
        calc, version = calculation(path.resolve())
        atoms = calc.structure.to_ase()
        result.update(format="vaspout.h5", py4vasp_version=version, frame="last", quantities={})
        for key in quantities:
            if key not in QUANTITIES:
                raise ValueError(f"Unsupported quantity {key}")
            source = calc
            for part in key.split("."):
                source = getattr(source, part)
            if key == "energy" and history:
                source = source[:]
            data = source.read(selection=selection) if selection is not None else source.read()
            result["quantities"][key] = data
        result.update(energy_history=history, selection=selection)
    else:
        if quantities:
            raise ValueError("Quantities require VASP HDF5 output")
        atoms, fmt = read_atoms(path, fmt)
        result.update(format=fmt, frame="last")
    if not len(atoms) or not np.isfinite(atoms.positions).all() or not np.isfinite(atoms.cell.array).all():
        raise ValueError("Expected finite atomic positions and cell")
    result["atoms"] = [[a.symbol, *a.position.tolist()] for a in atoms]
    result["cell"] = atoms.cell.array.tolist() if atoms.cell.rank == 3 else None
    result["pbc"] = atoms.pbc.tolist()
    if atoms.constraints and all(isinstance(c, (FixAtoms, FixScaled)) for c in atoms.constraints):
        fixed = np.zeros((len(atoms), 3), dtype=bool)
        for constraint in atoms.constraints:
            fixed[constraint.index] |= constraint.mask if isinstance(constraint, FixScaled) else True
        result["flags"] = ["".join("F" if v else "T" for v in row) for row in fixed]
    elif atoms.constraints:
        result["constraint_warning"] = "Constraints cannot be expressed as lattice-axis flags."
    if slab or pair is not None:
        if result["cell"] is None:
            raise ValueError("Slab measurements need a full cell")
        result["surface"] = surface_report(result["cell"], atoms.positions, pair)
    return result
