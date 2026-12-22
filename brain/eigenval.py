"""VASP EIGENVAL readers and the legacy band-ei.dat export."""
from pathlib import Path

import numpy as np

if __package__:
    from .kpoints import k_distance
    from .vasprun import get_fermi
else:
    from kpoints import k_distance
    from vasprun import get_fermi


def read_eigenval_pbe(data_file="EIGENVAL"):
    """Preserve raw lines and the historical (lines, k-points, bands) API."""
    with open(data_file, encoding="utf-8") as handle:
        lines = handle.readlines()
    if len(lines) < 6:
        raise ValueError(f"{data_file}: incomplete EIGENVAL header")
    if not lines[0].split() or lines[0].split()[-1] not in ("1", "2"):
        raise ValueError("Invalid ISPIN in EIGENVAL")
    width = 1 + 2 * int(lines[0].split()[-1])
    _, nk, nb = map(int, lines[5].split())
    if nk < 1 or nb < 1 or len(lines) < 6 + nk * (nb + 2):
        raise ValueError(f"{data_file}: incomplete EIGENVAL blocks")
    for i in range(nk):
        start = 6 + i * (nb + 2)
        if lines[start].strip() or len(lines[start+1].split()) != 4:
            raise ValueError(f"{data_file}: invalid k-point block {i+1}")
        for band in range(nb):
            fields = lines[start+2+band].split()
            if len(fields) != width or int(fields[0]) != band + 1:
                raise ValueError(f"{data_file}: invalid band {band+1} at k-point {i+1}")
    return lines, nk, nb


def _path_blocks(lines, nk, nb):
    """Keep zero-weight points in file order, including interleaved ones."""
    for start in range(6, 6 + nk * (nb + 2), nb + 2):
        weight = float(lines[start+1].split()[3])
        if not np.isfinite(weight):
            raise ValueError("Non-finite k-point weight")
        if weight == 0:
            yield start


def read_eigenval_hse():
    lines, nk, nb = read_eigenval_pbe()
    return lines, nk, nb, nk - sum(1 for _ in _path_blocks(lines, nk, nb))


def save_eigenval_hse():
    lines, nk, nb = read_eigenval_pbe()
    starts = list(_path_blocks(lines, nk, nb))
    if not starts:
        raise ValueError("EIGENVAL contains no zero-weight path points")
    with open("EIGENVAL-HSE", "w", encoding="utf-8") as output:
        output.writelines(lines[:5])
        output.write(f"{lines[5].split()[0]}  {len(starts)} {nb} \n")
        for start in starts:
            output.writelines(lines[start:start+nb+2])
    print("New EIGENVAL for HSE is named as EIGENVAL-HSE")


def read_band_energies(data_file="EIGENVAL", *, spin="up"):
    """Return a (k-point, band) array in eV, before shifting the Fermi level.

    Validate raw blocks first. Some pymatgen versions leave missing rows as
    zero. Minimal installations retain the original numeric reader.
    """
    if spin not in ("up", "down"):
        raise ValueError("spin must be 'up' or 'down'")
    lines, nk, nb = read_eigenval_pbe(data_file)
    ispin = int(lines[0].split()[-1])
    if ispin not in (1, 2) or (spin == "down" and ispin != 2):
        raise ValueError(f"Unavailable spin channel: {spin}")
    offsets = range(8, 6 + nk * (nb + 2), nb + 2)
    try:
        from pymatgen.io.vasp.outputs import Eigenval
        from pymatgen.electronic_structure.core import Spin
    except ModuleNotFoundError as exc:
        if exc.name not in ("pymatgen", "pymatgen.io.vasp.outputs"):
            raise
        col = 1 if spin == "up" else 2
        values = np.array([[float(lines[offset+j].split()[col]) for j in range(nb)] for offset in offsets])
    else:
        del lines
        bands = Eigenval(data_file)
        if len(bands.kpoints) != nk:
            raise ValueError("Incomplete k-point list")
        values = bands.eigenvalues[Spin.up if spin == "up" else Spin.down][:, :, 0]
    if values.shape != (nk, nb) or not np.isfinite(values).all():
        raise ValueError("Invalid band energies")
    return values


def write_band_energy(data_file="EIGENVAL"):
    """Write the historical spin-up export after checking all inputs."""
    distances = k_distance()
    fermi = get_fermi()
    energies = read_band_energies(data_file)
    if fermi is None or not np.isfinite(fermi):
        raise ValueError("Missing or invalid Fermi energy in vasprun.xml")
    if len(distances) != len(energies) or not np.isfinite(distances).all():
        raise ValueError("k_add does not match the EIGENVAL path length")
    with Path("band-ei.dat").open("w", encoding="utf-8") as output:
        for distance, row in zip(distances, energies):
            output.write(f"{distance}  " + " ".join(str(float(e - fermi)) for e in row) + "  \n")
