#!/usr/bin/env python3
"""POSCAR helper utilities using ASE.

Contains `parse_atom_targets` which converts CLI-style targets (element
symbols or 0-based indices) into a list of 0-based atom indices.
"""

from copy import deepcopy
from io import StringIO
from pathlib import Path
from typing import List, Sequence
import sys
import os

try:
    from ase.io import read, write
except Exception:
    read = None
    write = None


def detect_input_file(path: str | None) -> str:
    if path is not None:
        if not os.path.exists(path):
            raise FileNotFoundError(f"Input file not found: {path}")
        return path

    for candidate in ("POSCAR", "CONTCAR"):
        if os.path.exists(candidate):
            return candidate
    raise FileNotFoundError("Could not find POSCAR or CONTCAR in the current directory.")


def _read_poscar_symbols(poscar_path: str) -> List[str]:
    """Return list of chemical symbols (in order) for the structure in POSCAR.

    Uses ASE when available. If ASE read fails due to malformed POSCAR
    (e.g. trailing blank lines), we try a simple cleanup: strip trailing
    whitespace-only lines and re-read from a StringIO.
    """
    if read is None:
        raise RuntimeError("ASE is required to read POSCAR; please install ase")

    try:
        atoms = read(poscar_path, format='vasp')
        return atoms.get_chemical_symbols()
    except Exception:
        # fallback: try stripping trailing blank lines and re-read
        with open(poscar_path, 'r', encoding='utf-8') as fh:
            lines = fh.readlines()
        while lines and lines[-1].strip() == "":
            lines.pop()
        s = StringIO(''.join(lines))
        atoms = read(s, format='vasp')
        return atoms.get_chemical_symbols()


def parse_atom_targets(targets: List[str], poscar_path: str, *, symbols: Sequence[str] | None = None) -> List[int]:
    """Parse a list of target strings into 0-based atom indices.

    Args:
        targets: list of strings provided by user (element symbols or indices).
        poscar_path: path to POSCAR file used to map element names to indices.
        symbols: optional pre-read symbols, avoiding another structure read.

    Returns:
        List of unique 0-based atom indices in the order they were first requested.

    Raises:
        FileNotFoundError: if `poscar_path` does not exist.
        RuntimeError: if ASE is not available.
    """
    if not os.path.exists(poscar_path):
        raise FileNotFoundError(f"POSCAR not found: {poscar_path}")

    if symbols is None:
        symbols = _read_poscar_symbols(poscar_path)
    n = len(symbols)

    selected = []
    for t in targets:
        t = t.strip()
        if t == "":
            continue
        # try parse as integer (0-based index)
        try:
            idx = int(t)
            if idx < 0 or idx >= n:
                print(f"Warning: index {idx} out of range (0..{n-1})", file=sys.stderr)
            else:
                selected.append(idx)
            continue
        except ValueError:
            pass

        # otherwise treat as element symbol (case-insensitive exact match)
        sym = t.lower()
        matched = [i for i, s in enumerate(symbols) if s.lower() == sym]
        if not matched:
            print(f"Warning: element '{t}' not found in POSCAR", file=sys.stderr)
        else:
            selected.extend(matched)

    # remove duplicates while preserving order
    seen = set()
    uniq = []
    for i in selected:
        if i not in seen:
            uniq.append(i)
            seen.add(i)
    return uniq


def convert_mol_to_poscar(
    mol_file: Path | str,
    slab_file: Path | str = Path("POSCAR_hollow"),
    output_file: Path | str = Path("POSCAR_mol"),
) -> None:
    """Write a MOL structure as a POSCAR using a slab as its template."""
    if read is None or write is None:
        raise RuntimeError("ASE is required for MOL/POSCAR conversion")

    molecule = read(mol_file, format="mol")
    slab = read(slab_file, format="vasp")
    if len(molecule) != len(slab):
        raise ValueError(
            f"Atom-count mismatch: {mol_file} has {len(molecule)} atoms, "
            f"but {slab_file} has {len(slab)} atoms."
        )
    if molecule.get_chemical_symbols() != slab.get_chemical_symbols():
        raise ValueError("The MOL and slab have different element ordering.")

    molecule.set_cell(slab.cell)
    molecule.set_pbc(slab.pbc)
    molecule.set_constraint(deepcopy(slab.constraints))
    write(output_file, molecule, format="vasp", direct=False, vasp5=True)


def first_appearance_order(symbols: Sequence[str]) -> list[str]:
    """Return unique chemical symbols in first-appearance order."""
    return list(dict.fromkeys(symbols))


def sort_poscar(
    input_file: Path | str,
    output_file: Path | str,
    element_order: Sequence[str] | None = None,
) -> None:
    """Group POSCAR atoms by a requested or first-appearance element order.

    Elements requested by the caller come first. Any elements present in the
    structure but omitted from that list are appended in first-appearance
    order.
    """
    if read is None or write is None:
        raise RuntimeError("ASE is required to sort POSCAR files")

    atoms = read(input_file, format="vasp")
    symbols = atoms.get_chemical_symbols()
    present_order = first_appearance_order(symbols)
    requested = first_appearance_order(element_order or [])
    element_order = requested + [
        symbol for symbol in present_order if symbol not in requested
    ]
    sorted_indices = [
        index for element in element_order
        for index, symbol in enumerate(symbols) if symbol == element
    ]
    write(output_file, atoms[sorted_indices], format="vasp", direct=True, vasp5=True)


if __name__ == '__main__':
    # small CLI for quick tests
    import argparse

    p = argparse.ArgumentParser(description='Parse atom selection targets using POSCAR')
    p.add_argument('targets', nargs='*', help='Element symbols or 0-based atom indices')
    p.add_argument('--poscar', default='POSCAR', help='POSCAR path')
    args = p.parse_args()

    try:
        idxs = parse_atom_targets(args.targets, args.poscar)
        print(idxs)
    except Exception as e:
        print('Error:', e, file=sys.stderr)
        sys.exit(1)
