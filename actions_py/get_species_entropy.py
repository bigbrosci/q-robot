#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Harmonic free energy G = E_DFT + ZPE - T*S of an adsorbed species.

Originally written by Qiang Li (2022).  Layout: ./OUTCAR (electronic
energy, energy(sigma->0)) and ./freq/OUTCAR (frequencies).  Imaginary modes
are excluded and NWRITE=3 repeats are counted once.

Usage:
    get_species_entropy.py [--temperature 298.15]
"""

import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parent.parent
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))

from actions_py.bootstrap import ensure_repo_root

ensure_repo_root()

import argparse

from ase.thermochemistry import HarmonicThermo

from brain.outcar import get_energy, get_vibrational_modes


def harmonic_terms(calc_dir=".", temperature=298.15):
    """Return (E_DFT, ZPE, T*S, G) in eV, with G = E + ZPE - T*S."""
    calc = Path(calc_dir)
    energy = get_energy(calc / "OUTCAR")
    vib_energies = [mode.energy_mev / 1000.0
                    for mode in get_vibrational_modes(calc / "freq" / "OUTCAR")
                    if not mode.imaginary]
    thermo = HarmonicThermo(vib_energies=vib_energies, potentialenergy=0.0)
    zpe = thermo.get_ZPE_correction()
    ts = temperature * thermo.get_entropy(temperature=temperature, verbose=False)
    return energy, zpe, ts, energy + zpe - ts


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--temperature", type=float, default=298.15)
    args = parser.parse_args(argv)
    energy, zpe, ts, g = harmonic_terms(".", args.temperature)
    print(f"E_DFT = {energy:.6f}  ZPE = {zpe:.6f}  TS = {ts:.6f}  G = E + ZPE - TS = {g:.6f} eV")
    return 0


if __name__ == "__main__":
    sys.exit(main())
